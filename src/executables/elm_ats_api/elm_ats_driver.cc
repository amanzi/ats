#include <iostream>
#include <fstream>
#include <streambuf>
#include <vector>
#include <algorithm>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <unistd.h>
#include <sys/resource.h>
#include <filesystem>
#include "errors.hh"
#include "dbc.hh"

#include "Teuchos_ParameterList.hpp"
#include "Teuchos_ParameterXMLFileReader.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"
#include "Teuchos_TimeMonitor.hpp"
#include "Teuchos_StandardParameterEntryValidators.hpp"
#include "Teuchos_VerboseObjectParameterListHelpers.hpp"
#include "Teuchos_DefaultMpiComm.hpp"
#include "VerboseObject.hh"

// registration files
#include "ats_registration_files.hh"

#include "AmanziComm.hh"
#include "CompositeVector.hh"
#include "IO.hh"
#include "UnstructuredObservations.hh"
#include "PK_Helpers.hh"
#include "time_advancer.hh"
#include "elm_ats_driver.hh"

namespace ATS {

namespace {

// A streambuf for a logfile shared by all ranks.  Output is buffered, but only
// complete lines are ever written, each batch in a single write() to a file
// opened with O_APPEND, so that lines from different ranks never splice
// together mid-line.
class LineAppendBuf : public std::streambuf {
 public:
  explicit LineAppendBuf(const std::string& filename, std::size_t size = 1 << 16)
    : buf_(size)
  {
    fd_ = ::open(filename.c_str(), O_WRONLY | O_APPEND | O_CREAT, 0644);
    setp(buf_.data(), buf_.data() + buf_.size());
  }

  ~LineAppendBuf() override
  {
    writeLines_(true);
    if (fd_ >= 0) ::close(fd_);
  }

 protected:
  int_type overflow(int_type ch) override
  {
    writeLines_(false);
    // a single line longer than the buffer must be written in pieces
    if (pptr() == epptr()) writeLines_(true);
    if (!traits_type::eq_int_type(ch, traits_type::eof())) {
      *pptr() = traits_type::to_char_type(ch);
      pbump(1);
    }
    return traits_type::not_eof(ch);
  }

  // called on flush (e.g. std::endl) -- partial lines are held back
  int sync() override
  {
    writeLines_(false);
    return 0;
  }

 private:
  // Writes the buffer through its last newline (or all of it), keeping the rest.
  void writeLines_(bool all)
  {
    char* begin = pbase();
    char* end = pptr();
    if (!all) {
      while (end > begin && end[-1] != '\n') --end;
    }

    const char* p = begin;
    std::size_t n = end - begin;
    while (n > 0 && fd_ >= 0) {
      ssize_t written = ::write(fd_, p, n);
      if (written < 0) {
        if (errno == EINTR) continue;
        break;
      }
      p += written;
      n -= written;
    }

    std::size_t remainder = pptr() - end;
    std::memmove(begin, end, remainder);
    setp(buf_.data(), buf_.data() + buf_.size());
    pbump(static_cast<int>(remainder));
  }

  int fd_;
  std::vector<char> buf_;
};

class LineAppendStream : public std::ostream {
 public:
  explicit LineAppendStream(const std::string& filename)
    : std::ostream(nullptr), buf_(filename)
  {
    rdbuf(&buf_);
  }

 private:
  LineAppendBuf buf_;
};

// Appends debug_columns (surface cell GIDs) to the debug cells of the
// overland flow PKs on the surface domain.
void
addSurfaceDebugCells(Teuchos::ParameterList& plist, int n_debug_columns, const int* debug_columns)
{
  auto& elm_list = plist.sublist("cycle driver").sublist("ELM driver");
  Key domain_subsurf = Keys::readDomain(elm_list, "domain", "domain");
  Key domain_surf = Keys::readDomainHint(elm_list, domain_subsurf, "subsurface", "surface");

  int n_pks = 0;
  auto& pks_list = plist.sublist("PKs");
  for (auto pk_item = pks_list.begin(); pk_item != pks_list.end(); ++pk_item) {
    const std::string& pk_name = pks_list.name(pk_item);
    if (!pks_list.isSublist(pk_name)) continue;
    auto& pk_list = pks_list.sublist(pk_name);
    if (!pk_list.isType<std::string>("domain name") || !pk_list.isType<std::string>("PK type"))
      continue;
    if (pk_list.get<std::string>("domain name") != domain_surf ||
        !Keys::starts_with(pk_list.get<std::string>("PK type"), "overland flow"))
      continue;

    auto debug_cells =
      pk_list.get<Teuchos::Array<int>>("debug cells", Teuchos::Array<int>());
    for (int i = 0; i != n_debug_columns; ++i) {
      if (std::find(debug_cells.begin(), debug_cells.end(), debug_columns[i]) == debug_cells.end())
        debug_cells.push_back(debug_columns[i]);
    }
    pk_list.set("debug cells", debug_cells);
    ++n_pks;
  }

  if (n_pks == 0) {
    Errors::Message msg;
    msg << "ELM_ATSDriver: ELM requested debug columns, but there is no overland flow PK on domain \""
        << domain_surf << "\" to add them to.";
    Exceptions::amanzi_throw(msg);
  }
}

} // namespace


ELM_ATSDriver*
createELM_ATSDriver(MPI_Fint *f_comm, const char *infile, const char *logfile,
                    int verbosity, int n_debug_columns, const int *debug_columns,
                    int npfts) {
  // -- create communicator & get process rank
  //auto comm = getDefaultComm();
  auto c_comm = MPI_Comm_f2c(*f_comm);
  auto comm = getComm(c_comm);
  auto teuchos_comm = Teuchos::rcp(new Teuchos::MpiComm<int>(c_comm));
  auto rank = comm->MyPID();

  // convert input file to std::string for easier handling
  // infile must be null-terminated
  std::string input_filename(infile);
  std::string logfile_filename(logfile);

  // check validity of input file name
  if (input_filename.empty()) {
    if (rank == 0)
      std::cerr << "ERROR: no input file provided" << std::endl;
  } else if (!std::filesystem::exists(input_filename)) {
    if (rank == 0)
      std::cerr << "ERROR: input file \"" << input_filename << "\" does not exist." << std::endl;
  }

  // Open the ATS logfile once and install it as the Teuchos default ostream so
  // that all VerboseObjects share one file descriptor and writes are ordered.
  //
  // Most output is on rank 0, but VOs may "write on rank" another rank (e.g.
  // debug cells owned by other ranks), so all ranks open the file.  Rank 0
  // truncates it, then all ranks open in append mode, writing only whole lines
  // (see LineAppendBuf), so that lines from different ranks are appended
  // rather than overwriting or splicing into each other.
  if (!logfile_filename.empty()) {
    if (rank == 0) {
      std::ofstream truncate(logfile_filename, std::ios::out | std::ios::trunc);
    }
    comm->Barrier();
    auto fos = Teuchos::fancyOStream(Teuchos::rcp(new LineAppendStream(logfile_filename)));
    fos->setOutputToRootOnly(VerboseObject::global_writing_rank);
    Teuchos::VerboseObjectBase::setDefaultOStream(fos);
  }

  // -- parse input file
  Teuchos::RCP<Teuchos::ParameterList> plist = Teuchos::getParametersFromXmlFile(input_filename);

  // -- set the global default verbosity from ELM's ats_verbosity: 0 is
  //    "low", 1 is "medium", and 2 or greater is "high"
  if (verbosity >= 2) {
    VerboseObject::global_default_level = Teuchos::VERB_HIGH;
  } else if (verbosity == 1) {
    VerboseObject::global_default_level = Teuchos::VERB_MEDIUM;
  } else {
    VerboseObject::global_default_level = Teuchos::VERB_LOW;
  }

  // -- add ELM's debug columns to the surface flow debug cells
  if (n_debug_columns > 0) addSurfaceDebugCells(*plist, n_debug_columns, debug_columns);

  auto wallclock_timer = Teuchos::TimeMonitor::getNewCounter("wallclock duration");
  return new ELM_ATSDriver(plist, wallclock_timer, teuchos_comm, comm, npfts);
}


ELM_ATSDriver::ELM_ATSDriver(const Teuchos::RCP<Teuchos::ParameterList>& plist,
                             const Teuchos::RCP<Teuchos::Time>& wallclock_timer,
                             const Teuchos::RCP<const Teuchos::Comm<int>>& teuchos_comm,
                             const Amanzi::Comm_ptr_type& comm,
                             int npfts)
  : Driver(plist, wallclock_timer, teuchos_comm, comm),
    npfts_(npfts),
    ncolumns(-1),
    ncells_per_col_(-1),
    elm_plist_(Teuchos::sublist(Teuchos::sublist(plist, "cycle driver"), "ELM driver")),
    elm_cycle_(0)
{}


Key
ELM_ATSDriver::setupIntegralAverageFlux_(const Key& flux_key, ELM::VarID varid)
{
  Key avg_key = flux_key + "_step_integral_average";

  // inject EvaluatorTimeAccumulated into state/evaluators
  auto& ep = S_->GetEvaluatorList(avg_key);
  ep.set("evaluator type", "time accumulated");
  ep.set("tag", Amanzi::Tags::NEXT.get());
  ep.set("accumulated key", flux_key);
  ep.set("accumulated tag", Amanzi::Tags::NEXT.get());
  ep.set("accumulation type", "integral average");

  // append to "time accumulators" in cycle driver plist
  auto& cd_list = plist_->sublist("cycle driver");
  auto acc_list = cd_list.get<Teuchos::Array<std::string>>(
    "time accumulators", Teuchos::Array<std::string>());
  acc_list.push_back(avg_key + "@");
  cd_list.set("time accumulators", acc_list);

  // update key_map_ to point at the integral-averaged quantity
  key_map_[varid] = { avg_key, Amanzi::Tags::NEXT };

  return avg_key;
}


void
ELM_ATSDriver::parseParameterList()
{
  Teuchos::OSTab tab = vo_->getOSTab();
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "================================================================================"
               << std::endl
               << "Beginning parseParameterList stage..." << std::endl
               << std::flush;
  }
  // parse my parameter list
  // domain names
  domain_subsurf_ = Keys::readDomain(*elm_plist_, "domain", "domain");
  domain_surf_ = Keys::readDomainHint(*elm_plist_, domain_subsurf_, "subsurface", "surface");

   // meshes
  mesh_subsurf_ = S_->GetMesh(domain_subsurf_);
  mesh_surf_ = S_->GetMesh(domain_surf_);

  key_map_[ELM::VarID::TIME] = {"time", Tags::NEXT};

  // parameters
  base_poro_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "base porosity", "base_porosity");
  key_map_[ELM::VarID::BASE_POROSITY] = { base_poro_key_, Tags::NEXT };

  // potential sources
  gross_water_source_key_ = Keys::readKey(*elm_plist_, domain_surf_, "gross water source", "gross_water_source");
  key_map_[ELM::VarID::GROSS_SURFACE_WATER_SOURCE] = { gross_water_source_key_, Tags::NEXT };
  pot_evap_key_ = Keys::readKey(*elm_plist_, domain_surf_, "potential evaporation", "potential_evaporation");
  key_map_[ELM::VarID::POTENTIAL_EVAPORATION] = { pot_evap_key_, Tags::NEXT };
  pot_trans_key_ = Keys::readKey(*elm_plist_, domain_surf_, "potential transpiration mps", "potential_transpiration_mps");
  key_map_[ELM::VarID::POTENTIAL_TRANSPIRATION] = { pot_trans_key_, Tags::NEXT };

  // water state
  pres_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "pressure", "pressure");
  key_map_[ELM::VarID::PRESSURE] = { pres_key_, Tags::NEXT };
  sat_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "saturation liquid", "saturation_liquid");
  key_map_[ELM::VarID::SATURATION_LIQUID] = { sat_key_, Tags::NEXT };
  zwt_key_ = Keys::readKey(*elm_plist_, domain_surf_, "water table depth", "water_table_depth");
  key_map_[ELM::VarID::DEPTH_TO_WATER_TABLE] = { zwt_key_, Tags::NEXT };
  pd_key_ = Keys::readKey(*elm_plist_, domain_surf_, "ponded depth", "ponded_depth");
  key_map_[ELM::VarID::PONDED_DEPTH] = { pd_key_, Tags::NEXT };

  surf_wc_key_ = Keys::readKey(*elm_plist_, domain_surf_, "surface water content", "water_content");
  key_map_[ELM::VarID::SURFACE_WATER_CONTENT_OLD] = { surf_wc_key_, Tags::CURRENT };
  wc_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "water content", "water_content");
  key_map_[ELM::VarID::WATER_CONTENT] = { wc_key_, Tags::NEXT };
  key_map_[ELM::VarID::WATER_CONTENT_OLD] = { wc_key_, Tags::CURRENT };

  lat_key_ = Keys::readKey(*elm_plist_, domain_surf_, "latitude", "latitude");
  lon_key_ = Keys::readKey(*elm_plist_, domain_surf_, "longitude", "longitude");

  // actual water fluxes — each is wrapped in an EvaluatorTimeAccumulated so
  // that the value returned to ELM is the integral average of the flux over
  // the outer timestep, which conserves water.  These keys must therefore be
  // instantaneous rates.
  evap_key_ = setupIntegralAverageFlux_(
    Keys::readKey(*elm_plist_, domain_surf_, "evaporation", "evaporation"),
    ELM::VarID::EVAPORATION);
  col_trans_key_ = setupIntegralAverageFlux_(
    Keys::readKey(*elm_plist_, domain_surf_, "surface transpiration", "transpiration"),
    ELM::VarID::TRANSPIRATION);
  col_baseflow_key_ = setupIntegralAverageFlux_(
    Keys::readKey(*elm_plist_, domain_surf_, "baseflow generation", "baseflow_mps"),
    ELM::VarID::BASEFLOW);
  col_runoff_key_ = setupIntegralAverageFlux_(
    Keys::readKey(*elm_plist_, domain_surf_, "runoff generation", "runoff_generation_mps"),
    ELM::VarID::RUNOFF);

  // keys for fields used to convert ELM units to ATS units
  surf_mol_dens_key_ = Keys::readKey(*elm_plist_, domain_surf_, "surface molar density", "molar_density_liquid");
  mol_dens_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "molar density", "molar_density_liquid");
  // surf_mass_dens_key_ = Keys::readKey(*elm_plist_, domain_surf_, "surface mass density", "mass_density_liquid");
  // subsurf_mass_dens_key_ = Keys::readKey(*elm_plist_, domain_subsurf_, "mass density", "mass_density_liquid");

  // cell vol keys
  surf_cv_key_ = Keys::getKey(domain_surf_, "cell_volume");
  cv_key_ = Keys::getKey(domain_subsurf_, "cell_volume");

  // -- mesh info
  ncolumns = mesh_surf_->getNumEntities(AmanziMesh::CELL, AmanziMesh::Parallel_kind::OWNED);
  auto col_zero = mesh_subsurf_->columns.getCells(0);
  ncells_per_col_ = col_zero.size();

  // require my primary variables
  // parameters set by ELM
  requireEvaluatorAtNext(base_poro_key_, Amanzi::Tags::NEXT, *S_, base_poro_key_);

  // potential fluxes (ELM -> ATS)
  requireEvaluatorAtNext(gross_water_source_key_, Amanzi::Tags::NEXT, *S_, gross_water_source_key_);
  requireEvaluatorAtNext(pot_evap_key_, Amanzi::Tags::NEXT, *S_, pot_evap_key_);
  requireEvaluatorAtNext(pot_trans_key_, Amanzi::Tags::NEXT, *S_, pot_trans_key_);

  Driver::parseParameterList();

  // construct TimeAdvancer here so time_advancer_->setup() is called in Driver::setup()
  // before State::Setup() allocates memory.
  //
  // Build a combined plist the same way ATSDriver::createTimeAdvancer_() does.
  // ELM controls when checkpoints are written, so the checkpoint sublist may
  // set file names but not a schedule.
  auto ta_plist = Teuchos::rcp(new Teuchos::ParameterList(plist_->sublist("cycle driver")));
  if (plist_->isSublist("checkpoint")) {
    const auto& chkp_list = plist_->sublist("checkpoint");
    for (auto entry = chkp_list.begin(); entry != chkp_list.end(); ++entry) {
      const std::string& name = chkp_list.name(entry);
      if (Keys::starts_with(name, "cycles") || Keys::starts_with(name, "times")) {
        Errors::Message msg;
        msg << "ELM_ATSDriver: checkpoint parameter \"" << name
            << "\" is not allowed; ELM controls when ATS checkpoints are written.";
        Exceptions::amanzi_throw(msg);
      }
    }
    ta_plist->sublist("checkpoint") = chkp_list;
  }
  // files are numbered by ELM's nstep, e.g. elm.ats.checkpoint-0000005.h5
  auto& ta_chkp_list = ta_plist->sublist("checkpoint");
  if (!ta_chkp_list.isParameter("file name base"))
    ta_chkp_list.set<std::string>("file name base", "elm.ats.checkpoint-");
  if (!ta_chkp_list.isParameter("file name digits"))
    ta_chkp_list.set<int>("file name digits", 7);
  if (plist_->isSublist("observations"))
    ta_plist->sublist("observations") = plist_->sublist("observations");
  if (plist_->isSublist("visualization"))
    ta_plist->sublist("visualization") = plist_->sublist("visualization");
  if (plist_->isSublist("visualization failed"))
    ta_plist->sublist("visualization failed") = plist_->sublist("visualization failed");

  time_advancer_ = Teuchos::rcp(new ATS::TimeAdvancer(
            ta_plist,
            S_, pk_, tsm_,
            Amanzi::Tags::CURRENT, Amanzi::Tags::NEXT,
            vo_, wallclock_timer_));

  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "  ... completed: ";
    reportOneTimer_("2a: parseParameterList");
  }
}


void
ELM_ATSDriver::setup()
{
  Teuchos::OSTab tab = vo_->getOSTab();
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "================================================================================"
               << std::endl
               << "Beginning setup stage..." << std::endl
               << std::flush;
  }

  // variables needed for unit changes
  requireEvaluatorAtNext(surf_cv_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(cv_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  requireEvaluatorAtNext(surf_mol_dens_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(mol_dens_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  // ELM --> ATS variables
  // -- parameters set by ELM
  requireEvaluatorAtNext(base_poro_key_, Amanzi::Tags::NEXT, *S_, base_poro_key_)
    .SetMesh(mesh_subsurf_)->SetComponent("cell", AmanziMesh::CELL, 1);

  // -- potential fluxes
  requireEvaluatorAtNext(gross_water_source_key_, Amanzi::Tags::NEXT, *S_, gross_water_source_key_)
    .SetMesh(mesh_surf_)->SetComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(pot_evap_key_, Amanzi::Tags::NEXT, *S_, pot_evap_key_)
    .SetMesh(mesh_surf_)->SetComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(pot_trans_key_, Amanzi::Tags::NEXT, *S_, pot_trans_key_)
    .SetMesh(mesh_surf_)->SetComponent("cell", AmanziMesh::CELL, 1);

  // -- water contents at the OLD time -- note, these are already primary and
  // -- owned by overland flow.
  requireEvaluatorAtCurrent(wc_key_, Amanzi::Tags::CURRENT, *S_)
    .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtCurrent(surf_wc_key_, Amanzi::Tags::CURRENT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  // save a copy for debugging!
  requireEvaluatorAtCurrent("elm_old_water_content", Amanzi::Tags::NEXT, *S_, "elm_old_water_content")
    .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtCurrent("surface-elm_old_water_content", Amanzi::Tags::NEXT, *S_, "surface-elm_old_water_content")
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  // ATS --> ELM variables
  requireEvaluatorAtNext(pd_key_, Amanzi::Tags::NEXT, *S_)
   .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(zwt_key_, Amanzi::Tags::NEXT, *S_)
   .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(sat_key_, Amanzi::Tags::NEXT, *S_)
   .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(pres_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_subsurf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  requireEvaluatorAtNext(evap_key_, Amanzi::Tags::NEXT, *S_)
   .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(col_trans_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(col_baseflow_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  requireEvaluatorAtNext(col_runoff_key_, Amanzi::Tags::NEXT, *S_)
    .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);

  // mesh info -- optional!
  if (S_->HasEvaluatorList(lat_key_)) {
    requireEvaluatorAtNext(lat_key_, Amanzi::Tags::NEXT, *S_)
      .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
    requireEvaluatorAtNext(lon_key_, Amanzi::Tags::NEXT, *S_)
      .SetMesh(mesh_surf_)->AddComponent("cell", AmanziMesh::CELL, 1);
  }

  // This must be last always -- it allocates memory calling State::setup, so
  // all other setup must be done.
  Driver::setup();
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "  ... completed: ";
    reportOneTimer_("2b: setup");
  }
}


//
// dz & depth are currently ignored -- presumed identical between ATS & ELM
//
ELM_ATSDriver::MeshInfo ELM_ATSDriver::getMeshInfo()
{
  ELM_ATSDriver::MeshInfo info;
  info.ncols_local = ncolumns;
  info.ncols_global = mesh_surf_->getMap(AmanziMesh::Entity_kind::CELL, false).NumGlobalElements();
  info.nlevgrnd = ncells_per_col_;

  // compute dzs on one column only -- presumed terrain following!
  info.dzs.resize(ncells_per_col_);
  const auto& col_cells = mesh_subsurf_->columns.getCells(0);
  double surface_area = mesh_surf_->getCellVolume(0);
  for (int i = 0; i != ncells_per_col_; ++i) {
    info.dzs[i] = mesh_subsurf_->getCellVolume(i) / surface_area;
  }

  // surface area
  info.areas.resize(ncolumns);
  for (int i = 0; i != ncolumns; ++i) {
    info.areas[i] = mesh_surf_->getCellVolume(i);
  }

  // lat/lon - optional
  info.latitudes.resize(ncolumns, -1.);
  info.longitudes.resize(ncolumns, -1.);

  if (S_->HasEvaluator(lat_key_, Tags::NEXT)) {
    S_->GetEvaluator(lat_key_, Tags::NEXT).Update(*S_, "ELM ATS driver");
    S_->GetEvaluator(lon_key_, Tags::NEXT).Update(*S_, "ELM ATS driver");
    const Epetra_MultiVector& lat = *S_->Get<CompositeVector>(lat_key_, Tags::NEXT)
      .ViewComponent("cell", false);
    const Epetra_MultiVector& lon = *S_->Get<CompositeVector>(lon_key_, Tags::NEXT)
      .ViewComponent("cell", false);

    for (int i = 0; i != ncolumns; ++i) {
      info.latitudes[i] = lat[0][i];
      info.longitudes[i] = lon[0][i];
    }
  }
  return info;
}


void ELM_ATSDriver::initialize()
{
  Teuchos::OSTab tab = vo_->getOSTab();
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "================================================================================"
               << std::endl
               << "Beginning initialize stage..." << std::endl
               << std::flush;
  }

  // some parameters have been initialized in ELM
  S_->GetRecordW(base_poro_key_, Tags::NEXT, base_poro_key_).set_initialized();

  // for debugging
  initValue_("elm_old_water_content");
  initValue_("surface-elm_old_water_content");

  // set as zero and tag as initialized
  initValue_(gross_water_source_key_);
  initValue_(pot_trans_key_);
  initValue_(pot_evap_key_);

  // no current evaluators for these, treat as primary
  initValue_(col_baseflow_key_);
  initValue_(col_runoff_key_);

  // initialize ATS data, commit initial conditions; TimeAdvancer::initialize()
  // backs up mesh coordinates and dumps IC vis/obs (no IC checkpoint for ELM).
  Driver::initialize();

  // initialize has to convert IC for water content into ELM units
  // convert ATS water content units [mol] to ELM units [m^3 water per m^3 volume] before returning control to ELM
  {
    auto& wc = *S_->GetW<CompositeVector>(wc_key_, Tags::NEXT,
            S_->GetRecord(wc_key_, Tags::NEXT).owner()).ViewComponent("cell", false);
    const auto& cv = *S_->Get<CompositeVector>(cv_key_, Tags::NEXT).ViewComponent("cell", false);
    const auto& n_liq = *S_->Get<CompositeVector>(mol_dens_key_, Tags::NEXT).ViewComponent("cell", false);
    for (int c = 0; c != wc.MyLength(); ++c) {
      wc[0][c] = wc[0][c] / cv[0][c] / n_liq[0][c];
    }
  }

  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "  ... completed: ";
    reportOneTimer_("3: initialize");
  }
}



void ELM_ATSDriver::advance(double dt)
{
  Teuchos::OSTab tab = vo_->getOSTab();
  {
    Teuchos::TimeMonitor timer(*timers_.at("4: solve"));

    AMANZI_ASSERT(std::abs(S_->get_time(Amanzi::Tags::NEXT) - S_->get_time(Amanzi::Tags::CURRENT)) <
                  1.e-4);

    double t_now = S_->get_time(Amanzi::Tags::CURRENT);

    if (vo_->os_OK(Teuchos::VERB_LOW)) {
      *vo_->os()
        << "================================================================================"
        << std::endl
        << std::endl
        << "ELM Cycle = " << elm_cycle_ << ",  Time [days] = " << std::setprecision(16)
        << t_now / (60 * 60 * 24) << ",  dt [days] = " << std::setprecision(16)
        << dt / (60 * 60 * 24) << std::endl
        << "================================================================================"
        << std::endl;
    }

    // make sure everything ELM just handed us is valid before using it
    //
    // probably should turn this off for production, or put behind a DEBUG
    // compiler directive
    checkELMData_();

    // convert ELM water content units [m^3 water per m^3 volume] to ATS units [mol] before solving.
    //
    // NOTE: these were just marked as changed in a call to getFieldPtrW so no
    // need to mark them as changed again.
    // -- subsurface wc in volumetric water content --> mols
    {
      auto& wc = *S_->GetW<CompositeVector>(wc_key_, Tags::CURRENT,
              S_->GetRecord(wc_key_, Tags::CURRENT).owner()).ViewComponent("cell", false);
      const auto& cv = *S_->Get<CompositeVector>(cv_key_, Tags::NEXT).ViewComponent("cell", false);
      const auto& n_liq = *S_->Get<CompositeVector>(mol_dens_key_, Tags::NEXT).ViewComponent("cell", false);
      for (int c = 0; c != wc.MyLength(); ++c) {
        wc[0][c] = wc[0][c] * cv[0][c] * n_liq[0][c];
      }
    }

    // -- surface wc in m ponded depth --> mols
    {
      auto& surf_wc = *S_->GetW<CompositeVector>(surf_wc_key_, Tags::CURRENT,
              S_->GetRecord(surf_wc_key_, Tags::CURRENT).owner()).ViewComponent("cell", false);
      const auto& surf_cv = *S_->Get<CompositeVector>(surf_cv_key_, Tags::NEXT).ViewComponent("cell", false);
      const auto& surf_n_liq = *S_->Get<CompositeVector>(surf_mol_dens_key_, Tags::NEXT).ViewComponent("cell", false);
      for (int c = 0; c != surf_wc.MyLength(); ++c) {
        surf_wc[0][c] = surf_wc[0][c] * surf_cv[0][c] * surf_n_liq[0][c];
      }
    }

    // -- save the old values in a new vector so they show up in vis for debugging
    {
      const auto& wc = *S_->Get<CompositeVector>(wc_key_, Tags::CURRENT).ViewComponent("cell", false);
      auto& wc_old = *S_->GetW<CompositeVector>("elm_old_water_content", Tags::NEXT, "elm_old_water_content")
        .ViewComponent("cell", false);
      wc_old = wc;

      const auto& surf_wc = *S_->Get<CompositeVector>(surf_wc_key_, Tags::CURRENT).ViewComponent("cell", false);
      auto& surf_wc_old = *S_->GetW<CompositeVector>("surface-elm_old_water_content", Tags::NEXT, "surface-elm_old_water_content")
        .ViewComponent("cell", false);
      surf_wc_old = surf_wc;
    }

    // advance from t_now to t_now+dt; TimeAdvancer handles subcycling internally
    bool fail = time_advancer_->advance(t_now, t_now + dt);
    if (fail) {
      Errors::Message msg("ELM_ATSDriver: advance(dt) failed.  Make ATS subcycle for proper ELM use.");
      Exceptions::amanzi_throw(msg);
    }

    // convert ATS water content units [mol] to ELM units [m^3 water per m^3 volume] before returning control to ELM
    {
      auto& wc = *S_->GetW<CompositeVector>(wc_key_, Tags::NEXT,
              S_->GetRecord(wc_key_, Tags::NEXT).owner()).ViewComponent("cell", false);
      const auto& cv = *S_->Get<CompositeVector>(cv_key_, Tags::NEXT).ViewComponent("cell", false);
      const auto& n_liq = *S_->Get<CompositeVector>(mol_dens_key_, Tags::NEXT).ViewComponent("cell", false);
      for (int c = 0; c != wc.MyLength(); ++c) {
        wc[0][c] = wc[0][c] / cv[0][c] / n_liq[0][c];
      }
    }
  }
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "  ... completed: ";
    reportOneTimer_("4: solve");
  }

  ++elm_cycle_;
}


// Checks the data set by ELM (through getFieldPtrW) for NaNs, infs, and
// out-of-range values.  Must be called before water contents are converted
// from ELM units to ATS units.  Every rank throws if any rank finds a bad
// value, so that the failure is collective.
void ELM_ATSDriver::checkELMData_()
{
  const double inf = std::numeric_limits<double>::infinity();
  std::stringstream errs;
  int nbad = 0;

  // parameters [-]
  nbad += checkField_(base_poro_key_, Tags::NEXT, false, 0., 1., errs);

  // potential fluxes -- sign is not constrained (e.g. condensation, dew)
  nbad += checkField_(gross_water_source_key_, Tags::NEXT, true, -inf, inf, errs);
  nbad += checkField_(pot_evap_key_, Tags::NEXT, true, -inf, inf, errs);
  nbad += checkField_(pot_trans_key_, Tags::NEXT, true, -inf, inf, errs);

  // old water contents, still in ELM units: ponded depth [m] and volumetric
  // water content [m^3 water / m^3 volume]
  nbad += checkField_(surf_wc_key_, Tags::CURRENT, true, 0., inf, errs);
  nbad += checkField_(wc_key_, Tags::CURRENT, false, 0., 1., errs);

  int nbad_global = 0;
  comm_->SumAll(&nbad, &nbad_global, 1);
  if (nbad_global > 0) {
    if (nbad > 0) {
      std::cerr << "ELM_ATSDriver: invalid data from ELM at ELM cycle " << elm_cycle_
                << " on rank " << comm_->MyPID() << ":" << std::endl
                << errs.str();
    }
    Errors::Message msg;
    msg << "ELM_ATSDriver: " << nbad_global << " invalid values passed from ELM at ELM cycle "
        << elm_cycle_ << " (see stderr for details).";
    Exceptions::amanzi_throw(msg);
  }
}


// Checks one field for non-finite values and values outside of [lower, upper].
// Writes a line for each of (up to) the first 10 bad values to os, and returns
// the number of bad values.
int ELM_ATSDriver::checkField_(const Key& key, const Tag& tag, bool on_surface,
                               double lower, double upper, std::ostream& os)
{
  const auto& vec = *S_->Get<CompositeVector>(key, tag).ViewComponent("cell", false);
  const auto& mesh = on_surface ? *mesh_surf_ : *mesh_subsurf_;

  int nbad = 0;
  for (int c = 0; c != vec.MyLength(); ++c) {
    double val = vec[0][c];
    if (!std::isfinite(val) || val < lower || val > upper) {
      if (nbad < 10) {
        // cell indexing matches ELM's, which is column-major in subsurface cells
        int col = on_surface ? c : c / ncells_per_col_;
        os << "  " << key << "@" << tag.get() << " = " << val << " (valid range [" << lower
           << ", " << upper << "]) in column " << col << " (ELM local index " << col + 1 << ")";
        if (!on_surface) os << ", level " << c % ncells_per_col_ + 1;
        os << ", cell GID " << mesh.getEntityGID(AmanziMesh::Entity_kind::CELL, c) << std::endl;
      }
      ++nbad;
    }
  }
  if (nbad > 10) os << "  ... and " << nbad - 10 << " more bad values in " << key << std::endl;
  return nbad;
}


void ELM_ATSDriver::visualize()
{
  time_advancer_->visualize(true);
}


void ELM_ATSDriver::checkpoint(int elm_nstep)
{
  time_advancer_->checkpoint(true, elm_nstep);
}


void ELM_ATSDriver::setRestart(const std::string& dir, int elm_nstep)
{
  restart_ = true;
  restart_filename_ =
    (std::filesystem::path(dir) / time_advancer_->checkpointFilename(elm_nstep)).string();
  if (vo_->os_OK(Teuchos::VERB_LOW))
    *vo_->os() << "Restarting from checkpoint: " << restart_filename_ << std::endl;
}


// simulates external timeloop with dt coming from calling model
void ELM_ATSDriver::advanceTest()
{
  while (S_->get_time() < t1_) {
    // use dt from ATS for testing
    double dt = pk_->get_dt();
    // call main method
    advance(dt);
  }
}

void ELM_ATSDriver::finalize()
{
  Teuchos::OSTab tab = vo_->getOSTab();
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "================================================================================"
               << std::endl
               << "Beginning finalize stage..." << std::endl
               << std::flush;
  }
  Driver::finalize(false);
  if (vo_->os_OK(Teuchos::VERB_LOW)) {
    *vo_->os() << "  ... completed: ";
    reportOneTimer_("5: finalize");
  }
}


void ELM_ATSDriver::initValue_(const Key& key, double value)
{
  auto& vec = S_->GetW<CompositeVector>(key, Tags::NEXT, key);
  vec.PutScalar(value);
  S_->GetRecordW(key, Tags::NEXT, key).set_initialized();
}


void ELM_ATSDriver::setScalar(const ELM::VarID& scalar_id, double in)
{
  // ELM owns the clock: TIME, set before initialize(), is the start time
  // (overridden by the checkpoint time on restart).
  if (scalar_id == ELM::VarID::TIME) t0_ = in;
  KeyTag scalar_key = key_map_.at(scalar_id);
  S_->GetW<double>(scalar_key.first, scalar_key.second, scalar_key.first) = in;
}

double ELM_ATSDriver::getScalar(const ELM::VarID& scalar_id)
{
  KeyTag scalar_key = key_map_.at(scalar_id);
  return S_->Get<double>(scalar_key.first, scalar_key.second);
}


double const *
ELM_ATSDriver::getFieldPtr(const ELM::VarID& var_id)
{
  Amanzi::KeyTag var_key = key_map_.at(var_id);
  if (S_->HasEvaluator(var_key.first, var_key.second)) {
    S_->GetEvaluator(var_key.first, var_key.second).Update(*S_, std::string("elm_ats_driver_on_"+domain_subsurf_));
  }

  return &(*S_->Get<CompositeVector>(var_key.first, var_key.second).ViewComponent("cell", false))[0][0];
}

double *
ELM_ATSDriver::getFieldPtrW(const ELM::VarID& var_id)
{
  Amanzi::KeyTag var_key = key_map_.at(var_id);
  Amanzi::changedEvaluatorPrimary(var_key.first, var_key.second, *S_);

  Amanzi::Key owner = S_->GetRecord(var_key.first, var_key.second).owner();
  return &(*S_->GetW<CompositeVector>(var_key.first, var_key.second, owner).ViewComponent("cell", false))[0][0];
}


} // namespace ATS
