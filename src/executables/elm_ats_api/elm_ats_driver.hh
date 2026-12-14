/*
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Joe Beisman
*/

#pragma once

#include "Teuchos_RCP.hpp"
#include "Epetra_MultiVector.h"

#include "Mesh.hh"
#include "MeshPartition.hh"
#include "Key.hh"
#include "driver.hh"

#include "ats_variables.hh"

namespace ATS {

using namespace Amanzi;

class ELM_ATSDriver : public Driver {

 public:

  struct MeshInfo {
    int ncols_local;
    int ncols_global;
    int nlevgrnd;
    std::vector<double> dzs;
    std::vector<double> areas;
    std::vector<double> latitudes;
    std::vector<double> longitudes;
  };

  ELM_ATSDriver(const Teuchos::RCP<Teuchos::ParameterList>& plist,
                const Teuchos::RCP<Teuchos::Time>& wallclock_timer,
                const Teuchos::RCP<const Teuchos::Comm<int>>& teuchos_comm,
                const Amanzi::Comm_ptr_type& comm,
                int npfts = 17);

  MeshInfo getMeshInfo();
  void parseParameterList();
  void setup();
  void initialize();
  void advance(double dt);
  void advanceTest();
  void finalize();
  void visualize();

  // Checkpoints are written only when ELM asks, numbered by ELM's step.
  void checkpoint(int elm_nstep);

  // Restart from the checkpoint in dir numbered elm_nstep.  Must be called
  // before initialize().
  void setRestart(const std::string& dir, int elm_nstep);

  void setScalar(const ELM::VarID& scalar_id, double in);
  double getScalar(const ELM::VarID& scalar_id);

  double const * getFieldPtr(const ELM::VarID& var_id);
  double * getFieldPtrW(const ELM::VarID& var_id);

  int ncolumns;

 private:
  void initValue_(const Key& key, double value = 0.);

  // Wraps a raw flux key with an EvaluatorTimeAccumulated that computes its
  // integral average over the outer ELM timestep.  Returns the averaged key.
  Key setupIntegralAverageFlux_(const Key& flux_key, ELM::VarID varid);

  void checkELMData_();
  int checkField_(const Key& key, const Tag& tag, bool on_surface,
                  double lower, double upper, std::ostream& os);

 private:
  Teuchos::RCP<Teuchos::ParameterList> elm_plist_;

  int ncells_per_col_;
  int npfts_;

  Key domain_subsurf_;
  Key domain_surf_;

  Teuchos::RCP<const AmanziMesh::Mesh> mesh_subsurf_;
  Teuchos::RCP<const AmanziMesh::Mesh> mesh_surf_;

  Key base_poro_key_;

  Key gross_water_source_key_;
  Key pot_evap_key_;
  Key pot_trans_key_;

  Key wc_key_;
  Key surf_wc_key_;

  Key pres_key_;
  Key sat_key_;
  Key pd_key_;
  Key zwt_key_;

  Key evap_key_;
  Key col_trans_key_;
  Key col_baseflow_key_;
  Key col_runoff_key_;

  Key surf_mol_dens_key_;
  Key mol_dens_key_;

  Key surf_cv_key_;
  Key cv_key_;
  Key lat_key_;
  Key lon_key_;

  std::map<ELM::VarID, KeyTag> key_map_;

  int elm_cycle_;
};


//
// Nonmember constructor/factory reads file, converts comm to the right type.
//
ELM_ATSDriver*
createELM_ATSDriver(MPI_Fint *f_comm, const char *infile, const char *logfile,
                    int verbosity, int n_debug_columns, const int *debug_columns,
                    int npfts=17);

} // namespace ATS




