/*
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Joe Beisman
           Fenming Yuan
           Ethan Coon
*/
//! Wrapper for driving ATS from ELM.

#include <cfenv>

#include "elm_ats_driver.hh"
#include "elm_ats_api.h"

#ifdef __cplusplus

namespace {
  // did ATS initialize kokkos?
  bool ats_kokkos_init = false;

  // ELM debug builds enable floating point traps (-ffpe-trap), which are
  // process-wide and would also fire on benign exceptions inside ATS.  Run
  // every call into ATS in non-stop mode, and restore the caller's
  // environment (discarding any exceptions raised by ATS) on return.
  struct FPEnvGuard {
    FPEnvGuard() { feholdexcept(&env_); }
    ~FPEnvGuard() { fesetenv(&env_); }
    std::fenv_t env_;
  };
}

extern "C"
{

#endif

// allocate, call constructor and cast ptr to opaque ELM_ATSDriver_ptr
ELM_ATSDriver_ptr ats_create(MPI_Fint* f_comm,
                             const char* input_filename,
                             const char* logfile_filename,
                             int verbosity,
                             int n_debug_columns,
                             const int* debug_columns)
{
  FPEnvGuard fp_guard;
  // Initialize Kokkos if ELM hasn't already (for near future, it won't)
  if (!Kokkos::is_initialized()) {
    Kokkos::initialize();
    ats_kokkos_init = true;
  }
  return reinterpret_cast<ELM_ATSDriver_ptr>(ATS::createELM_ATSDriver(
    f_comm, input_filename, logfile_filename, verbosity, n_debug_columns, debug_columns));
}


// reinterpret as elm_ats_driver and delete (calls destructor)
void ats_delete(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  auto ats_ptr = reinterpret_cast<ATS::ELM_ATSDriver*>(ats);
  ats_ptr->finalize();
  delete ats_ptr;

  // If ATS initialized Kokkos, then finalize it here
  if (ats_kokkos_init && Kokkos::is_initialized()) {
    Kokkos::finalize();
    ats_kokkos_init = false;
  }
}


// call driver setup()
void ats_parse_parameter_list(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->parseParameterList();
}


void ats_get_mesh_info(ELM_ATSDriver_ptr ats,
                       int * const ncols_local)
{
  FPEnvGuard fp_guard;
  *ncols_local = reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->ncolumns;
}

void ats_get_mesh_info2(ELM_ATSDriver_ptr ats,
                       int * const ncols_local,
                       int * const ncols_global,
                       int * const nlevgrnd,
                       double * const dzs,
                       double * const areas,
                       double * const lat,
                       double * const lon)
{
  FPEnvGuard fp_guard;
  ATS::ELM_ATSDriver::MeshInfo info = reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->getMeshInfo();
  *ncols_local = info.ncols_local;
  *ncols_global = info.ncols_global;
  *nlevgrnd = info.nlevgrnd;
  for (int i = 0; i != info.nlevgrnd; ++i) {
    dzs[i] = info.dzs[i];
  }
  for (int i = 0; i != info.ncols_local; ++i) {
    areas[i] = info.areas[i];
    lat[i] = info.latitudes[i];
    lon[i] = info.longitudes[i];
  }
}


// call driver setup()
void ats_setup(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->setup();
}

// call driver initialize()
void ats_initialize(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->initialize();
}

// call driver advance(dt)
void ats_advance(ELM_ATSDriver_ptr ats,
                 double dt)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->advance(dt);
}


// call driver advance_test()
void ats_advance_test(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->advanceTest();
}


// call driver visualize
void ats_visualize(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->visualize();
}

// call driver checkpoint
void ats_checkpoint(ELM_ATSDriver_ptr ats)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->checkpoint();
}


//
// Memory movement/data passing
// -----------------------------------------------------------------------------
double ats_get_scalar(ELM_ATSDriver_ptr ats, int var_id)
{
  FPEnvGuard fp_guard;
  return reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->getScalar(static_cast<ATS::ELM::VarID>(var_id));
}

void ats_set_scalar(ELM_ATSDriver_ptr ats, int var_id, double in)
{
  FPEnvGuard fp_guard;
  reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->setScalar(static_cast<ATS::ELM::VarID>(var_id), in);
}

double const * ats_get_field_ptr(ELM_ATSDriver_ptr ats, int var_id)
{
  FPEnvGuard fp_guard;
  return reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->getFieldPtr(static_cast<ATS::ELM::VarID>(var_id));
}


double * ats_get_field_ptr_w(ELM_ATSDriver_ptr ats, int var_id)
{
  FPEnvGuard fp_guard;
  return reinterpret_cast<ATS::ELM_ATSDriver*>(ats)->getFieldPtrW(static_cast<ATS::ELM::VarID>(var_id));
}


#ifdef __cplusplus
}
#endif
