/*
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Joe Beisman
           Fenming Yuan
           Ethan Coon

This file defines a C interface to the ATS library
for use with LSMs.
*/
//! Wrapper for driving ATS from ELM.

#ifndef ELM_ATS_API_HH_
#define ELM_ATS_API_HH_

#ifdef __cplusplus
extern "C" {

// opaque pointer
// external caller only sees *ELM_ATSDriver_ptr - similar to void*, but better type safety
// ATS resolves ELM_ATSDriver_ptr as real ELM_ATSDriver during linking
class ELM_ATSDriver;
typedef ELM_ATSDriver *ELM_ATSDriver_ptr;

#else
// calling code should not dereference the pointer to the ATS object
// pointer hidden behind typedef to discourage
typedef struct ELM_ATSDriver_ptr *ELM_ATSDriver_ptr;

#endif

// allocate, call constructor and cast ptr to opaque ELM_ATSDriver_ptr
//
// verbosity is ELM's ats_verbosity namelist value, which sets ATS's global
// default verbosity: 0 is "low", 1 is "medium", and 2 or greater is "high".
//
// debug_columns are n_debug_columns surface cell GIDs, which are added to the
// debug cells of the surface flow PK.
ELM_ATSDriver_ptr ats_create(MPI_Fint *f_comm, const char *input_filename,
                             const char *logfile_filename, int verbosity,
                             int n_debug_columns, const int *debug_columns);

// reinterpret as elm_ats_driver and delete (calls destructor)
void ats_delete(ELM_ATSDriver_ptr ats);


//
// Control
// -----------------------------------------------------------------------------

//
// simulation setup
//
void ats_parse_parameter_list(ELM_ATSDriver_ptr ats);


//
// This sets the decomposition
//
void ats_get_mesh_info(ELM_ATSDriver_ptr ats,
                        int * const ncols_local);

//
// These quantities should be compared against ELM to ensure consistent setup
//
void ats_get_mesh_info2(ELM_ATSDriver_ptr ats,
                       int * const ncols_local,
                       int * const ncols_global,
                       int * const nlevgrnd,
                       double * const dzs,
                       double * const areas,
                       double * const lat,
                       double * const lon);

//
// simulation setup
//
void ats_setup(ELM_ATSDriver_ptr ats);

//
// initial conditions
//
void ats_initialize(ELM_ATSDriver_ptr ats);


// call driver advance(dt)
void ats_advance(ELM_ATSDriver_ptr ats,
                 double dt);

// call driver advance_test()
void ats_advance_test(ELM_ATSDriver_ptr ats);

// Write visualization/checkpoint output for the current state, between
// (not during) advance() calls -- intended to be called whenever the
// caller (ELM) is about to write its own history/restart file, so ATS's
// output stays aligned with ELM's write cadence. force=true writes
// unconditionally; force=false only writes if ATS's own XML-configured
// "visualization"/"checkpoint" schedule requests a dump at the current
// state's cycle/time.
void ats_visualize(ELM_ATSDriver_ptr ats);
void ats_checkpoint(ELM_ATSDriver_ptr ats);


//
// Memory movement/data passing
// -----------------------------------------------------------------------------
double ats_get_scalar(ELM_ATSDriver_ptr ats, int var_id);
void ats_set_scalar(ELM_ATSDriver_ptr ats, int var_id, double in);

void ats_get_field(ELM_ATSDriver_ptr ats, int var_id, double * const out);
double const * ats_get_field_ptr(ELM_ATSDriver_ptr ats, int var_id);
double * ats_get_field_ptr_w(ELM_ATSDriver_ptr ats, int var_id);
void ats_set_field(ELM_ATSDriver_ptr ats, int var_id, double const * const in);

#ifdef __cplusplus
}
#endif

// include guard
#endif
