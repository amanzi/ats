/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Ethan Coon (ecoon@lanl.gov)
*/

//! Two-phase, variable density Richards equation.
/*!

Solves Richards equation:

.. math::
  \frac{\partial \Theta}{\partial t} - \nabla \cdot \frac{k_r n_l}{\mu} K ( \nabla p + \rho g \hat{z} ) = Q_w

`"PK type`" = `"richards flow`"

.. _pk-richards-flow-spec:
.. admonition:: pk-richards-flow-spec

   * `"domain`" ``[string]`` **"domain"**  Defaults to the subsurface mesh.

   * `"primary variable key`" ``[string]`` **DOMAIN-pressure** The primary
     variable associated with this PK.

   * `"boundary conditions`" ``[list]`` Defaults to Neuman, 0 normal
     flux.  See :ref:`Flow-specific Boundary Conditions`

   IF

   * `"source term`" ``[bool]`` **false** Is there a source term?

   THEN

   * `"source key`" ``[string]`` **DOMAIN-water_source** Typically not
     set, as the default is good. :math:`[mol \, s^{-1}]`
   * `"explicit source term`" ``[bool]`` **false** Apply the source
     term from the previous timestep (source is lagged).

   END

   * `"permeability rescaling`" ``[double]`` **1e7** Typically 1e7 or order
     :math:`sqrt(K)` is about right.  This rescales both the relative and
     absolute permeabilities to avoid multiplying small numbers (absolute
     permeability) by a large number (:math:`\rho / \mu`).

   Math and solver algorithm options:

   * `"absolute error tolerance`" ``[double]`` **2750.0** in units of :math:`[mol]`.

   * `"inverse`" ``[inverse-spec]`` **optional** The inverse used for
     preconditioning in a non-globally coupled problem.  See :ref:`Inverse`.

   * `"diffusion`" ``[pde-diffusion-typedinline-spec]`` The (forward) diffusion
     operator, see :ref:`Diffusion`.

   * `"diffusion preconditioner`" ``[pde-diffusion-spec]``
     **optional** The inverse of the diffusion operator.  See
     :ref:`Diffusion`.  Typically this is only needed to set Jacobian
     options, as all others probably should match those in
     `"diffusion`", and default to those values.

   * `"compute boundary values`" ``[bool]`` **false** Used to include boundary
     face unknowns on diffusion discretizations that are cell-only (e.g. FV).
     This can be useful for surface flow or other wierd boundary conditions.
     Usually provided by MPCs that need them.

   * `"accumulation preconditioner`" ``[pde-accumulation-spec]`` **optional**
     The inverse of the accumulation operator.  See :ref:`Accumulation`.
     Typically not provided by users, as defaults are sufficient.

   * `"surface rel perm strategy`" ``[string]`` **none** Approach for
     specifying the relative permeabiilty on the surface face.  `"clobber`" is
     frequently used for cases where a surface rel perm will be provided.
     TODO: this should be absorbed into an evaluator.  One of:

     - `"none`" : use the upwind direction to determine whether to
       use the boundary face or internal cell
     - `"clobber`" : always use the boundary face rel perm
     - `"max`" : use the max of the boundary face and internal cell
       values
     - `"unsaturated`" : Uses the boundary face when the internal
       cell is not saturated.

   * `"relative permeability method`" ``[string]`` **upwind with Darcy
     flux** Relative permeability is defined on cells, but must be
     calculated on faces to multiply a flux.  There are several
     methods commonly used.  Note these can significantly change
     answers -- you don't want to change these unless you know what
     they mean.  One of:

     - `"upwind with Darcy flux`" First-order upwind method that is
       most common
     - `"upwind with gravity`" Upwinds according to the gravitational
       flux direction
     - `"cell centered`" This corresponds to the harmonic mean, and is
       most accurate if the problem is always wet, but has issues
       when it is dry.
     - `"arithmetic mean`" Face value is the mean of the neighboring
       cells.  Not a good method.

   * `"upwind flux epsilon`" ``[double]`` For `"upwind with Darcy
     flux`", the window, in `"upwind flux epsilon units`", below which
     relative permeability (and its derivative) blends from the upwind value
     (see `"upwind smoothing method`"), smoothing the switch in upwind
     direction.  If given, `"upwind flux epsilon units`" must also be given.
     Defaults to 1 for `"potential difference [Pa]`" and 1e-5 for `"flux`".

   * `"upwind flux epsilon units`" ``[string]`` **potential difference [Pa]**
     Units of `"upwind flux epsilon`", which may be given alone to select a
     scheme with its default epsilon.  One of:

     - `"potential difference [Pa]`" The window is on the potential difference
       across the face, independent of permeability and mesh.  Default
       epsilon is 1 Pa.
     - `"flux`" The legacy window, used by earlier versions of ATS, on the
       flux direction: permeability (times the permeability rescaling) times
       the potential gradient, integrated over the face.  Its meaning
       therefore depends on permeability and cell size.  Default epsilon is
       1e-5, and the derivative of relative permeability uses a window 1e-3
       times as large.  Inputs from earlier versions that set `"upwind flux
       epsilon`" should use this to recover their old behavior.

   * `"upwind smoothing method`" ``[string]`` **minimum** For
     `"upwind with Darcy flux`", what relative permeability blends toward
     within the `"upwind flux epsilon`" window. One of:

     - `"arithmetic mean`" Blends linearly to the mean of the two cells at
       zero potential difference.  The face flux is not monotone in the
       potential difference when flow is toward the cell with relative
       permeability more than three times that of the upwind cell (e.g.
       draining onto a water table).
     - `"minimum`" Blends (by a smoothstep) to the smaller of the two cells at
       zero potential difference.  The face flux is monotone in the potential
       difference, and no flux is drawn from a cell with zero relative
       permeability.

   Globalization and other process-based hacks:

   * `"modify predictor with consistent faces`" ``[bool]`` **false** In a
     face+cell diffusion discretization, this modifies the predictor to make
     sure that faces, which are a DAE, are consistent with the predicted cells
     (i.e. face fluxes from each sides match).

   * `"modify predictor for flux BCs`" ``[bool]`` **false** Infiltration into
     dry ground can be hard on solvers -- this tries to do the local nonlinear
     problem to ensure that face pressures are consistent with the
     prescribed flux in a predictor.

   * `"modify predictor via water content`" ``[bool]`` **false** Modifies the
     predictor using the method of Krabbenhoft [??] paper.  Effectively does a
     change of variables, extrapolating not in pressure but in water content,
     then takes the smaller of the two extrapolants.

   * `"max valid change in saturation in a timestep [-]`" ``[double]`` **-1**
     Rejects timesteps whose max saturation change is greater than this value.
     This can be useful to ensure temporally resolved solutions.  Usually a
     good value is 0.1 or 0.2.

   * `"max valid change in ice saturation in a timestep [-]`" ``[double]``
     **-1** Rejects timesteps whose max ice saturation change is greater than
     this value.  This can be useful to ensure temporally resolved solutions.
     Usually a good value is 0.1 or 0.2.

   * `"limit correction to pressure change [Pa]`" ``[double]`` **-1** If > 0,
     this limits an iterate's max pressure change to this value.  Not usually
     helpful.

   * `"limit correction to pressure change when crossing atmospheric [Pa]`" ``[double]`` **-1**
     If > 0, this limits an iterate's max pressure change
     to this value when they cross atmospheric pressure.  Not usually helpful.

   Algorithmic physics control:

   IF

   * `"coupled to surface via flux`" ``[bool]`` **false** If true, apply
     surface boundary conditions from an exchange flux.  Note, if this is a
     coupled problem, it is probably set by the MPC.  No need for a user to
     set it.

   THEN

   * `"surface-subsurface flux key`" ``[string]`` **DOMAIN-surface_subsurface_flux**

   END

   * `"coupled to surface via head`" ``[bool]`` **false** If true, apply
     surface boundary conditions from the surface pressure (Dirichlet).

   INCLUDES:

   - ``[pk-physical-bdf-default-spec]`` A :ref:`PK: Physical and BDF` spec.

   EVALUATORS:
   - `"conserved quantity`"
   - `"mass density`"
   - `"molar density`"
   - `"permeability`"
   - `"conductivity`"
   - `"saturation`"

   KEYS:

   - `"conserved quantity`" **DOMAIN-water_content**
   - `"mass density`" **DOMAIN-mass_density_liquid**
   - `"molar density`" **DOMAIN-molar_density_liquid**
   - `"permeability key`" **DOMAIN-permeability**
   - `"conductivity key`" **DOMAIN-relative_permeability**
   - `"upwind conductivity key`" ``[string]``
     **DOMAIN-upwind_relative_permeability** upwinded (face-based) scalar
     coefficient of the permeability.  Note the units of this are strange, but
     this represents :math:`\frac{n_l k_r}{\mu}` ``[mol kg^-1 s^1 m^-2]``
   - `"darcy flux key`" **DOMAIN-water_flux** water flux across a face ``[mol s^-1]``
   - `"darcy flux direction key`" **DOMAIN-water_flux_direction**
     direction of the darcy flux (used in upwinding :math:`k_r`) ``[??]``
   - `"darcy velocity key`" **DOMAIN-darcy_velocity** darcy velocity
     vector, interpolated from faces to cells ``[m s^-1]``
   - `"saturation key`" **DOMAIN-saturation_liquid** ``[-]``

*/

#ifndef PK_FLOW_RICHARDS_HH_
#define PK_FLOW_RICHARDS_HH_

#include "wrm_partition.hh"
#include "BoundaryFunction.hh"
#include "upwinding.hh"
#include "upwind_total_flux.hh"

#include "EvaluatorPrimary.hh"
#include "PDE_DiffusionFactory.hh"
#include "PDE_Accumulation.hh"
#include "PK_Factory.hh"
#include "pk_physical_bdf_default.hh"

namespace Amanzi {

// forward declarations
class MPCSubsurface;
class PredictorDelegateBCFlux;
namespace WhetStone {
class Tensor;
}

namespace Flow {

class Richards : public PK_PhysicalBDF_Default {
 public:
  Richards(Teuchos::ParameterList& pk_tree,
           const Teuchos::RCP<Teuchos::ParameterList>& plist,
           const Teuchos::RCP<State>& S,
           const Teuchos::RCP<TreeVector>& solution);

  virtual ~Richards() {}

  // call to allow a PK to modify its own list or lists of its children.
  virtual void parseParameterList() override;

  // -- Set requirements of data and evaluators
  virtual void Setup() override;

  // -- Initialize owned (dependent) variables.
  virtual void Initialize() override;

  // -- Finalize a step as successful at the given tag.
  virtual void CommitStep(double t_old, double t_new, const Tag& tag) override;

  // -- Is the previous step valid
  virtual bool IsValid(const Teuchos::RCP<const TreeVector>& u) override;

  // ConstantTemperature is a BDFFnBase
  // computes the non-linear functional g = g(t,u,udot)
  virtual void FunctionalResidual(double t_old,
                                  double t_new,
                                  Teuchos::RCP<const TreeVector> u_old,
                                  Teuchos::RCP<TreeVector> u_new,
                                  Teuchos::RCP<TreeVector> g) override;

  // applies preconditioner to u and returns the result in Pu
  virtual int ApplyPreconditioner(Teuchos::RCP<const TreeVector> u,
                                  Teuchos::RCP<TreeVector> Pu) override;

  // updates the preconditioner
  virtual void UpdatePreconditioner(double t, Teuchos::RCP<const TreeVector> up, double h) override;

  virtual bool ModifyPredictor(double h,
                               Teuchos::RCP<const TreeVector> u0,
                               Teuchos::RCP<TreeVector> u) override;

  // problems with pressures -- setting a range of admissible pressures
  virtual bool IsAdmissible(Teuchos::RCP<const TreeVector> up) override;

  // evaluating consistent faces for given BCs and cell values
  virtual void CalculateConsistentFaces(const Teuchos::Ptr<CompositeVector>& u);

  // methods used only for testing
  Teuchos::RCP<Operators::Operator> get_operator() { return matrix_; }
  void set_fixed_kr(bool fixed = true) { fixed_kr_ = fixed; }

 protected:
  // Create of physical evaluators.
  virtual void SetupPhysicalEvaluators_();
  virtual void SetupRichardsFlow_();
  // customization of upwinding
  virtual void RequireNonlinearCoefficient_(const Key& key, const std::string& coef_location);

  // boundary condition members
  void ComputeBoundaryConditions_(const Tag& tag);
  virtual void UpdateBoundaryConditions_(const Tag& tag, bool kr = true);

  // -- builds tensor K, along with faced-based Krel if needed by the rel-perm method
  virtual bool UpdatePermeabilityData_(const Tag& tag);
  virtual bool UpdatePermeabilityDerivativeData_(const Tag& tag);

  // -- the flux direction, divided by the two-point transmissibility of each
  //    face, is the potential difference across the face [Pa]
  void UpdateFaceTransmissibility_();
  Operators::UpwindTotalFlux::Smoothing UpwindSmoothing_() const;
  void NormalizeFluxDirection_(CompositeVector& flux_dir);
  void ParseUpwindFluxEpsilon_();

  virtual void InitializeHydrostatic_(const Tag& tag);

  // physical methods
  // -- diffusion term
  virtual void ApplyDiffusion_(const Tag& tag, const Teuchos::Ptr<CompositeVector>& g);

  // virtual void AddVaporDiffusionResidual_(const Tag& tag,
  //         const Teuchos::Ptr<CompositeVector>& g);
  // virtual void ComputeVaporDiffusionCoef(const Tag& tag,
  //                                        Teuchos::RCP<CompositeVector>& vapor_diff,
  //                                        std::string var_name);

  // -- accumulation term
  virtual void AddAccumulation_(const Teuchos::Ptr<CompositeVector>& g);

  // -- Add any source terms into the residual.
  virtual void AddSources_(const Tag& tag, const Teuchos::Ptr<CompositeVector>& f);
  virtual void AddSourcesToPrecon_(double h);

  // Nonlinear version of CalculateConsistentFaces()
  // virtual void CalculateConsistentFacesForInfiltration_(
  //     const Teuchos::Ptr<CompositeVector>& u);
  virtual bool ModifyPredictorConsistentFaces_(double h, Teuchos::RCP<TreeVector> u);
  virtual bool ModifyPredictorWC_(double h, Teuchos::RCP<TreeVector> u);
  virtual bool ModifyPredictorFluxBCs_(double h, Teuchos::RCP<TreeVector> u);

  // virtual void PreconWC_(Teuchos::RCP<const TreeVector> u, Teuchos::RCP<TreeVector> Pu);

  // -- Possibly modify the correction before it is applied
  virtual AmanziSolvers::FnBaseDefs::ModifyCorrectionResult ModifyCorrection(
    double h,
    Teuchos::RCP<const TreeVector> res,
    Teuchos::RCP<const TreeVector> u,
    Teuchos::RCP<TreeVector> du) override;

 protected:
  // control switches
  Operators::UpwindMethod Krel_method_;
  bool infiltrate_only_if_unfrozen_;
  bool modify_predictor_with_consistent_faces_;
  bool modify_predictor_wc_;
  bool symmetric_;
  bool is_source_term_;
  bool is_source_term_differentiable_;
  bool explicit_source_;
  std::string clobber_policy_;
  bool clobber_boundary_flux_dir_;

  // coupling terms
  bool coupled_to_surface_via_head_; // surface-subsurface Dirichlet coupler
  bool coupled_to_surface_via_flux_; // surface-subsurface Neumann coupler

  bool compute_boundary_values_;

  // -- water coupler coupling parameters
  double surface_head_cutoff_;
  double surface_head_cutoff_alpha_;
  double surface_head_eps_;

  // permeability
  Teuchos::RCP<Operators::Upwinding> upwinding_;
  Teuchos::RCP<Operators::Upwinding> upwinding_deriv_;
  Teuchos::RCP<CompositeVector> face_trans_;
  bool normalize_flux_dir_;
  double upwind_flux_eps_;
  double upwind_flux_eps_deriv_;
  Teuchos::RCP<Flow::WRMPartition> wrms_;
  bool upwind_from_prev_flux_;

  // mathematical operators
  Teuchos::RCP<Operators::Operator> matrix_; // pc in PKPhysicalBDFBase
  Teuchos::RCP<Operators::PDE_DiffusionWithGravity> matrix_diff_;
  Teuchos::RCP<Operators::PDE_DiffusionWithGravity> preconditioner_diff_;
  Teuchos::RCP<Operators::PDE_DiffusionWithGravity> face_matrix_diff_;
  Teuchos::RCP<Operators::PDE_Accumulation> preconditioner_acc_;

  // flag to do jacobian and therefore coef derivs
  bool precon_used_;
  bool jacobian_;
  int iter_;
  double iter_counter_time_;
  int jacobian_lag_;

  // residual vector for vapor diffusion
  Teuchos::RCP<CompositeVector> res_vapor;
  // note PC is in PKPhysicalBDFBase

  // boundary condition data
  Teuchos::RCP<Functions::BoundaryFunction> bc_pressure_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_head_;
  int bc_head_global_count_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_level_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_flux_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_seepage_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_seepage_infilt_;
  bool bc_seepage_infilt_explicit_;
  Teuchos::RCP<Functions::BoundaryFunction> bc_infiltration_;
  double bc_rho_water_;

  // delegates
  bool modify_predictor_bc_flux_;
  bool modify_predictor_first_bc_flux_;
  Teuchos::RCP<PredictorDelegateBCFlux> flux_predictor_;

  // is vapor turned on
  bool vapor_diffusion_;

  // permeability scaling and metadata
  double perm_scale_;
  int perm_tensor_rank_;
  int num_perm_vals_;

  // limiters
  double p_limit_;
  double patm_limit_;

  // valid step controls
  double sat_change_limit_;
  double sat_ice_change_limit_;

  // keys
  Key mass_dens_key_;
  Key molar_dens_key_;
  Key perm_key_;
  Key coef_key_;
  Key uw_coef_key_, duw_coef_key_;
  Key flux_key_;
  Key flux_dir_key_;
  Key velocity_key_;
  Key source_key_;
  Key ss_flux_key_;
  Key ss_primary_key_;
  Key sat_key_;
  Key sat_gas_key_;
  Key sat_ice_key_;
  Key capillary_pressure_gas_liq_key_;
  Key capillary_pressure_liq_ice_key_;
  Key deform_key_;
  Key depth_key_;

  // debugging control
  bool fixed_kr_;

  // -- access methods
  virtual Teuchos::RCP<Operators::Operator> my_operator(
    const Operators::OperatorType& type) override
  {
    return matrix_;
  }

 private:
  // factory registration
  static RegisteredPKFactory<Richards> reg_;

  // Richards has a friend in couplers...
  friend class Amanzi::MPCSubsurface;
};

} // namespace Flow
} // namespace Amanzi

#endif
