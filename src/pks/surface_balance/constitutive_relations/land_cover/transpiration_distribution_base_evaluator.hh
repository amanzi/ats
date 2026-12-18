/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Ethan Coon (ecoon@lanl.gov)
*/

//! Shared derivatives of the transpiration distribution evaluators.
/*!

Transpiration distribution evaluators compute a subsurface transpiration from
surface quantities (e.g. potential transpiration) and subsurface quantities
(e.g. soil water potential).  Their derivatives are cell-local, and are taken
only through the subsurface dependencies listed by the derived class in
`differentiable_deps_`; all other dependencies, some of which live on the
surface mesh, are held fixed.

The default chain rule of EvaluatorSecondaryMonotype assumes all of an
evaluator's keys and dependencies share a structure, which these evaluators
do not, so it is replaced here.  Only the first key (the subsurface
transpiration) is differentiated; derivatives of any other keys are zero.

*/

#pragma once

#include "EvaluatorSecondaryMonotype.hh"

namespace Amanzi {
namespace SurfaceBalance {
namespace Relations {

class TranspirationDistributionBaseEvaluator : public EvaluatorSecondaryMonotypeCV {
 public:
  using EvaluatorSecondaryMonotypeCV::EvaluatorSecondaryMonotypeCV;

  virtual bool IsDifferentiableWRT(const State& S,
                                   const Key& wrt_key,
                                   const Tag& wrt_tag) const override;

 protected:
  virtual void UpdateDerivative_(State& S, const Key& wrt_key, const Tag& wrt_tag) override;

 protected:
  // the subsurface dependencies that transpiration is differentiated through
  std::vector<KeyTag> differentiable_deps_;
};

} // namespace Relations
} // namespace SurfaceBalance
} // namespace Amanzi
