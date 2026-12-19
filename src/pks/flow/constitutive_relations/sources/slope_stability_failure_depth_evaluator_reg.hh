/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Bo Gao (gaob@ornl.gov)
*/

#include "slope_stability_failure_depth_evaluator.hh"

namespace Amanzi {
namespace Flow {

// registry of method
Utils::RegisteredFactory<Evaluator, SlopeStabilityFailureDepthEvaluator>
  SlopeStabilityFailureDepthEvaluator::fac_("slope stability failure depth");

} // namespace Flow
} // namespace Amanzi
