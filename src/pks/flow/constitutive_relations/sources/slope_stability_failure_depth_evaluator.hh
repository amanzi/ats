/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Bo Gao (gaob@ornl.gov)
*/

/*!
Evaluates the minimum safety factor for each column and the corresponding depth.
This evaluator calculates:
  - the minimum factor of safety of each column (`"surface-min_slope_stability`")
  - the depth corresponding to the min value (`"surface-min_slope_stability_depth`")
  - If a threshold is given, two other values are provided:

    - the shallowest depth with factor of safety below the threshold,
      (`"surface-threshold_shallow_depth`")
    - the deepest depth with factor of safety below the threshold,
      (`"surface-threshold_deep_depth`")
    If no cells satisfied the threshold condition, a default value -1 is returned.

`"evaluator type`" = `"slope stability failure depth`"

.. _evaluator-slope-stability-failure-depth-spec:
.. admonition:: evaluator-slope-stability-failure-depth-spec

   * `"threshold [-]`" ``[double]`` Optional, given a threshold of slope stability value, find the
     shallow and deep depth lower than that threshold.

   KEYS:

   - `"depth`" **DOMAIN-depth**
   - `"slope stability`" **DOMAIN-slope_stability**

Example:

.. code-block:: xml

  <ParameterList name="surface-min_slope_stability" type="ParameterList">
    <Parameter name="evaluator type" type="string" value="slope stability failure depth" />
    <Parameter name="threshold [-]" type="double" value="1.0" />
  </ParameterList>
*/


#pragma once

#include "Factory.hh"
#include "EvaluatorSecondaryMonotype.hh"

namespace Amanzi {
namespace Flow {

class SlopeStabilityFailureDepthEvaluator : public EvaluatorSecondaryMonotypeCV {
 public:
  explicit SlopeStabilityFailureDepthEvaluator(Teuchos::ParameterList& plist);
  SlopeStabilityFailureDepthEvaluator(const SlopeStabilityFailureDepthEvaluator& other) = default;
  Teuchos::RCP<Evaluator> Clone() const override;

 protected:
  virtual void Evaluate_(const State& S, const std::vector<CompositeVector*>& result) override;
  virtual void EvaluatePartialDerivative_(const State& S,
                                          const Key& wrt_key,
                                          const Tag& wrt_tag,
                                          const std::vector<CompositeVector*>& result) override
  {
    AMANZI_ASSERT(false);
  }
  virtual bool IsDifferentiableWRT(const State& S,
                                   const Key& wrt_key,
                                   const Tag& wrt_tag) const override
  {
    return false;
  }
  virtual void EnsureCompatibility_Structure_(State& S) override;
  virtual void EnsureCompatibility_ToDeps_(State& S) override;

 protected:
  Key domain_surf_, domain_sub_;
  Key depth_key_;
  Key ss_key_;
  Key min_depth_key_;
  Key shallow_depth_key_, deep_depth_key_;
  bool is_threshold_;
  double threshold_;

 private:
  static Utils::RegisteredFactory<Evaluator, SlopeStabilityFailureDepthEvaluator> fac_;
};

} // namespace Flow
} // namespace Amanzi