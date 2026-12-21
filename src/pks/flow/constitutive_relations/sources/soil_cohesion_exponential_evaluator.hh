/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Bo Gao (gaob@ornl.gov)
*/

/*!
Calculate soil cohesion with exponential decay along depth.

.. math::

   c' = c0 \exp(-j z)

- :math:`c0` cohesion at zero soil thickness ``[Pa]``
- :math:`j` decay rate ``[m^-1]``
- :math:`z` depth below surface ``[m]``

`"evaluator type`" = `"effective soil cohesion, exponential decay`"

.. _evaluator-soil-cohesion-exponential-spec:
.. admonition:: evaluator-soil-cohesion-exponential-spec

   * `"cohesion at surface [Pa]`" ``[double]``
   * `"cohesion decay rate [m^-1]`" ``[double]``

   KEYS:

   - `"depth`"

Example:

.. code-block:: xml

  <ParameterList name="effective_soil_cohesion" type="ParameterList">
    <Parameter name="evaluator type" type="string" value="effective soil cohesion, exponential decay" />
    <Parameter name="cohesion at surface [Pa]" type="double" value="21666.0" />
    <Parameter name="cohesion decay rate [m^-1]" type="double" value="4.96" />
  </ParameterList>

*/


#pragma once

#include "Factory.hh"
#include "EvaluatorSecondaryMonotype.hh"

namespace Amanzi {
namespace Flow {

class SoilCohesionExponentialEvaluator : public EvaluatorSecondaryMonotypeCV {
 public:
  explicit SoilCohesionExponentialEvaluator(Teuchos::ParameterList& plist);
  SoilCohesionExponentialEvaluator(const SoilCohesionExponentialEvaluator& other) = default;
  Teuchos::RCP<Evaluator> Clone() const override;

 protected:
  void InitializeFromPlist_();
  // Required methods from EvaluatorSecondaryMonotypeCV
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

 protected:
  Key depth_key_;
  double c0_, j_;

 private:
  static Utils::RegisteredFactory<Evaluator, SoilCohesionExponentialEvaluator> fac_;
};

} // namespace Flow
} // namespace Amanzi
