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

   c' = c_0 \exp(-j z)

- :math:`c_0` cohesion reference at surface ``[Pa]``
- :math:`j` decay rate ``[m^-1]``
- :math:`z` depth below surface ``[m]``

`"evaluator type`" = `"soil cohesion, exponential decay`"

.. _evaluator-soil-cohesion-exponential-spec:
.. admonition:: evaluator-soil-cohesion-exponential-spec

   KEYS:

   - `"depth`"
   - `"cohesion reference`" **DOMAIN-cohesion_reference** ``[Pa]``
   - `"cohesion decay rate`" **DOMAIN-cohesion_decay_rate** ``[m^-1]``

Example:

.. code-block:: xml

  <ParameterList name="soil_cohesion" type="ParameterList">
    <Parameter name="evaluator type" type="string" value="soil cohesion, exponential decay" />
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
  Key cohesion_ref_key_;
  Key cohesion_decay_key_;

 private:
  static Utils::RegisteredFactory<Evaluator, SoilCohesionExponentialEvaluator> fac_;
};

} // namespace Flow
} // namespace Amanzi
