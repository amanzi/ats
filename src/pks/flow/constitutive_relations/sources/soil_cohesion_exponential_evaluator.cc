/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Bo Gao (gaob@ornl.gov)
*/

//! Calculate soil cohesion with exponential decay along depth.
#include "soil_cohesion_exponential_evaluator.hh"
#include <cmath>

namespace Amanzi {
namespace Flow {

// Constructor from ParameterList
SoilCohesionExponentialEvaluator::SoilCohesionExponentialEvaluator(Teuchos::ParameterList& plist)
  : EvaluatorSecondaryMonotypeCV(plist)
{
  InitializeFromPlist_();
}


// Virtual copy constructor
Teuchos::RCP<Evaluator>
SoilCohesionExponentialEvaluator::Clone() const
{
  return Teuchos::rcp(new SoilCohesionExponentialEvaluator(*this));
}


// Initialize by setting up dependencies
void
SoilCohesionExponentialEvaluator::InitializeFromPlist_()
{
  // Set up my dependencies
  // - defaults to prefixed via domain
  Key domain_sub = Keys::getDomain(my_keys_.front().first);
  Tag tag = my_keys_.front().second;

  depth_key_ = Keys::readKey(plist_, domain_sub, "depth", "depth");
  dependencies_.insert(KeyTag{ depth_key_, tag });

  cohesion_ref_key_ = Keys::readKey(plist_, domain_sub, "cohesion reference", "cohesion_reference");
  dependencies_.insert(KeyTag{ cohesion_ref_key_, tag });

  cohesion_decay_key_ = Keys::readKey(plist_, domain_sub,
    "cohesion decay rate", "cohesion_decay_rate");
  dependencies_.insert(KeyTag{ cohesion_decay_key_, tag });
}


void
SoilCohesionExponentialEvaluator::Evaluate_(const State& S,
                                            const std::vector<CompositeVector*>& result)
{
  Tag tag = my_keys_.front().second;
  const Epetra_MultiVector& depth_v =
    *S.Get<CompositeVector>(depth_key_, tag).ViewComponent("cell", false);
  const Epetra_MultiVector& cohesion_ref_v =
    *S.Get<CompositeVector>(cohesion_ref_key_, tag).ViewComponent("cell", false);
  const Epetra_MultiVector& cohesion_decay_v =
    *S.Get<CompositeVector>(cohesion_decay_key_, tag).ViewComponent("cell", false);
  Epetra_MultiVector& result_v = *result[0]->ViewComponent("cell", false);

  for (int c = 0; c != result_v.MyLength(); ++c) {
    result_v[0][c] = cohesion_ref_v[0][c] * std::exp(-cohesion_decay_v[0][c] * depth_v[0][c]);
  }
}

} // namespace Flow
} // namespace Amanzi
