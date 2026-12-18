/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Ethan Coon (ecoon@lanl.gov)
*/

//! Shared derivatives of the transpiration distribution evaluators.

#include <algorithm>

#include "transpiration_distribution_base_evaluator.hh"

namespace Amanzi {
namespace SurfaceBalance {
namespace Relations {

bool
TranspirationDistributionBaseEvaluator::IsDifferentiableWRT(const State& S,
                                                            const Key& wrt_key,
                                                            const Tag& wrt_tag) const
{
  for (const auto& dep : differentiable_deps_) {
    if (dep.first == wrt_key && dep.second == wrt_tag) return true;
    if (S.GetEvaluator(dep.first, dep.second).IsDifferentiableWRT(S, wrt_key, wrt_tag)) return true;
  }
  return false;
}


void
TranspirationDistributionBaseEvaluator::UpdateDerivative_(State& S,
                                                          const Key& wrt_key,
                                                          const Tag& wrt_tag)
{
  std::vector<CompositeVector*> results(my_keys_.size());
  for (int i = 0; i != my_keys_.size(); ++i) {
    results[i] = &S.GetDerivativeW<CompositeVector>(
      my_keys_[i].first, my_keys_[i].second, wrt_key, wrt_tag, my_keys_[i].first);
    results[i]->PutScalarMasterAndGhosted(0.);
  }

  // if provides key, then the result is 1
  if (ProvidesKey(wrt_key, wrt_tag)) {
    auto keytag = std::make_pair(wrt_key, wrt_tag);
    int i = std::find(my_keys_.begin(), my_keys_.end(), keytag) - my_keys_.begin();
    results[i]->PutScalar(1.);
    return;
  }

  // dF/dx = sum_(deps) partial F / partial dep * ddep/dx + partial F / partial x,
  // for the first key only, through differentiable_deps_ only
  std::vector<CompositeVector> tmp_data;
  std::vector<CompositeVector*> tmp(my_keys_.size());
  for (int i = 0; i != my_keys_.size(); ++i) tmp_data.emplace_back(*results[i]);
  for (int i = 0; i != my_keys_.size(); ++i) tmp[i] = &tmp_data[i];

  for (const auto& dep : differentiable_deps_) {
    if (wrt_key == dep.first && wrt_tag == dep.second) {
      EvaluatePartialDerivative_(S, wrt_key, wrt_tag, tmp);
      results[0]->Update(1., *tmp[0], 1.);

    } else if (!S.GetEvaluator(dep.first, dep.second).ProvidesKey(wrt_key, wrt_tag) &&
               S.GetEvaluator(dep.first, dep.second).IsDifferentiableWRT(S, wrt_key, wrt_tag)) {
      const auto& ddep = S.GetDerivative<CompositeVector>(dep.first, dep.second, wrt_key, wrt_tag);
      EvaluatePartialDerivative_(S, dep.first, dep.second, tmp);
      results[0]->Multiply(1., ddep, *tmp[0], 1.);
    }
  }
}

} // namespace Relations
} // namespace SurfaceBalance
} // namespace Amanzi
