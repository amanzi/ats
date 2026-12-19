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

SlopeStabilityFailureDepthEvaluator::SlopeStabilityFailureDepthEvaluator(
  Teuchos::ParameterList& plist) : EvaluatorSecondaryMonotypeCV(plist)
{
  domain_surf_ = Keys::getDomain(my_keys_.front().first);
  domain_sub_ = Keys::readDomainHint(plist_, domain_surf_, "surface", "subsurface");
  Tag tag = my_keys_.front().second;

  // dependency: depth, slope_stability
  depth_key_ = Keys::readKey(plist_, domain_sub_, "depth", "depth");
  dependencies_.insert(KeyTag{ depth_key_, tag });

  ss_key_ = Keys::readKey(plist_, domain_sub_, "slope stability", "slope_stability");
  dependencies_.insert(KeyTag{ ss_key_, tag });

  min_depth_key_ = Keys::readKey(plist_, domain_surf_,
    "min slope stability depth", "min_slope_stability_depth");
  my_keys_.emplace_back(KeyTag{ min_depth_key_, tag });

  // given a threshold and find the shallow and deep depth lower than that threshold
  is_threshold_ = plist_.isParameter("threshold [-]");
  if (is_threshold_) {
    threshold_ = plist_.get<double>("threshold [-]");

    shallow_depth_key_ = Keys::readKey(plist_, domain_surf_,
      "threshold shallow depth", "threshold_shallow_depth");
    my_keys_.emplace_back(KeyTag{ shallow_depth_key_, tag });

    deep_depth_key_ = Keys::readKey(plist_, domain_surf_,
      "threshold deep depth", "threshold_deep_depth");
    my_keys_.emplace_back(KeyTag{ deep_depth_key_, tag });
  }
}


Teuchos::RCP<Evaluator>
SlopeStabilityFailureDepthEvaluator::Clone() const
{
  return Teuchos::rcp(new SlopeStabilityFailureDepthEvaluator(*this));
}


void
SlopeStabilityFailureDepthEvaluator::Evaluate_(const State& S,
                                               const std::vector<CompositeVector*>& result)
{
  Tag tag = my_keys_.front().second;
  const Epetra_MultiVector& depth_v =
    *S.Get<CompositeVector>(depth_key_, tag).ViewComponent("cell", false);
  const Epetra_MultiVector& ss_v =
    *S.Get<CompositeVector>(ss_key_, tag).ViewComponent("cell", false);
  Epetra_MultiVector& result_v = *result[0]->ViewComponent("cell", false);
  Epetra_MultiVector& result_depth_v = *result[1]->ViewComponent("cell", false);
  Epetra_MultiVector* result_shallow_v = nullptr;
  Epetra_MultiVector* result_deep_v = nullptr;
  const AmanziMesh::Mesh& mesh = *S.GetMesh(domain_sub_);

  if (is_threshold_) {
    result_shallow_v = result[2]->ViewComponent("cell", false).get();
    result_deep_v = result[3]->ViewComponent("cell", false).get();
  }

  for (int col = 0; col != mesh.columns.num_columns_owned; ++col) {
    const auto& col_cells = mesh.columns.getCells(col);
    double min_val = ss_v[0][col_cells[0]];
    double min_depth = depth_v[0][col_cells[0]];
    double shallow_depth = -1;
    double deep_depth = -1;
    bool found = false;

    for (int i = 0; i != col_cells.size(); ++i) {
      AmanziMesh::Entity_ID c = col_cells[i];
      double val = ss_v[0][c];
      if (val < min_val) {
        min_val = val;
        min_depth = depth_v[0][c];
      }

      if (is_threshold_ && (val < threshold_)) {
        if (!found) {
          shallow_depth = depth_v[0][c];
          found = true;
        }
        deep_depth = depth_v[0][c];
      }
    }
    result_v[0][col] = min_val;
    result_depth_v[0][col] = min_depth;
    if (is_threshold_) {
      (*result_shallow_v)[0][col] = shallow_depth;
      (*result_deep_v)[0][col] = deep_depth;
    }
  }
}


void
SlopeStabilityFailureDepthEvaluator::EnsureCompatibility_Structure_(State& S)
{
  for (const auto& keytag : my_keys_) {
    S.Require<CompositeVector, CompositeVectorSpace>(keytag.first, keytag.second)
      .SetMesh(S.GetMesh(domain_surf_))
      ->SetComponent("cell", AmanziMesh::Entity_kind::CELL, 1);
  }
}


void
SlopeStabilityFailureDepthEvaluator::EnsureCompatibility_ToDeps_(State& S)
{
  CompositeVectorSpace dep_fac;
  dep_fac.SetMesh(S.GetMesh(domain_sub_))
    ->SetGhosted(true)
    ->AddComponent("cell", AmanziMesh::CELL, 1);

  for (const auto& dep : dependencies_) {
    S.Require<CompositeVector, CompositeVectorSpace>(dep.first, dep.second).Update(dep_fac);
  }
}

} // namespace Flow
} // namespace Amanzi