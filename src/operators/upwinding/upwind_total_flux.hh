/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Ethan Coon (ecoon@lanl.gov)
*/

// -----------------------------------------------------------------------------
// ATS
//
// Scheme for taking coefficients for div-grad operators from cells to
// faces.
// -----------------------------------------------------------------------------

#ifndef AMANZI_UPWINDING_TOTALFLUX_SCHEME_
#define AMANZI_UPWINDING_TOTALFLUX_SCHEME_

#include "Teuchos_ParameterList.hpp"
#include "Tag.hh"
#include "upwinding.hh"

namespace Amanzi {

class State;
class CompositeVector;

namespace Operators {

class UpwindTotalFlux : public Upwinding {
 public:
  // Smoothing used when |flux| < flux_epsilon.
  //
  // ARITHMETIC_MEAN: blends linearly from the upwind coefficient at |flux| =
  //   epsilon to the arithmetic mean at flux = 0.
  // MINIMUM: blends from the upwind coefficient at |flux| = epsilon to the
  //   smaller of the two coefficients at flux = 0, using a smoothstep in
  //   |flux|.  The face flux is then monotone in the flux direction whichever
  //   cell has the larger coefficient, and no flux is drawn from a cell whose
  //   coefficient is zero.
  enum class Smoothing { ARITHMETIC_MEAN, MINIMUM };

  // If ordering_key is nonempty, the MINIMUM blend chooses the smaller cell
  // by that cell field instead of by the coefficient being upwinded (e.g. to
  // upwind derivatives of a coefficient consistently with the coefficient).
  UpwindTotalFlux(const std::string& pkname,
                  const Tag& tag,
                  const std::string& flux,
                  double flux_epsilon,
                  Smoothing smoothing = Smoothing::ARITHMETIC_MEAN,
                  const std::string& ordering_key = "");

  // As above, reading the smoothing from plist:
  //
  // * `"upwind smoothing method`" ``[string]`` **minimum** One of
  //   `"arithmetic mean`" or `"minimum`", see Smoothing.
  UpwindTotalFlux(const std::string& pkname,
                  const Tag& tag,
                  const std::string& flux,
                  double flux_epsilon,
                  Teuchos::ParameterList& plist,
                  const std::string& ordering_key = "");

  virtual void Update(const CompositeVector& data,
                      CompositeVector& uw_data,
                      const State& S,
                      const Teuchos::Ptr<Debugger>& db = Teuchos::null) const override;

  virtual void Update(const CompositeVector& cells,
                      const std::string cell_component,
                      CompositeVector& faces,
                      const std::string face_component,
                      const State& S,
                      const Teuchos::Ptr<Debugger>& db = Teuchos::null) const override;

  void CalculateCoefficientsOnFaces(const CompositeVector& cell_coef,
                                    const std::string cell_component,
                                    const CompositeVector& flux,
                                    CompositeVector& face_coef,
                                    const std::string face_component,
                                    const Teuchos::Ptr<Debugger>& db,
                                    const CompositeVector* ordering = nullptr) const;

  virtual void UpdateDerivatives(
    const Teuchos::Ptr<State>& S,
    std::string potential_key,
    const CompositeVector& dconductivity,
    const std::vector<int>& bc_markers,
    const std::vector<double>& bc_values,
    std::vector<Teuchos::RCP<Teuchos::SerialDenseMatrix<int, double>>>* Jpp_faces) const override;

  virtual std::string CoefficientLocation() const override { return "upwind: face"; }

 private:
  static Smoothing ParseSmoothing_(Teuchos::ParameterList& plist, const std::string& pkname);

 private:
  std::string pkname_;
  Tag tag_;
  std::string flux_;
  double flux_eps_;
  Smoothing smoothing_;
  std::string ordering_key_;
};

} // namespace Operators
} // namespace Amanzi

#endif
