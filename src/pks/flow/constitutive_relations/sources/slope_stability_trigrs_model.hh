/*
  Copyright 2010-202x held jointly by participating institutions.
  ATS is released under the three-clause BSD License.
  The terms of use and "as is" disclaimer for this license are
  provided in the top-level COPYRIGHT file.

  Authors: Bo Gao (gaob@ornl.gov)
*/

/*!
  TRIGRS slope stability model referred to Baum et al. (2008).
*/


#ifndef AMANZI_FLOW_SLOPE_STABILITY_TRIGRS_MODEL_HH_
#define AMANZI_FLOW_SLOPE_STABILITY_TRIGRS_MODEL_HH_

#include "Teuchos_ParameterList.hpp"
#include "dbc.hh"
#include <cmath>
#include <algorithm>

namespace Amanzi {
namespace Flow {

class SlopeStabilityTrigrsModel {
 public:
  explicit SlopeStabilityTrigrsModel(Teuchos::ParameterList& plist)
  {
    sr_ = plist.get<double>("residual saturation [-]", 0.0);
    AMANZI_ASSERT(sr_ >= 0. && sr_ < 1.);
    sigma_min_ = plist.get<double>("minimum slope [rad]", 1.e-6);
    stability_max_ = plist.get<double>("maximum slope stability [-]", 1.e10);
  }

  double SlopeStabilityByTrigrs(double phiprm, double sigma,
                                double cprm, double pressure,
                                double sat, double rho_sumabove,
                                double gravity) const
  {
    // phiprm, sigma: rad; pressure: relative pressure
    if (sigma < sigma_min_) return stability_max_;
    double dry_ss = std::tan(phiprm) / std::tan(sigma);
    double numerator = cprm - Kappa_(sat) * pressure * std::tan(phiprm);
    return dry_ss + numerator / (rho_sumabove * Denom_(sigma, gravity));
  }


 protected:
  double Denom_(double sigma, double gravity) const
  {
    return gravity * std::sin(sigma) * std::cos(sigma);
  }

  double Kappa_(double sat) const
  {
    return std::clamp((sat - sr_) / (1.0 - sr_), 0., 1.);
  }

 protected:
  double sr_, sigma_min_, stability_max_;
};

} // namespace Flow
} // namespace Amanzi

#endif
