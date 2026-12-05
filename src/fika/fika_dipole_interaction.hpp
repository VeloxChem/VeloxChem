//
//                                   VELOXCHEM
//              ----------------------------------------------------
//                          An Electronic Structure Code
//
//  SPDX-License-Identifier: BSD-3-Clause
//
//  Copyright VeloxChem developers
//
//  Redistribution and use in source and binary forms, with or without modification,
//  are permitted provided that the following conditions are met:
//
//  1. Redistributions of source code must retain the above copyright notice, this
//     list of conditions and the following disclaimer.
//  2. Redistributions in binary form must reproduce the above copyright notice,
//     this list of conditions and the following disclaimer in the documentation
//     and/or other materials provided with the distribution.
//  3. Neither the name of the copyright holder nor the names of its contributors
//     may be used to endorse or promote products derived from this software without
//     specific prior written permission.
//
//  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
//  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
//  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
//  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
//  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
//  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
//  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
//  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
//  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
//  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

#ifndef fika_dipole_interaction_hpp
#define fika_dipole_interaction_hpp

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

#include "fika_point3d.hpp"
#include "fika_polarizable_sites.hpp"
#include "fika_switching.hpp"
#include "fika_volume_fmm.hpp"

namespace fika {

/// Thole exponential damping of the dipole-dipole interaction (van Duijnen and Swart, J. Phys.
/// Chem. A 102, 2399 (1998)): with v = a r / (alpha_i alpha_j)^(1/6) (mean polarizabilities),
///   lambda_3 = 1 - (1 + v + v^2/2) e^-v,  lambda_5 = 1 - (1 + v + v^2/2 + v^3/6) e^-v.
struct TholeDamping {
  double a = 2.1304;
};

/// The coupling of induced dipoles: y = T mu, the field at every site of the dipoles at the other
/// sites (sites of the same residue excluded; pairs of different residues scaled by the inner
/// switching function when one is given, and by Thole damping when that is given).
class DipoleInteraction {
 public:
  virtual ~DipoleInteraction() = default;

  /// Sets y (one entry per site) to T mu.
  virtual void apply(std::span<const Point3D<double>> mu, std::span<Point3D<double>> y) const = 0;
};

/// T mu summed directly over all pairs (O(N^2)), with T_ij mu = lambda_5 3 r (r . mu) / r^5 -
/// lambda_3 mu / r^3, r = s_i - s_j, lambda = 1 without damping. The sum over pairs is undamped
/// and evaluates each pair once for both sites (T_ij = T_ji); the pairs where damping changes
/// lambda by more than 1e-15 or the switching applies (found with a cell grid) are then
/// corrected, and pairs of sites of the same residue removed (detail::DipoleCorrections).
/// Independent of the thread count.
namespace detail {

/// Corrections of an undamped sum of T mu over all pairs of different sites: pairs of sites of the
/// same residue removed, and for close pairs of different residues the Thole damping added as
/// lambda - 1 terms (where it changes lambda by more than 1e-15) and the switching as S - 1 terms
/// (r below the largest r_off of the switch, S from the radii of the pair's elements), the pairs
/// found with a cell grid. A correction that removes all or most of a pair's term from the sum
/// leaves a rounding error of about eps |T_ij mu_j| (eps = 2.2e-16) for
/// that pair, with |T_ij| up to 2 / r^3: about 7e-17 |mu_j| at 1.89 bohr, 1e-10 |mu_j| at 0.016
/// bohr. Shared by the direct and fast multipole dipole couplings. With `switching_in_near_field`
/// the FMM has already applied the switching in its near sums (near_field_weight), so apply only
/// removes the same-residue pairs and adds the damping part S (lambda - 1) inside r_off.
class DipoleCorrections {
 public:
  /// Throws std::invalid_argument (prefixed with `caller`) for inconsistent site arrays, a
  /// nonpositive damping parameter or invalid switching radii, or a site whose mean polarizability
  /// is not positive (with damping).
  DipoleCorrections(const PolarizableSites& sites, std::optional<TholeDamping> damping,
                    std::optional<InnerSwitch> switching, const char* caller);

  /// y[i] = undamped[i] + the corrections at site i for dipoles mu (structure of arrays);
  /// parallel over sites, independent of the thread count.
  void apply(const double* mu_x, const double* mu_y, const double* mu_z, const double* undamped_x,
             const double* undamped_y, const double* undamped_z,
             std::span<Point3D<double>> y, bool switching_in_near_field = false) const;

  /// Largest r_off of the switching function (0 without one): the near radius the FMM path
  /// needs.
  auto near_field_radius() const noexcept -> double {
    return switching_ ? switching_->largest_r_off() : 0.0;
  }

  /// Weight of the switched near field of the FMM path (see VolumeFmm): 1 for pairs of the same
  /// residue, which are removed exactly afterwards, and S(r) for the others.
  auto near_field_weight() const -> NearFieldWeight;

  auto size() const noexcept -> std::size_t { return x_.size(); }
  auto x() const noexcept -> const double* { return x_.data(); }
  auto y() const noexcept -> const double* { return y_.data(); }
  auto z() const noexcept -> const double* { return z_.data(); }

 private:
  std::vector<double> x_, y_, z_;
  std::vector<double> scales_;  // mean polarizability^(1/6), with damping
  std::optional<TholeDamping> damping_;
  std::optional<InnerSwitchTable> switching_;
  std::vector<std::uint8_t> site_classes_;  // switching class of each site
  double thole_cutoff_ = 0.0;  // dipole damping negligible beyond (bohr)
  double cutoff_ = 0.0;        // cell edge and pair cutoff: the largest of the two
  // Sites grouped by residue: the sites of site i's residue are
  // owner_sites_[owner_offsets_[g] .. owner_offsets_[g + 1]), g = owner_group_[i].
  std::vector<std::size_t> owner_offsets_;
  std::vector<std::uint32_t> owner_sites_;
  std::vector<std::size_t> owner_group_;
  // Cell grid of edge cell_edge_ >= cutoff_ (with damping): sites of cell c are
  // cell_sites_[cell_offsets_[c] .. cell_offsets_[c + 1]).
  Point3D<double> origin_{};
  double cell_edge_ = 0.0;
  std::size_t cells_[3] = {0, 0, 0};
  std::vector<std::size_t> cell_offsets_;
  std::vector<std::uint32_t> cell_sites_;
};

}  // namespace detail

class DirectDipoleInteraction final : public DipoleInteraction {
 public:
  /// Throws std::invalid_argument for a nonpositive damping parameter or invalid switching radii,
  /// or a site whose mean polarizability is not positive (with damping).
  DirectDipoleInteraction(const PolarizableSites& sites, std::optional<TholeDamping> damping,
                          std::optional<InnerSwitch> switching = std::nullopt);

  void apply(std::span<const Point3D<double>> mu, std::span<Point3D<double>> y) const override;

 private:
  detail::DipoleCorrections corrections_;
};

/// Options of the fast multipole dipole coupling.
struct FmmDipoleOptions {
  double absolute_accuracy = 1e-9;  // field error target (a.u.) for dipoles of dipole_scale
  double dipole_scale = 0.0;        // largest |mu| expected (e.g. max alpha |F|); required
  int order = 0;                    // starting expansion order; 0: from the accuracy
};

/// T mu through a fast multipole method (detail::VolumeFmm, separation 2) for the undamped sum
/// over all pairs, then the same corrections as DirectDipoleInteraction (same-residue pairs,
/// Thole damping, inner switching). When a switching function is given and the near radius covers
/// its largest r_off (a root cube of edge at least 2 r_off, as the leaf level is at least 2), the
/// tree keeps the pairs within that r_off in its near sums and they are switched there, without
/// the rounding error of the S - 1 correction (see DipoleCorrections); the damping correction
/// inside r_off is scaled by S accordingly. Otherwise apply adds S - 1 as DirectDipoleInteraction
/// does. The FMM error is linear in mu, so products of smaller vectors (CG search directions) are
/// proportionally more accurate. The first apply checks the error on a sample of sites; above
/// accuracy / 10 the order is raised by 2 (up to 26) and the product recomputed. apply is
/// therefore not safe to call concurrently.
class FmmDipoleInteraction final : public DipoleInteraction {
 public:
  /// Throws std::invalid_argument as DirectDipoleInteraction, or for a nonpositive dipole scale
  /// or accuracy.
  FmmDipoleInteraction(const PolarizableSites& sites, std::optional<TholeDamping> damping,
                       const FmmDipoleOptions& options,
                       std::optional<InnerSwitch> switching = std::nullopt);

  void apply(std::span<const Point3D<double>> mu, std::span<Point3D<double>> y) const override;

  /// Expansion order in use, and the number of order increases after the sampled check.
  auto order() const noexcept -> int { return fmm_->order(); }
  auto retries() const noexcept -> int { return retries_; }

 private:
  void build(int order) const;

  detail::DipoleCorrections corrections_;
  std::vector<Point3D<double>> positions_;
  FmmDipoleOptions options_;
  mutable std::unique_ptr<detail::VolumeFmm> fmm_;
  mutable bool checked_ = false;
  mutable int retries_ = 0;
};

}  // namespace fika

#endif  // fika_dipole_interaction_hpp
