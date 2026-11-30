//
//                                   VELOXCHEM
//              ----------------------------------------------------
//                          An Electronic Structure Code
//
//  SPDX-License-Identifier: BSD-3-Clause
//
//  Copyright 2018-2025 VeloxChem developers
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

#ifndef fika_switching_hpp
#define fika_switching_hpp

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace fika {

/// Radii of one unordered pair of elements (atomic numbers) that replace the default radii of an
/// InnerSwitch for the pairs of atoms of these two elements (bohr).
struct InnerSwitchPair {
  int element_a = 0;
  int element_b = 0;
  double r_on = 0.0;
  double r_off = 0.0;
};

/// Inner switching function of the short-range coupling of pairs of different residues, e.g. of
/// a permanent charge with an induced dipole or of two induced dipoles:
///   S(r) = 0 for r <= r_on, 1 for r >= r_off, and
///   S(r) = 6 x^5 - 15 x^4 + 10 x^3, x = (r - r_on) / (r_off - r_on), in between,
/// so S and its first two derivatives are continuous and S = 0 removes the pair while S = 1
/// leaves the bare Coulomb coupling. Distances in bohr. r_on and r_off apply to every pair of
/// atoms except those of an element pair listed in `pairs`, which use the radii given there.
struct InnerSwitch {
  double r_on = 0.0;
  double r_off = 0.0;
  std::vector<InnerSwitchPair> pairs;
};

/// Throws std::invalid_argument (prefixed with `caller`) unless 0 <= r_on < r_off and both are
/// finite, for the default radii and those of every pair, the pair elements are atomic numbers
/// 1 to 118, and no unordered element pair is listed twice.
inline auto check_inner_switch(const InnerSwitch& switching, const char* caller) -> void {
  const auto check_radii = [caller](double r_on, double r_off) {
    if (!std::isfinite(r_on) || !std::isfinite(r_off) || r_on < 0.0 || !(r_off > r_on)) {
      throw std::invalid_argument(std::string(caller) +
                                  ": switching radii need 0 <= r_on < r_off");
    }
  };
  check_radii(switching.r_on, switching.r_off);
  for (std::size_t k = 0; k < switching.pairs.size(); ++k) {
    const InnerSwitchPair& pair = switching.pairs[k];
    if (pair.element_a < 1 || pair.element_a > 118 || pair.element_b < 1 ||
        pair.element_b > 118) {
      throw std::invalid_argument(std::string(caller) +
                                  ": switching pair elements need atomic numbers 1 to 118");
    }
    check_radii(pair.r_on, pair.r_off);
    for (std::size_t l = 0; l < k; ++l) {
      const InnerSwitchPair& other = switching.pairs[l];
      if (std::minmax(pair.element_a, pair.element_b) ==
          std::minmax(other.element_a, other.element_b)) {
        throw std::invalid_argument(std::string(caller) +
                                    ": switching element pair given twice");
      }
    }
  }
}

/// Value S(r) for the radii r_on < r_off.
inline auto inner_switch(double r, double r_on, double r_off) noexcept -> double {
  if (r <= r_on) {
    return 0.0;
  }
  if (r >= r_off) {
    return 1.0;
  }
  const double x = (r - r_on) / (r_off - r_on);
  return x * x * x * (10.0 + x * (-15.0 + 6.0 * x));
}

namespace detail {

/// The radii of an InnerSwitch by atom class, for the kernels: every atom maps to a class (0 for
/// elements in no pair, k for the k-th element named in a pair), and the radii of a pair of
/// classes are read from a table.
class InnerSwitchTable {
 public:
  /// `switching` must satisfy check_inner_switch.
  explicit InnerSwitchTable(const InnerSwitch& switching) {
    for (const InnerSwitchPair& pair : switching.pairs) {
      for (const int element : {pair.element_a, pair.element_b}) {
        if (std::ranges::find(elements_, element) == elements_.end()) {
          elements_.push_back(element);
        }
      }
    }
    width_ = elements_.size() + 1;
    r_on_.assign(width_ * width_, switching.r_on);
    r_off_.assign(width_ * width_, switching.r_off);
    largest_r_off_ = switching.r_off;
    for (const InnerSwitchPair& pair : switching.pairs) {
      const std::size_t a = class_of(pair.element_a), b = class_of(pair.element_b);
      for (const std::size_t k : {a * width_ + b, b * width_ + a}) {
        r_on_[k] = pair.r_on;
        r_off_[k] = pair.r_off;
      }
      largest_r_off_ = std::max(largest_r_off_, pair.r_off);
    }
  }

  /// Class of each of `count` atoms from their atomic numbers. Without element pairs every atom
  /// is in class 0 and `atomic_numbers` is not read; otherwise it needs one entry per atom
  /// (std::invalid_argument, prefixed with `caller`).
  auto classes(std::span<const int> atomic_numbers, std::size_t count, const char* caller) const
      -> std::vector<std::uint8_t> {
    std::vector<std::uint8_t> result(count, 0);
    if (elements_.empty()) {
      return result;
    }
    if (atomic_numbers.size() != count) {
      throw std::invalid_argument(std::string(caller) +
                                  ": switching element pairs need the atomic number of every "
                                  "atom");
    }
    for (std::size_t i = 0; i < count; ++i) {
      result[i] = static_cast<std::uint8_t>(class_of(atomic_numbers[i]));
    }
    return result;
  }

  /// S(r) of a pair of atoms of classes a and b.
  auto value(double r, std::uint8_t a, std::uint8_t b) const noexcept -> double {
    const std::size_t k = a * width_ + b;
    return inner_switch(r, r_on_[k], r_off_[k]);
  }

  /// Largest r_off (default and pairs): S = 1 for every pair beyond it.
  auto largest_r_off() const noexcept -> double { return largest_r_off_; }

 private:
  auto class_of(int element) const noexcept -> std::size_t {
    const auto it = std::ranges::find(elements_, element);
    return it == elements_.end() ? 0 : static_cast<std::size_t>(it - elements_.begin()) + 1;
  }

  std::vector<int> elements_;  // class k >= 1 is elements_[k - 1]
  std::size_t width_ = 1;
  std::vector<double> r_on_, r_off_;  // width_ x width_
  double largest_r_off_ = 0.0;
};

}  // namespace detail

}  // namespace fika

#endif  // fika_switching_hpp
