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

#include "fika_polarizable_sites.hpp"

#include <stdexcept>

#include "fika_force_field_cache.hpp"
#include "fika_residue.hpp"

namespace fika {

auto polarizable_sites(const ClassicalSystem& system) -> PolarizableSites {
  const detail::ForceFieldCache cache(system, "fika::polarizable_sites");
  PolarizableSites sites;
  const auto residues = system.polarizable_region().residues();
  for (std::size_t owner = 0; owner < residues.size(); ++owner) {
    const Residue& residue = residues[owner];
    const ForceField& field = cache.of(residue);
    if (!field.anisotropic_polarizabilities().empty()) {
      throw std::invalid_argument(
          "fika::polarizable_sites: anisotropic polarizabilities of force "
          "field " +
          field.label() + " are not supported yet");
    }
    for (const auto& [atom, alpha] : field.isotropic_polarizabilities()) {
      if (alpha == 0.0) {
        continue;
      }
      sites.positions.push_back(residue.molecule().coordinates()[atom]);
      sites.polarizabilities.push_back({{alpha, 0.0, 0.0, alpha, 0.0, alpha}});
      sites.owners.push_back(owner);
      sites.atomic_numbers.push_back(residue.molecule().elements()[atom].atomic_number());
    }
  }
  return sites;
}

}  // namespace fika
