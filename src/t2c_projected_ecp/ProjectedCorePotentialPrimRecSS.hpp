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

#ifndef ProjectedCorePotentialPrimRecSS
#define ProjectedCorePotentialPrimRecSS

#include "SimdArray.hpp"
#include "Point.hpp"

namespace t2pecp { // t2pecp namespace

/// @brief Computes primitive [S|U_l|S]  integrals for set of data buffers.
/// @param l The momentum of projector.
/// @param m The m order of MD  scheme.
/// @param p The p order of MD  scheme.
/// @param q The q order of MD  scheme.
/// @param pbuffer The primitive integrals buffer.
/// @param idx_ss The index of integral in primitive integrals buffer.
/// @param i_values The In buffer.
/// @param l_values The In buffer.
/// @param factors The primitive factors buffer.
/// @param idx_gamma The index of gamma factors.
/// @param idx_mb The index of |B| coordinates.
/// @param r_a The Cartesian A point coordinates.
/// @param a_norm The primitive basis function normalization factor on center A.
/// @param c_norm The core potential function normalization factor on center C.
auto
comp_prim_projected_core_potential_ss(const int l,
                                      const int m,
                                      const int p,
                                      const int q,
                                      CSimdArray<double>& pbuffer,
                                      const size_t idx_ss,
                                      const CSimdArray<double>& i_values,
                                      const CSimdArray<double>& l_values,
                                      const CSimdArray<double>& factors,
                                      const size_t idx_gamma,
                                      const size_t idx_mb,
                                      const TPoint<double>& r_a,
                                      const double a_norm,
                                      const double c_norm) -> void;


} // t2pecp namespace

#endif /* ProjectedCorePotentialPrimRecSS */
