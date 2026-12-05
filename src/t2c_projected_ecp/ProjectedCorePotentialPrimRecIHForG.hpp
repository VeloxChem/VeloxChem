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

#ifndef ProjectedCorePotentialPrimRecIHForG
#define ProjectedCorePotentialPrimRecIHForG

#include "SimdArray.hpp"
#include "Point.hpp"

namespace t2pecp { // t2pecp namespace

/// @brief Computes primitive [I|U_l|H]_G integrals with G projectors for set of data buffers.
/// @param pbuffer The primitive integrals buffer.
/// @param idx_ih_g_0_0_0 The index of integral in primitive integrals buffer.
/// @param idx_gh_g_0_0_0 The index of integral in primitive integrals buffer.
/// @param idx_hh_g_0_0_0 The index of integral in primitive integrals buffer.
/// @param idx_hg_f_0_0_1 The index of integral in primitive integrals buffer.
/// @param idx_hh_f_0_0_1 The index of integral in primitive integrals buffer.
/// @param idx_gh_g_1_0_0 The index of integral in primitive integrals buffer.
/// @param idx_hh_g_1_0_0 The index of integral in primitive integrals buffer.
/// @param idx_gh_d_1_0_1 The index of integral in primitive integrals buffer.
/// @param idx_hh_d_1_0_1 The index of integral in primitive integrals buffer.
/// @param idx_hg_p_1_1_1 The index of integral in primitive integrals buffer.
/// @param idx_hh_p_1_1_1 The index of integral in primitive integrals buffer.
/// @param idx_gh_s_2_1_1 The index of integral in primitive integrals buffer.
/// @param idx_hh_s_2_1_1 The index of integral in primitive integrals buffer.
/// @param p The special projector value.
/// @param idx_gh_g_0_0_1 The index of integral in primitive integrals buffer.
/// @param idx_hh_g_0_0_1 The index of integral in primitive integrals buffer.
/// @param factors The primitive factors buffer.
/// @param idx_b The vector of Cartesian B points coordinates.
/// @param r_a The Cartesian A point coordinates.
/// @param a_exp The primitive basis function exponent on center A.
/// @param c_exp The core potential exponent on center C.
auto
comp_prim_projected_core_potential_ih_g(CSimdArray<double>& pbuffer, 
                                        const size_t idx_ih_g_0_0_0,
                                        const size_t idx_gh_g_0_0_0,
                                        const size_t idx_hh_g_0_0_0,
                                        const size_t idx_hg_f_0_0_1,
                                        const size_t idx_hh_f_0_0_1,
                                        const size_t idx_gh_g_1_0_0,
                                        const size_t idx_hh_g_1_0_0,
                                        const size_t idx_gh_d_1_0_1,
                                        const size_t idx_hh_d_1_0_1,
                                        const size_t idx_hg_p_1_1_1,
                                        const size_t idx_hh_p_1_1_1,
                                        const size_t idx_gh_s_2_1_1,
                                        const size_t idx_hh_s_2_1_1,
                                        const int p,
                                        const size_t idx_gh_g_0_0_1,
                                        const size_t idx_hh_g_0_0_1,
                                        const CSimdArray<double>& factors,
                                        const size_t idx_b,
                                        const TPoint<double>& r_a,
                                        const double a_exp,
                                        const double c_exp) -> void;
} // t2pecp namespace

#endif /* ProjectedCorePotentialPrimRecIHForG */
