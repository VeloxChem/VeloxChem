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

#include "ProjectedCorePotentialPrimRecDFForG.hpp"

namespace t2pecp { // t2pecp namespace

auto
comp_prim_projected_core_potential_df_g(CSimdArray<double>& pbuffer, 
                                        const size_t idx_df_g_0_0_0,
                                        const size_t idx_sf_g_0_0_0,
                                        const size_t idx_pf_g_0_0_0,
                                        const size_t idx_pd_f_0_0_1,
                                        const size_t idx_pf_f_0_0_1,
                                        const size_t idx_sf_g_1_0_0,
                                        const size_t idx_pf_g_1_0_0,
                                        const size_t idx_sf_d_1_0_1,
                                        const size_t idx_pf_d_1_0_1,
                                        const size_t idx_pd_p_1_1_1,
                                        const size_t idx_pf_p_1_1_1,
                                        const size_t idx_sf_s_2_1_1,
                                        const size_t idx_pf_s_2_1_1,
                                        const int p,
                                        const size_t idx_sf_g_0_0_1,
                                        const size_t idx_pf_g_0_0_1,
                                        const CSimdArray<double>& factors,
                                        const size_t idx_b,
                                        const TPoint<double>& r_a,
                                        const double a_exp,
                                        const double c_exp) -> void
{
    const auto nelems = pbuffer.number_of_active_elements();

    // Set up exponents on ket side

    auto b_exps = factors.data(0);

    // Set up B center coordinates

    auto rb_x = factors.data(idx_b);

    auto rb_y = factors.data(idx_b + 1);

    auto rb_z = factors.data(idx_b + 2);

    // Set up A center coordinates

    const auto xyz = r_a.coordinates();

    const auto a_x = xyz[0];

    const auto a_y = xyz[1];

    const auto a_z = xyz[2];

    // Set up components of auxiliary buffer : SF

    auto tg_0_xxx_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0);

    auto tg_0_xxy_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 1);

    auto tg_0_xxz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 2);

    auto tg_0_xyy_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 3);

    auto tg_0_xyz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 4);

    auto tg_0_xzz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 5);

    auto tg_0_yyy_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 6);

    auto tg_0_yyz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 7);

    auto tg_0_yzz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 8);

    auto tg_0_zzz_g_0_0_0 = pbuffer.data(idx_sf_g_0_0_0 + 9);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0);

    auto tg_x_xxy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 1);

    auto tg_x_xxz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 2);

    auto tg_x_xyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 3);

    auto tg_x_xyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 4);

    auto tg_x_xzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 5);

    auto tg_x_yyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 6);

    auto tg_x_yyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 7);

    auto tg_x_yzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 8);

    auto tg_x_zzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 9);

    auto tg_y_xxx_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 10);

    auto tg_y_xxy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 11);

    auto tg_y_xxz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 12);

    auto tg_y_xyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 13);

    auto tg_y_xyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 14);

    auto tg_y_xzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 15);

    auto tg_y_yyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 16);

    auto tg_y_yyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 17);

    auto tg_y_yzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 18);

    auto tg_y_zzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 19);

    auto tg_z_xxx_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 20);

    auto tg_z_xxy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 21);

    auto tg_z_xxz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 22);

    auto tg_z_xyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 23);

    auto tg_z_xyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 24);

    auto tg_z_xzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 25);

    auto tg_z_yyy_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 26);

    auto tg_z_yyz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 27);

    auto tg_z_yzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 28);

    auto tg_z_zzz_g_0_0_0 = pbuffer.data(idx_pf_g_0_0_0 + 29);

    // Set up components of auxiliary buffer : PD

    auto tg_x_xx_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1);

    auto tg_x_xy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 1);

    auto tg_x_xz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 2);

    auto tg_x_yy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 3);

    auto tg_x_yz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 4);

    auto tg_x_zz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 5);

    auto tg_y_xx_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 6);

    auto tg_y_xy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 7);

    auto tg_y_xz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 8);

    auto tg_y_yy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 9);

    auto tg_y_yz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 10);

    auto tg_y_zz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 11);

    auto tg_z_xx_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 12);

    auto tg_z_xy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 13);

    auto tg_z_xz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 14);

    auto tg_z_yy_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 15);

    auto tg_z_yz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 16);

    auto tg_z_zz_f_0_0_1 = pbuffer.data(idx_pd_f_0_0_1 + 17);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1);

    auto tg_x_xxy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 1);

    auto tg_x_xxz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 2);

    auto tg_x_xyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 3);

    auto tg_x_xyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 4);

    auto tg_x_xzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 5);

    auto tg_x_yyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 6);

    auto tg_x_yyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 7);

    auto tg_x_yzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 8);

    auto tg_x_zzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 9);

    auto tg_y_xxx_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 10);

    auto tg_y_xxy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 11);

    auto tg_y_xxz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 12);

    auto tg_y_xyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 13);

    auto tg_y_xyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 14);

    auto tg_y_xzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 15);

    auto tg_y_yyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 16);

    auto tg_y_yyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 17);

    auto tg_y_yzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 18);

    auto tg_y_zzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 19);

    auto tg_z_xxx_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 20);

    auto tg_z_xxy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 21);

    auto tg_z_xxz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 22);

    auto tg_z_xyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 23);

    auto tg_z_xyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 24);

    auto tg_z_xzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 25);

    auto tg_z_yyy_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 26);

    auto tg_z_yyz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 27);

    auto tg_z_yzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 28);

    auto tg_z_zzz_f_0_0_1 = pbuffer.data(idx_pf_f_0_0_1 + 29);

    // Set up components of auxiliary buffer : SF

    auto tg_0_xxx_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0);

    auto tg_0_xxy_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 1);

    auto tg_0_xxz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 2);

    auto tg_0_xyy_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 3);

    auto tg_0_xyz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 4);

    auto tg_0_xzz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 5);

    auto tg_0_yyy_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 6);

    auto tg_0_yyz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 7);

    auto tg_0_yzz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 8);

    auto tg_0_zzz_g_1_0_0 = pbuffer.data(idx_sf_g_1_0_0 + 9);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0);

    auto tg_x_xxy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 1);

    auto tg_x_xxz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 2);

    auto tg_x_xyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 3);

    auto tg_x_xyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 4);

    auto tg_x_xzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 5);

    auto tg_x_yyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 6);

    auto tg_x_yyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 7);

    auto tg_x_yzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 8);

    auto tg_x_zzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 9);

    auto tg_y_xxx_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 10);

    auto tg_y_xxy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 11);

    auto tg_y_xxz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 12);

    auto tg_y_xyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 13);

    auto tg_y_xyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 14);

    auto tg_y_xzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 15);

    auto tg_y_yyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 16);

    auto tg_y_yyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 17);

    auto tg_y_yzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 18);

    auto tg_y_zzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 19);

    auto tg_z_xxx_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 20);

    auto tg_z_xxy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 21);

    auto tg_z_xxz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 22);

    auto tg_z_xyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 23);

    auto tg_z_xyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 24);

    auto tg_z_xzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 25);

    auto tg_z_yyy_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 26);

    auto tg_z_yyz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 27);

    auto tg_z_yzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 28);

    auto tg_z_zzz_g_1_0_0 = pbuffer.data(idx_pf_g_1_0_0 + 29);

    // Set up components of auxiliary buffer : SF

    auto tg_0_xxx_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1);

    auto tg_0_xxy_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 1);

    auto tg_0_xxz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 2);

    auto tg_0_xyy_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 3);

    auto tg_0_xyz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 4);

    auto tg_0_xzz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 5);

    auto tg_0_yyy_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 6);

    auto tg_0_yyz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 7);

    auto tg_0_yzz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 8);

    auto tg_0_zzz_d_1_0_1 = pbuffer.data(idx_sf_d_1_0_1 + 9);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1);

    auto tg_x_xxy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 1);

    auto tg_x_xxz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 2);

    auto tg_x_xyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 3);

    auto tg_x_xyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 4);

    auto tg_x_xzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 5);

    auto tg_x_yyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 6);

    auto tg_x_yyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 7);

    auto tg_x_yzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 8);

    auto tg_x_zzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 9);

    auto tg_y_xxx_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 10);

    auto tg_y_xxy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 11);

    auto tg_y_xxz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 12);

    auto tg_y_xyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 13);

    auto tg_y_xyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 14);

    auto tg_y_xzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 15);

    auto tg_y_yyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 16);

    auto tg_y_yyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 17);

    auto tg_y_yzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 18);

    auto tg_y_zzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 19);

    auto tg_z_xxx_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 20);

    auto tg_z_xxy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 21);

    auto tg_z_xxz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 22);

    auto tg_z_xyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 23);

    auto tg_z_xyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 24);

    auto tg_z_xzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 25);

    auto tg_z_yyy_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 26);

    auto tg_z_yyz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 27);

    auto tg_z_yzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 28);

    auto tg_z_zzz_d_1_0_1 = pbuffer.data(idx_pf_d_1_0_1 + 29);

    // Set up components of auxiliary buffer : PD

    auto tg_x_xx_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1);

    auto tg_x_xy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 1);

    auto tg_x_xz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 2);

    auto tg_x_yy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 3);

    auto tg_x_yz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 4);

    auto tg_x_zz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 5);

    auto tg_y_xx_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 6);

    auto tg_y_xy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 7);

    auto tg_y_xz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 8);

    auto tg_y_yy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 9);

    auto tg_y_yz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 10);

    auto tg_y_zz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 11);

    auto tg_z_xx_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 12);

    auto tg_z_xy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 13);

    auto tg_z_xz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 14);

    auto tg_z_yy_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 15);

    auto tg_z_yz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 16);

    auto tg_z_zz_p_1_1_1 = pbuffer.data(idx_pd_p_1_1_1 + 17);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1);

    auto tg_x_xxy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 1);

    auto tg_x_xxz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 2);

    auto tg_x_xyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 3);

    auto tg_x_xyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 4);

    auto tg_x_xzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 5);

    auto tg_x_yyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 6);

    auto tg_x_yyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 7);

    auto tg_x_yzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 8);

    auto tg_x_zzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 9);

    auto tg_y_xxx_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 10);

    auto tg_y_xxy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 11);

    auto tg_y_xxz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 12);

    auto tg_y_xyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 13);

    auto tg_y_xyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 14);

    auto tg_y_xzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 15);

    auto tg_y_yyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 16);

    auto tg_y_yyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 17);

    auto tg_y_yzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 18);

    auto tg_y_zzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 19);

    auto tg_z_xxx_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 20);

    auto tg_z_xxy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 21);

    auto tg_z_xxz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 22);

    auto tg_z_xyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 23);

    auto tg_z_xyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 24);

    auto tg_z_xzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 25);

    auto tg_z_yyy_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 26);

    auto tg_z_yyz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 27);

    auto tg_z_yzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 28);

    auto tg_z_zzz_p_1_1_1 = pbuffer.data(idx_pf_p_1_1_1 + 29);

    // Set up components of auxiliary buffer : SF

    auto tg_0_xxx_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1);

    auto tg_0_xxy_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 1);

    auto tg_0_xxz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 2);

    auto tg_0_xyy_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 3);

    auto tg_0_xyz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 4);

    auto tg_0_xzz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 5);

    auto tg_0_yyy_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 6);

    auto tg_0_yyz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 7);

    auto tg_0_yzz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 8);

    auto tg_0_zzz_s_2_1_1 = pbuffer.data(idx_sf_s_2_1_1 + 9);

    // Set up components of auxiliary buffer : PF

    auto tg_x_xxx_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1);

    auto tg_x_xxy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 1);

    auto tg_x_xxz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 2);

    auto tg_x_xyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 3);

    auto tg_x_xyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 4);

    auto tg_x_xzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 5);

    auto tg_x_yyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 6);

    auto tg_x_yyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 7);

    auto tg_x_yzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 8);

    auto tg_x_zzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 9);

    auto tg_y_xxx_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 10);

    auto tg_y_xxy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 11);

    auto tg_y_xxz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 12);

    auto tg_y_xyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 13);

    auto tg_y_xyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 14);

    auto tg_y_xzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 15);

    auto tg_y_yyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 16);

    auto tg_y_yyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 17);

    auto tg_y_yzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 18);

    auto tg_y_zzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 19);

    auto tg_z_xxx_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 20);

    auto tg_z_xxy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 21);

    auto tg_z_xxz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 22);

    auto tg_z_xyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 23);

    auto tg_z_xyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 24);

    auto tg_z_xzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 25);

    auto tg_z_yyy_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 26);

    auto tg_z_yyz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 27);

    auto tg_z_yzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 28);

    auto tg_z_zzz_s_2_1_1 = pbuffer.data(idx_pf_s_2_1_1 + 29);

    // Set up components of targeted buffer : DF

    auto tg_xx_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0);

    auto tg_xx_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 1);

    auto tg_xx_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 2);

    auto tg_xx_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 3);

    auto tg_xx_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 4);

    auto tg_xx_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 5);

    auto tg_xx_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 6);

    auto tg_xx_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 7);

    auto tg_xx_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 8);

    auto tg_xx_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 9);

    auto tg_xy_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 10);

    auto tg_xy_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 11);

    auto tg_xy_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 12);

    auto tg_xy_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 13);

    auto tg_xy_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 14);

    auto tg_xy_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 15);

    auto tg_xy_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 16);

    auto tg_xy_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 17);

    auto tg_xy_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 18);

    auto tg_xy_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 19);

    auto tg_xz_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 20);

    auto tg_xz_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 21);

    auto tg_xz_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 22);

    auto tg_xz_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 23);

    auto tg_xz_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 24);

    auto tg_xz_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 25);

    auto tg_xz_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 26);

    auto tg_xz_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 27);

    auto tg_xz_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 28);

    auto tg_xz_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 29);

    auto tg_yy_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 30);

    auto tg_yy_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 31);

    auto tg_yy_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 32);

    auto tg_yy_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 33);

    auto tg_yy_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 34);

    auto tg_yy_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 35);

    auto tg_yy_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 36);

    auto tg_yy_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 37);

    auto tg_yy_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 38);

    auto tg_yy_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 39);

    auto tg_yz_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 40);

    auto tg_yz_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 41);

    auto tg_yz_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 42);

    auto tg_yz_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 43);

    auto tg_yz_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 44);

    auto tg_yz_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 45);

    auto tg_yz_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 46);

    auto tg_yz_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 47);

    auto tg_yz_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 48);

    auto tg_yz_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 49);

    auto tg_zz_xxx_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 50);

    auto tg_zz_xxy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 51);

    auto tg_zz_xxz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 52);

    auto tg_zz_xyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 53);

    auto tg_zz_xyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 54);

    auto tg_zz_xzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 55);

    auto tg_zz_yyy_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 56);

    auto tg_zz_yyz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 57);

    auto tg_zz_yzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 58);

    auto tg_zz_zzz_g_0_0_0 = pbuffer.data(idx_df_g_0_0_0 + 59);

    #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_xxx_d_1_0_1, tg_0_xxx_g_0_0_0, tg_0_xxx_g_1_0_0, tg_0_xxx_s_2_1_1, tg_0_xxy_d_1_0_1, tg_0_xxy_g_0_0_0, tg_0_xxy_g_1_0_0, tg_0_xxy_s_2_1_1, tg_0_xxz_d_1_0_1, tg_0_xxz_g_0_0_0, tg_0_xxz_g_1_0_0, tg_0_xxz_s_2_1_1, tg_0_xyy_d_1_0_1, tg_0_xyy_g_0_0_0, tg_0_xyy_g_1_0_0, tg_0_xyy_s_2_1_1, tg_0_xyz_d_1_0_1, tg_0_xyz_g_0_0_0, tg_0_xyz_g_1_0_0, tg_0_xyz_s_2_1_1, tg_0_xzz_d_1_0_1, tg_0_xzz_g_0_0_0, tg_0_xzz_g_1_0_0, tg_0_xzz_s_2_1_1, tg_0_yyy_d_1_0_1, tg_0_yyy_g_0_0_0, tg_0_yyy_g_1_0_0, tg_0_yyy_s_2_1_1, tg_0_yyz_d_1_0_1, tg_0_yyz_g_0_0_0, tg_0_yyz_g_1_0_0, tg_0_yyz_s_2_1_1, tg_0_yzz_d_1_0_1, tg_0_yzz_g_0_0_0, tg_0_yzz_g_1_0_0, tg_0_yzz_s_2_1_1, tg_0_zzz_d_1_0_1, tg_0_zzz_g_0_0_0, tg_0_zzz_g_1_0_0, tg_0_zzz_s_2_1_1, tg_x_xx_f_0_0_1, tg_x_xx_p_1_1_1, tg_x_xxx_d_1_0_1, tg_x_xxx_f_0_0_1, tg_x_xxx_g_0_0_0, tg_x_xxx_g_1_0_0, tg_x_xxx_p_1_1_1, tg_x_xxx_s_2_1_1, tg_x_xxy_d_1_0_1, tg_x_xxy_f_0_0_1, tg_x_xxy_g_0_0_0, tg_x_xxy_g_1_0_0, tg_x_xxy_p_1_1_1, tg_x_xxy_s_2_1_1, tg_x_xxz_d_1_0_1, tg_x_xxz_f_0_0_1, tg_x_xxz_g_0_0_0, tg_x_xxz_g_1_0_0, tg_x_xxz_p_1_1_1, tg_x_xxz_s_2_1_1, tg_x_xy_f_0_0_1, tg_x_xy_p_1_1_1, tg_x_xyy_d_1_0_1, tg_x_xyy_f_0_0_1, tg_x_xyy_g_0_0_0, tg_x_xyy_g_1_0_0, tg_x_xyy_p_1_1_1, tg_x_xyy_s_2_1_1, tg_x_xyz_d_1_0_1, tg_x_xyz_f_0_0_1, tg_x_xyz_g_0_0_0, tg_x_xyz_g_1_0_0, tg_x_xyz_p_1_1_1, tg_x_xyz_s_2_1_1, tg_x_xz_f_0_0_1, tg_x_xz_p_1_1_1, tg_x_xzz_d_1_0_1, tg_x_xzz_f_0_0_1, tg_x_xzz_g_0_0_0, tg_x_xzz_g_1_0_0, tg_x_xzz_p_1_1_1, tg_x_xzz_s_2_1_1, tg_x_yy_f_0_0_1, tg_x_yy_p_1_1_1, tg_x_yyy_d_1_0_1, tg_x_yyy_f_0_0_1, tg_x_yyy_g_0_0_0, tg_x_yyy_g_1_0_0, tg_x_yyy_p_1_1_1, tg_x_yyy_s_2_1_1, tg_x_yyz_d_1_0_1, tg_x_yyz_f_0_0_1, tg_x_yyz_g_0_0_0, tg_x_yyz_g_1_0_0, tg_x_yyz_p_1_1_1, tg_x_yyz_s_2_1_1, tg_x_yz_f_0_0_1, tg_x_yz_p_1_1_1, tg_x_yzz_d_1_0_1, tg_x_yzz_f_0_0_1, tg_x_yzz_g_0_0_0, tg_x_yzz_g_1_0_0, tg_x_yzz_p_1_1_1, tg_x_yzz_s_2_1_1, tg_x_zz_f_0_0_1, tg_x_zz_p_1_1_1, tg_x_zzz_d_1_0_1, tg_x_zzz_f_0_0_1, tg_x_zzz_g_0_0_0, tg_x_zzz_g_1_0_0, tg_x_zzz_p_1_1_1, tg_x_zzz_s_2_1_1, tg_xx_xxx_g_0_0_0, tg_xx_xxy_g_0_0_0, tg_xx_xxz_g_0_0_0, tg_xx_xyy_g_0_0_0, tg_xx_xyz_g_0_0_0, tg_xx_xzz_g_0_0_0, tg_xx_yyy_g_0_0_0, tg_xx_yyz_g_0_0_0, tg_xx_yzz_g_0_0_0, tg_xx_zzz_g_0_0_0, tg_xy_xxx_g_0_0_0, tg_xy_xxy_g_0_0_0, tg_xy_xxz_g_0_0_0, tg_xy_xyy_g_0_0_0, tg_xy_xyz_g_0_0_0, tg_xy_xzz_g_0_0_0, tg_xy_yyy_g_0_0_0, tg_xy_yyz_g_0_0_0, tg_xy_yzz_g_0_0_0, tg_xy_zzz_g_0_0_0, tg_xz_xxx_g_0_0_0, tg_xz_xxy_g_0_0_0, tg_xz_xxz_g_0_0_0, tg_xz_xyy_g_0_0_0, tg_xz_xyz_g_0_0_0, tg_xz_xzz_g_0_0_0, tg_xz_yyy_g_0_0_0, tg_xz_yyz_g_0_0_0, tg_xz_yzz_g_0_0_0, tg_xz_zzz_g_0_0_0, tg_y_xx_f_0_0_1, tg_y_xx_p_1_1_1, tg_y_xxx_d_1_0_1, tg_y_xxx_f_0_0_1, tg_y_xxx_g_0_0_0, tg_y_xxx_g_1_0_0, tg_y_xxx_p_1_1_1, tg_y_xxx_s_2_1_1, tg_y_xxy_d_1_0_1, tg_y_xxy_f_0_0_1, tg_y_xxy_g_0_0_0, tg_y_xxy_g_1_0_0, tg_y_xxy_p_1_1_1, tg_y_xxy_s_2_1_1, tg_y_xxz_d_1_0_1, tg_y_xxz_f_0_0_1, tg_y_xxz_g_0_0_0, tg_y_xxz_g_1_0_0, tg_y_xxz_p_1_1_1, tg_y_xxz_s_2_1_1, tg_y_xy_f_0_0_1, tg_y_xy_p_1_1_1, tg_y_xyy_d_1_0_1, tg_y_xyy_f_0_0_1, tg_y_xyy_g_0_0_0, tg_y_xyy_g_1_0_0, tg_y_xyy_p_1_1_1, tg_y_xyy_s_2_1_1, tg_y_xyz_d_1_0_1, tg_y_xyz_f_0_0_1, tg_y_xyz_g_0_0_0, tg_y_xyz_g_1_0_0, tg_y_xyz_p_1_1_1, tg_y_xyz_s_2_1_1, tg_y_xz_f_0_0_1, tg_y_xz_p_1_1_1, tg_y_xzz_d_1_0_1, tg_y_xzz_f_0_0_1, tg_y_xzz_g_0_0_0, tg_y_xzz_g_1_0_0, tg_y_xzz_p_1_1_1, tg_y_xzz_s_2_1_1, tg_y_yy_f_0_0_1, tg_y_yy_p_1_1_1, tg_y_yyy_d_1_0_1, tg_y_yyy_f_0_0_1, tg_y_yyy_g_0_0_0, tg_y_yyy_g_1_0_0, tg_y_yyy_p_1_1_1, tg_y_yyy_s_2_1_1, tg_y_yyz_d_1_0_1, tg_y_yyz_f_0_0_1, tg_y_yyz_g_0_0_0, tg_y_yyz_g_1_0_0, tg_y_yyz_p_1_1_1, tg_y_yyz_s_2_1_1, tg_y_yz_f_0_0_1, tg_y_yz_p_1_1_1, tg_y_yzz_d_1_0_1, tg_y_yzz_f_0_0_1, tg_y_yzz_g_0_0_0, tg_y_yzz_g_1_0_0, tg_y_yzz_p_1_1_1, tg_y_yzz_s_2_1_1, tg_y_zz_f_0_0_1, tg_y_zz_p_1_1_1, tg_y_zzz_d_1_0_1, tg_y_zzz_f_0_0_1, tg_y_zzz_g_0_0_0, tg_y_zzz_g_1_0_0, tg_y_zzz_p_1_1_1, tg_y_zzz_s_2_1_1, tg_yy_xxx_g_0_0_0, tg_yy_xxy_g_0_0_0, tg_yy_xxz_g_0_0_0, tg_yy_xyy_g_0_0_0, tg_yy_xyz_g_0_0_0, tg_yy_xzz_g_0_0_0, tg_yy_yyy_g_0_0_0, tg_yy_yyz_g_0_0_0, tg_yy_yzz_g_0_0_0, tg_yy_zzz_g_0_0_0, tg_yz_xxx_g_0_0_0, tg_yz_xxy_g_0_0_0, tg_yz_xxz_g_0_0_0, tg_yz_xyy_g_0_0_0, tg_yz_xyz_g_0_0_0, tg_yz_xzz_g_0_0_0, tg_yz_yyy_g_0_0_0, tg_yz_yyz_g_0_0_0, tg_yz_yzz_g_0_0_0, tg_yz_zzz_g_0_0_0, tg_z_xx_f_0_0_1, tg_z_xx_p_1_1_1, tg_z_xxx_d_1_0_1, tg_z_xxx_f_0_0_1, tg_z_xxx_g_0_0_0, tg_z_xxx_g_1_0_0, tg_z_xxx_p_1_1_1, tg_z_xxx_s_2_1_1, tg_z_xxy_d_1_0_1, tg_z_xxy_f_0_0_1, tg_z_xxy_g_0_0_0, tg_z_xxy_g_1_0_0, tg_z_xxy_p_1_1_1, tg_z_xxy_s_2_1_1, tg_z_xxz_d_1_0_1, tg_z_xxz_f_0_0_1, tg_z_xxz_g_0_0_0, tg_z_xxz_g_1_0_0, tg_z_xxz_p_1_1_1, tg_z_xxz_s_2_1_1, tg_z_xy_f_0_0_1, tg_z_xy_p_1_1_1, tg_z_xyy_d_1_0_1, tg_z_xyy_f_0_0_1, tg_z_xyy_g_0_0_0, tg_z_xyy_g_1_0_0, tg_z_xyy_p_1_1_1, tg_z_xyy_s_2_1_1, tg_z_xyz_d_1_0_1, tg_z_xyz_f_0_0_1, tg_z_xyz_g_0_0_0, tg_z_xyz_g_1_0_0, tg_z_xyz_p_1_1_1, tg_z_xyz_s_2_1_1, tg_z_xz_f_0_0_1, tg_z_xz_p_1_1_1, tg_z_xzz_d_1_0_1, tg_z_xzz_f_0_0_1, tg_z_xzz_g_0_0_0, tg_z_xzz_g_1_0_0, tg_z_xzz_p_1_1_1, tg_z_xzz_s_2_1_1, tg_z_yy_f_0_0_1, tg_z_yy_p_1_1_1, tg_z_yyy_d_1_0_1, tg_z_yyy_f_0_0_1, tg_z_yyy_g_0_0_0, tg_z_yyy_g_1_0_0, tg_z_yyy_p_1_1_1, tg_z_yyy_s_2_1_1, tg_z_yyz_d_1_0_1, tg_z_yyz_f_0_0_1, tg_z_yyz_g_0_0_0, tg_z_yyz_g_1_0_0, tg_z_yyz_p_1_1_1, tg_z_yyz_s_2_1_1, tg_z_yz_f_0_0_1, tg_z_yz_p_1_1_1, tg_z_yzz_d_1_0_1, tg_z_yzz_f_0_0_1, tg_z_yzz_g_0_0_0, tg_z_yzz_g_1_0_0, tg_z_yzz_p_1_1_1, tg_z_yzz_s_2_1_1, tg_z_zz_f_0_0_1, tg_z_zz_p_1_1_1, tg_z_zzz_d_1_0_1, tg_z_zzz_f_0_0_1, tg_z_zzz_g_0_0_0, tg_z_zzz_g_1_0_0, tg_z_zzz_p_1_1_1, tg_z_zzz_s_2_1_1, tg_zz_xxx_g_0_0_0, tg_zz_xxy_g_0_0_0, tg_zz_xxz_g_0_0_0, tg_zz_xyy_g_0_0_0, tg_zz_xyz_g_0_0_0, tg_zz_xzz_g_0_0_0, tg_zz_yyy_g_0_0_0, tg_zz_yyz_g_0_0_0, tg_zz_yzz_g_0_0_0, tg_zz_zzz_g_0_0_0  : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double fzi_0 = 1.0 / (a_exp + b_exps[i] + c_exp);

        const double faz_0 = -(b_exps[i] + c_exp) * fzi_0;

        const double fbzi_0 = b_exps[i] * fzi_0;

        const double f2abz_0 = 2.0 * a_exp * b_exps[i] * fzi_0;

            const double fbi_0 = 1.0 / b_exps[i];

            const double fai_0 = 1.0 / a_exp;

        tg_xx_xxx_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxx_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxx_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxx_g_0_0_0[i] * fzi_0 + tg_0_xxx_g_1_0_0[i] * fbzi_0 * fbzi_0 + 27.0 / 2.0 * tg_x_xx_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 27.0 / 2.0 * tg_x_xx_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xxx_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxx_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xxx_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xxx_g_0_0_0[i] * a_x * faz_0;

        tg_xx_xxy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxy_g_0_0_0[i] * fzi_0 + tg_0_xxy_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_x_xy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_x_xy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xxy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xxy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xxy_g_0_0_0[i] * a_x * faz_0;

        tg_xx_xxz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxz_g_0_0_0[i] * fzi_0 + tg_0_xxz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_x_xz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_x_xz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xxz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xxz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xxz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xxz_g_0_0_0[i] * a_x * faz_0;

        tg_xx_xyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyy_g_0_0_0[i] * fzi_0 + tg_0_xyy_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_x_yy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_x_yy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xyy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xyy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xyy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xyy_g_0_0_0[i] * a_x * faz_0;

        tg_xx_xyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyz_g_0_0_0[i] * fzi_0 + tg_0_xyz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_x_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_x_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xyz_g_0_0_0[i] * a_x * faz_0;

        tg_xx_xzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xzz_g_0_0_0[i] * fzi_0 + tg_0_xzz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_x_zz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_x_zz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_x_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_xzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_xzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_xzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_xzz_g_0_0_0[i] * a_x * faz_0;

        tg_xx_yyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyy_g_0_0_0[i] * fzi_0 + tg_0_yyy_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_x_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_yyy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yyy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_yyy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_yyy_g_0_0_0[i] * a_x * faz_0;

        tg_xx_yyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyz_g_0_0_0[i] * fzi_0 + tg_0_yyz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_x_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_yyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_yyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_yyz_g_0_0_0[i] * a_x * faz_0;

        tg_xx_yzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yzz_g_0_0_0[i] * fzi_0 + tg_0_yzz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_x_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_yzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_yzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_yzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_yzz_g_0_0_0[i] * a_x * faz_0;

        tg_xx_zzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_zzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_zzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_zzz_g_0_0_0[i] * fzi_0 + tg_0_zzz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_x_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_x_zzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_x_zzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_x_zzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_x_zzz_g_0_0_0[i] * a_x * faz_0;

        tg_xy_xxx_g_0_0_0[i] = -9.0 * tg_x_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_x_xxx_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xxx_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_x_xxx_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_x_xxx_g_0_0_0[i] * a_y * faz_0;

        tg_xy_xxy_g_0_0_0[i] = 9.0 * tg_y_xy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_y_xy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_xxy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xxy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_xxy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_xxy_g_0_0_0[i] * a_x * faz_0;

        tg_xy_xxz_g_0_0_0[i] = -9.0 * tg_x_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_x_xxz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xxz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_x_xxz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_x_xxz_g_0_0_0[i] * a_y * faz_0;

        tg_xy_xyy_g_0_0_0[i] = 9.0 / 2.0 * tg_y_yy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_y_yy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_xyy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xyy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_xyy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_xyy_g_0_0_0[i] * a_x * faz_0;

        tg_xy_xyz_g_0_0_0[i] = 9.0 / 2.0 * tg_y_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_y_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_xyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_xyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_xyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_xyz_g_0_0_0[i] * a_x * faz_0;

        tg_xy_xzz_g_0_0_0[i] = -9.0 * tg_x_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_x_xzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_x_xzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_x_xzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_x_xzz_g_0_0_0[i] * a_y * faz_0;

        tg_xy_yyy_g_0_0_0[i] = -9.0 * tg_y_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_yyy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yyy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_yyy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_yyy_g_0_0_0[i] * a_x * faz_0;

        tg_xy_yyz_g_0_0_0[i] = -9.0 * tg_y_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_yyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_yyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_yyz_g_0_0_0[i] * a_x * faz_0;

        tg_xy_yzz_g_0_0_0[i] = -9.0 * tg_y_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_yzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_yzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_yzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_yzz_g_0_0_0[i] * a_x * faz_0;

        tg_xy_zzz_g_0_0_0[i] = -9.0 * tg_y_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_y_zzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_y_zzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_y_zzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_y_zzz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_xxx_g_0_0_0[i] = -9.0 * tg_x_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_x_xxx_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xxx_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_x_xxx_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_x_xxx_g_0_0_0[i] * a_z * faz_0;

        tg_xz_xxy_g_0_0_0[i] = -9.0 * tg_x_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_x_xxy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xxy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_x_xxy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_x_xxy_g_0_0_0[i] * a_z * faz_0;

        tg_xz_xxz_g_0_0_0[i] = 9.0 * tg_z_xz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_z_xz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_xxz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xxz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_xxz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_xxz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_xyy_g_0_0_0[i] = -9.0 * tg_x_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_x_xyy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_x_xyy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_x_xyy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_x_xyy_g_0_0_0[i] * a_z * faz_0;

        tg_xz_xyz_g_0_0_0[i] = 9.0 / 2.0 * tg_z_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_xyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_xyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_xyz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_xzz_g_0_0_0[i] = 9.0 / 2.0 * tg_z_zz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_zz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_xzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_xzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_xzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_xzz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_yyy_g_0_0_0[i] = -9.0 * tg_z_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_yyy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yyy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_yyy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_yyy_g_0_0_0[i] * a_x * faz_0;

        tg_xz_yyz_g_0_0_0[i] = -9.0 * tg_z_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_yyz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yyz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_yyz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_yyz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_yzz_g_0_0_0[i] = -9.0 * tg_z_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_yzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_yzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_yzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_yzz_g_0_0_0[i] * a_x * faz_0;

        tg_xz_zzz_g_0_0_0[i] = -9.0 * tg_z_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_z_zzz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_z_zzz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_z_zzz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_z_zzz_g_0_0_0[i] * a_x * faz_0;

        tg_yy_xxx_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxx_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxx_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxx_g_0_0_0[i] * fzi_0 + tg_0_xxx_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_y_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xxx_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxx_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xxx_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xxx_g_0_0_0[i] * a_y * faz_0;

        tg_yy_xxy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxy_g_0_0_0[i] * fzi_0 + tg_0_xxy_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_y_xx_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_y_xx_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xxy_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxy_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xxy_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xxy_g_0_0_0[i] * a_y * faz_0;

        tg_yy_xxz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxz_g_0_0_0[i] * fzi_0 + tg_0_xxz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_y_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xxz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xxz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xxz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xxz_g_0_0_0[i] * a_y * faz_0;

        tg_yy_xyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyy_g_0_0_0[i] * fzi_0 + tg_0_xyy_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_y_xy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_y_xy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xyy_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xyy_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xyy_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xyy_g_0_0_0[i] * a_y * faz_0;

        tg_yy_xyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyz_g_0_0_0[i] * fzi_0 + tg_0_xyz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_y_xz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_y_xz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xyz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xyz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xyz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xyz_g_0_0_0[i] * a_y * faz_0;

        tg_yy_xzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xzz_g_0_0_0[i] * fzi_0 + tg_0_xzz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_y_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_xzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_xzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_xzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_xzz_g_0_0_0[i] * a_y * faz_0;

        tg_yy_yyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyy_g_0_0_0[i] * fzi_0 + tg_0_yyy_g_1_0_0[i] * fbzi_0 * fbzi_0 + 27.0 / 2.0 * tg_y_yy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 27.0 / 2.0 * tg_y_yy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_yyy_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yyy_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_yyy_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_yyy_g_0_0_0[i] * a_y * faz_0;

        tg_yy_yyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyz_g_0_0_0[i] * fzi_0 + tg_0_yyz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_y_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_y_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_yyz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yyz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_yyz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_yyz_g_0_0_0[i] * a_y * faz_0;

        tg_yy_yzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yzz_g_0_0_0[i] * fzi_0 + tg_0_yzz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_y_zz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_y_zz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_y_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_yzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_yzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_yzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_yzz_g_0_0_0[i] * a_y * faz_0;

        tg_yy_zzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_zzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_zzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_zzz_g_0_0_0[i] * fzi_0 + tg_0_zzz_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_y_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_y_zzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_y_zzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_y_zzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_y_zzz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_xxx_g_0_0_0[i] = -9.0 * tg_z_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_xxx_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xxx_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_xxx_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_xxx_g_0_0_0[i] * a_y * faz_0;

        tg_yz_xxy_g_0_0_0[i] = -9.0 * tg_y_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_y_xxy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_xxy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_y_xxy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_y_xxy_g_0_0_0[i] * a_z * faz_0;

        tg_yz_xxz_g_0_0_0[i] = -9.0 * tg_z_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_xxz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xxz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_xxz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_xxz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_xyy_g_0_0_0[i] = -9.0 * tg_y_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_y_xyy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_xyy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_y_xyy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_y_xyy_g_0_0_0[i] * a_z * faz_0;

        tg_yz_xyz_g_0_0_0[i] = 9.0 / 2.0 * tg_z_xz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_xz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_xyz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xyz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_xyz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_xyz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_xzz_g_0_0_0[i] = -9.0 * tg_z_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_xzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_xzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_xzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_xzz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_yyy_g_0_0_0[i] = -9.0 * tg_y_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_y_yyy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_y_yyy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_y_yyy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_y_yyy_g_0_0_0[i] * a_z * faz_0;

        tg_yz_yyz_g_0_0_0[i] = 9.0 * tg_z_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_z_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_yyz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_yyz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_yyz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_yyz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_yzz_g_0_0_0[i] = 9.0 / 2.0 * tg_z_zz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_zz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_yzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_yzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_yzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_yzz_g_0_0_0[i] * a_y * faz_0;

        tg_yz_zzz_g_0_0_0[i] = -9.0 * tg_z_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_z_zzz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_z_zzz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_z_zzz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_z_zzz_g_0_0_0[i] * a_y * faz_0;

        tg_zz_xxx_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxx_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxx_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxx_g_0_0_0[i] * fzi_0 + tg_0_xxx_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_z_xxx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xxx_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxx_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xxx_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xxx_g_0_0_0[i] * a_z * faz_0;

        tg_zz_xxy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxy_g_0_0_0[i] * fzi_0 + tg_0_xxy_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_z_xxy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xxy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xxy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xxy_g_0_0_0[i] * a_z * faz_0;

        tg_zz_xxz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xxz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xxz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xxz_g_0_0_0[i] * fzi_0 + tg_0_xxz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_z_xx_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_xx_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xxz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xxz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xxz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xxz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xxz_g_0_0_0[i] * a_z * faz_0;

        tg_zz_xyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyy_g_0_0_0[i] * fzi_0 + tg_0_xyy_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_z_xyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xyy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xyy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xyy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xyy_g_0_0_0[i] * a_z * faz_0;

        tg_zz_xyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xyz_g_0_0_0[i] * fzi_0 + tg_0_xyz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_z_xy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_xy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xyz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xyz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xyz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xyz_g_0_0_0[i] * a_z * faz_0;

        tg_zz_xzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_xzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_xzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_xzz_g_0_0_0[i] * fzi_0 + tg_0_xzz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_z_xz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_z_xz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_xzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_xzz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_xzz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_xzz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_xzz_g_0_0_0[i] * a_z * faz_0;

        tg_zz_yyy_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyy_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyy_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyy_g_0_0_0[i] * fzi_0 + tg_0_yyy_g_1_0_0[i] * fbzi_0 * fbzi_0 - 9.0 * tg_z_yyy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yyy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_yyy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yyy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_yyy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_yyy_g_0_0_0[i] * a_z * faz_0;

        tg_zz_yyz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yyz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yyz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yyz_g_0_0_0[i] * fzi_0 + tg_0_yyz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 / 2.0 * tg_z_yy_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_z_yy_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_yyz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yyz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_yyz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yyz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_yyz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_yyz_g_0_0_0[i] * a_z * faz_0;

        tg_zz_yzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_yzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_yzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_yzz_g_0_0_0[i] * fzi_0 + tg_0_yzz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 9.0 * tg_z_yz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_z_yz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_yzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_yzz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_yzz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_yzz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_yzz_g_0_0_0[i] * a_z * faz_0;

        tg_zz_zzz_g_0_0_0[i] = -9.0 / 2.0 * tg_0_zzz_s_2_1_1[i] * fai_0 * f2abz_0 * f2abz_0 * f2abz_0 * fbzi_0 - 9.0 / 2.0 * tg_0_zzz_d_1_0_1[i] * fai_0 * f2abz_0 * fbzi_0 + 1.0 / 2.0 * tg_0_zzz_g_0_0_0[i] * fzi_0 + tg_0_zzz_g_1_0_0[i] * fbzi_0 * fbzi_0 + 27.0 / 2.0 * tg_z_zz_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 27.0 / 2.0 * tg_z_zz_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_z_zzz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_zzz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_z_zzz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_z_zzz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_z_zzz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_z_zzz_g_0_0_0[i] * a_z * faz_0;
    }

    if (p > 0)
    {
        const double fp_0 = (double)p;

        // Set up components of auxiliary buffer : SF

        auto tg_0_xxx_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1);

        auto tg_0_xxy_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 1);

        auto tg_0_xxz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 2);

        auto tg_0_xyy_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 3);

        auto tg_0_xyz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 4);

        auto tg_0_xzz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 5);

        auto tg_0_yyy_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 6);

        auto tg_0_yyz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 7);

        auto tg_0_yzz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 8);

        auto tg_0_zzz_g_0_0_1 = pbuffer.data(idx_sf_g_0_0_1 + 9);

        // Set up components of auxiliary buffer : PF

        auto tg_x_xxx_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1);

        auto tg_x_xxy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 1);

        auto tg_x_xxz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 2);

        auto tg_x_xyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 3);

        auto tg_x_xyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 4);

        auto tg_x_xzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 5);

        auto tg_x_yyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 6);

        auto tg_x_yyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 7);

        auto tg_x_yzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 8);

        auto tg_x_zzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 9);

        auto tg_y_xxx_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 10);

        auto tg_y_xxy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 11);

        auto tg_y_xxz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 12);

        auto tg_y_xyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 13);

        auto tg_y_xyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 14);

        auto tg_y_xzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 15);

        auto tg_y_yyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 16);

        auto tg_y_yyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 17);

        auto tg_y_yzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 18);

        auto tg_y_zzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 19);

        auto tg_z_xxx_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 20);

        auto tg_z_xxy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 21);

        auto tg_z_xxz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 22);

        auto tg_z_xyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 23);

        auto tg_z_xyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 24);

        auto tg_z_xzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 25);

        auto tg_z_yyy_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 26);

        auto tg_z_yyz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 27);

        auto tg_z_yzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 28);

        auto tg_z_zzz_g_0_0_1 = pbuffer.data(idx_pf_g_0_0_1 + 29);

        #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_xxx_g_0_0_1, tg_0_xxy_g_0_0_1, tg_0_xxz_g_0_0_1, tg_0_xyy_g_0_0_1, tg_0_xyz_g_0_0_1, tg_0_xzz_g_0_0_1, tg_0_yyy_g_0_0_1, tg_0_yyz_g_0_0_1, tg_0_yzz_g_0_0_1, tg_0_zzz_g_0_0_1, tg_x_xxx_g_0_0_1, tg_x_xxy_g_0_0_1, tg_x_xxz_g_0_0_1, tg_x_xyy_g_0_0_1, tg_x_xyz_g_0_0_1, tg_x_xzz_g_0_0_1, tg_x_yyy_g_0_0_1, tg_x_yyz_g_0_0_1, tg_x_yzz_g_0_0_1, tg_x_zzz_g_0_0_1, tg_xx_xxx_g_0_0_0, tg_xx_xxy_g_0_0_0, tg_xx_xxz_g_0_0_0, tg_xx_xyy_g_0_0_0, tg_xx_xyz_g_0_0_0, tg_xx_xzz_g_0_0_0, tg_xx_yyy_g_0_0_0, tg_xx_yyz_g_0_0_0, tg_xx_yzz_g_0_0_0, tg_xx_zzz_g_0_0_0, tg_xy_xxx_g_0_0_0, tg_xy_xxy_g_0_0_0, tg_xy_xxz_g_0_0_0, tg_xy_xyy_g_0_0_0, tg_xy_xyz_g_0_0_0, tg_xy_xzz_g_0_0_0, tg_xy_yyy_g_0_0_0, tg_xy_yyz_g_0_0_0, tg_xy_yzz_g_0_0_0, tg_xy_zzz_g_0_0_0, tg_xz_xxx_g_0_0_0, tg_xz_xxy_g_0_0_0, tg_xz_xxz_g_0_0_0, tg_xz_xyy_g_0_0_0, tg_xz_xyz_g_0_0_0, tg_xz_xzz_g_0_0_0, tg_xz_yyy_g_0_0_0, tg_xz_yyz_g_0_0_0, tg_xz_yzz_g_0_0_0, tg_xz_zzz_g_0_0_0, tg_y_xxx_g_0_0_1, tg_y_xxy_g_0_0_1, tg_y_xxz_g_0_0_1, tg_y_xyy_g_0_0_1, tg_y_xyz_g_0_0_1, tg_y_xzz_g_0_0_1, tg_y_yyy_g_0_0_1, tg_y_yyz_g_0_0_1, tg_y_yzz_g_0_0_1, tg_y_zzz_g_0_0_1, tg_yy_xxx_g_0_0_0, tg_yy_xxy_g_0_0_0, tg_yy_xxz_g_0_0_0, tg_yy_xyy_g_0_0_0, tg_yy_xyz_g_0_0_0, tg_yy_xzz_g_0_0_0, tg_yy_yyy_g_0_0_0, tg_yy_yyz_g_0_0_0, tg_yy_yzz_g_0_0_0, tg_yy_zzz_g_0_0_0, tg_yz_xxx_g_0_0_0, tg_yz_xxy_g_0_0_0, tg_yz_xxz_g_0_0_0, tg_yz_xyy_g_0_0_0, tg_yz_xyz_g_0_0_0, tg_yz_xzz_g_0_0_0, tg_yz_yyy_g_0_0_0, tg_yz_yyz_g_0_0_0, tg_yz_yzz_g_0_0_0, tg_yz_zzz_g_0_0_0, tg_z_xxx_g_0_0_1, tg_z_xxy_g_0_0_1, tg_z_xxz_g_0_0_1, tg_z_xyy_g_0_0_1, tg_z_xyz_g_0_0_1, tg_z_xzz_g_0_0_1, tg_z_yyy_g_0_0_1, tg_z_yyz_g_0_0_1, tg_z_yzz_g_0_0_1, tg_z_zzz_g_0_0_1, tg_zz_xxx_g_0_0_0, tg_zz_xxy_g_0_0_0, tg_zz_xxz_g_0_0_0, tg_zz_xyy_g_0_0_0, tg_zz_xyz_g_0_0_0, tg_zz_xzz_g_0_0_0, tg_zz_yyy_g_0_0_0, tg_zz_yyz_g_0_0_0, tg_zz_yzz_g_0_0_0, tg_zz_zzz_g_0_0_0  : 64)
        for (size_t i = 0; i < nelems; i++)
        {
            const double fai_0 = 1.0 / a_exp;

            tg_xx_xxx_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxx_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xxx_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_xxy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xxy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_xxz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xxz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_xyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_xyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_xzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_xzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_yyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_yyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_yyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_yyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_yzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_yzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xx_zzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_zzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_x_zzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xxx_g_0_0_0[i] += tg_y_xxx_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xxy_g_0_0_0[i] += tg_y_xxy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xxz_g_0_0_0[i] += tg_y_xxz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xyy_g_0_0_0[i] += tg_y_xyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xyz_g_0_0_0[i] += tg_y_xyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_xzz_g_0_0_0[i] += tg_y_xzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_yyy_g_0_0_0[i] += tg_y_yyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_yyz_g_0_0_0[i] += tg_y_yyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_yzz_g_0_0_0[i] += tg_y_yzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xy_zzz_g_0_0_0[i] += tg_y_zzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xxx_g_0_0_0[i] += tg_z_xxx_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xxy_g_0_0_0[i] += tg_z_xxy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xxz_g_0_0_0[i] += tg_z_xxz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xyy_g_0_0_0[i] += tg_z_xyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xyz_g_0_0_0[i] += tg_z_xyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_xzz_g_0_0_0[i] += tg_z_xzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_yyy_g_0_0_0[i] += tg_z_yyy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_yyz_g_0_0_0[i] += tg_z_yyz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_yzz_g_0_0_0[i] += tg_z_yzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_xz_zzz_g_0_0_0[i] += tg_z_zzz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_yy_xxx_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxx_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xxx_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_xxy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xxy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_xxz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xxz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_xyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xyy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_xyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xyz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_xzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_xzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_yyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_yyy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_yyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_yyz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_yzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_yzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yy_zzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_zzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_y_zzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xxx_g_0_0_0[i] += tg_z_xxx_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xxy_g_0_0_0[i] += tg_z_xxy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xxz_g_0_0_0[i] += tg_z_xxz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xyy_g_0_0_0[i] += tg_z_xyy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xyz_g_0_0_0[i] += tg_z_xyz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_xzz_g_0_0_0[i] += tg_z_xzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_yyy_g_0_0_0[i] += tg_z_yyy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_yyz_g_0_0_0[i] += tg_z_yyz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_yzz_g_0_0_0[i] += tg_z_yzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_yz_zzz_g_0_0_0[i] += tg_z_zzz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_zz_xxx_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxx_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xxx_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_xxy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xxy_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_xxz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xxz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xxz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_xyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xyy_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_xyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xyz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_xzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_xzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_xzz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_yyy_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyy_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_yyy_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_yyz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yyz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_yyz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_yzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_yzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_yzz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_zz_zzz_g_0_0_0[i] += 1.0 / 2.0 * tg_0_zzz_g_0_0_1[i] * fai_0 * fai_0 * fp_0 + tg_z_zzz_g_0_0_1[i] * fai_0 * a_z * fp_0;
        }
    }
}

} // t2pecp namespace

