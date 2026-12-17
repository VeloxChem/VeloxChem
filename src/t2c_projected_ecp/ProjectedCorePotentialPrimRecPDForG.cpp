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

#include "ProjectedCorePotentialPrimRecPDForG.hpp"

namespace t2pecp { // t2pecp namespace

auto
comp_prim_projected_core_potential_pd_g(CSimdArray<double>& pbuffer, 
                                        const size_t idx_pd_g_0_0_0,
                                        const size_t idx_sd_g_0_0_0,
                                        const size_t idx_sp_f_0_0_1,
                                        const size_t idx_sd_f_0_0_1,
                                        const size_t idx_sd_g_1_0_0,
                                        const size_t idx_sd_d_1_0_1,
                                        const size_t idx_sp_p_1_1_1,
                                        const size_t idx_sd_p_1_1_1,
                                        const size_t idx_sd_s_2_1_1,
                                        const int p,
                                        const size_t idx_sd_g_0_0_1,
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

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0);

    auto tg_0_xy_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 1);

    auto tg_0_xz_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 2);

    auto tg_0_yy_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 3);

    auto tg_0_yz_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 4);

    auto tg_0_zz_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 5);

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_f_0_0_1 = pbuffer.data(idx_sp_f_0_0_1);

    auto tg_0_y_f_0_0_1 = pbuffer.data(idx_sp_f_0_0_1 + 1);

    auto tg_0_z_f_0_0_1 = pbuffer.data(idx_sp_f_0_0_1 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1);

    auto tg_0_xy_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 1);

    auto tg_0_xz_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 2);

    auto tg_0_yy_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 3);

    auto tg_0_yz_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 4);

    auto tg_0_zz_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 5);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0);

    auto tg_0_xy_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0 + 1);

    auto tg_0_xz_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0 + 2);

    auto tg_0_yy_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0 + 3);

    auto tg_0_yz_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0 + 4);

    auto tg_0_zz_g_1_0_0 = pbuffer.data(idx_sd_g_1_0_0 + 5);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1);

    auto tg_0_xy_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1 + 1);

    auto tg_0_xz_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1 + 2);

    auto tg_0_yy_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1 + 3);

    auto tg_0_yz_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1 + 4);

    auto tg_0_zz_d_1_0_1 = pbuffer.data(idx_sd_d_1_0_1 + 5);

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_p_1_1_1 = pbuffer.data(idx_sp_p_1_1_1);

    auto tg_0_y_p_1_1_1 = pbuffer.data(idx_sp_p_1_1_1 + 1);

    auto tg_0_z_p_1_1_1 = pbuffer.data(idx_sp_p_1_1_1 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1);

    auto tg_0_xy_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 1);

    auto tg_0_xz_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 2);

    auto tg_0_yy_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 3);

    auto tg_0_yz_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 4);

    auto tg_0_zz_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 5);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1);

    auto tg_0_xy_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1 + 1);

    auto tg_0_xz_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1 + 2);

    auto tg_0_yy_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1 + 3);

    auto tg_0_yz_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1 + 4);

    auto tg_0_zz_s_2_1_1 = pbuffer.data(idx_sd_s_2_1_1 + 5);

    // Set up components of targeted buffer : PD

    auto tg_x_xx_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0);

    auto tg_x_xy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 1);

    auto tg_x_xz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 2);

    auto tg_x_yy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 3);

    auto tg_x_yz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 4);

    auto tg_x_zz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 5);

    auto tg_y_xx_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 6);

    auto tg_y_xy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 7);

    auto tg_y_xz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 8);

    auto tg_y_yy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 9);

    auto tg_y_yz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 10);

    auto tg_y_zz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 11);

    auto tg_z_xx_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 12);

    auto tg_z_xy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 13);

    auto tg_z_xz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 14);

    auto tg_z_yy_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 15);

    auto tg_z_yz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 16);

    auto tg_z_zz_g_0_0_0 = pbuffer.data(idx_pd_g_0_0_0 + 17);

    #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_x_f_0_0_1, tg_0_x_p_1_1_1, tg_0_xx_d_1_0_1, tg_0_xx_f_0_0_1, tg_0_xx_g_0_0_0, tg_0_xx_g_1_0_0, tg_0_xx_p_1_1_1, tg_0_xx_s_2_1_1, tg_0_xy_d_1_0_1, tg_0_xy_f_0_0_1, tg_0_xy_g_0_0_0, tg_0_xy_g_1_0_0, tg_0_xy_p_1_1_1, tg_0_xy_s_2_1_1, tg_0_xz_d_1_0_1, tg_0_xz_f_0_0_1, tg_0_xz_g_0_0_0, tg_0_xz_g_1_0_0, tg_0_xz_p_1_1_1, tg_0_xz_s_2_1_1, tg_0_y_f_0_0_1, tg_0_y_p_1_1_1, tg_0_yy_d_1_0_1, tg_0_yy_f_0_0_1, tg_0_yy_g_0_0_0, tg_0_yy_g_1_0_0, tg_0_yy_p_1_1_1, tg_0_yy_s_2_1_1, tg_0_yz_d_1_0_1, tg_0_yz_f_0_0_1, tg_0_yz_g_0_0_0, tg_0_yz_g_1_0_0, tg_0_yz_p_1_1_1, tg_0_yz_s_2_1_1, tg_0_z_f_0_0_1, tg_0_z_p_1_1_1, tg_0_zz_d_1_0_1, tg_0_zz_f_0_0_1, tg_0_zz_g_0_0_0, tg_0_zz_g_1_0_0, tg_0_zz_p_1_1_1, tg_0_zz_s_2_1_1, tg_x_xx_g_0_0_0, tg_x_xy_g_0_0_0, tg_x_xz_g_0_0_0, tg_x_yy_g_0_0_0, tg_x_yz_g_0_0_0, tg_x_zz_g_0_0_0, tg_y_xx_g_0_0_0, tg_y_xy_g_0_0_0, tg_y_xz_g_0_0_0, tg_y_yy_g_0_0_0, tg_y_yz_g_0_0_0, tg_y_zz_g_0_0_0, tg_z_xx_g_0_0_0, tg_z_xy_g_0_0_0, tg_z_xz_g_0_0_0, tg_z_yy_g_0_0_0, tg_z_yz_g_0_0_0, tg_z_zz_g_0_0_0  : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double fzi_0 = 1.0 / (a_exp + b_exps[i] + c_exp);

        const double faz_0 = -(b_exps[i] + c_exp) * fzi_0;

        const double fbzi_0 = b_exps[i] * fzi_0;

        const double f2abz_0 = 2.0 * a_exp * b_exps[i] * fzi_0;

            const double fbi_0 = 1.0 / b_exps[i];

        tg_x_xx_g_0_0_0[i] = 9.0 * tg_0_x_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_0_x_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_xx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_xx_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_xx_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_xx_g_0_0_0[i] * a_x * faz_0;

        tg_x_xy_g_0_0_0[i] = 9.0 / 2.0 * tg_0_y_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_y_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_xy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_xy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_xy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_xy_g_0_0_0[i] * a_x * faz_0;

        tg_x_xz_g_0_0_0[i] = 9.0 / 2.0 * tg_0_z_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_z_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_xz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_xz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_xz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_xz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_xz_g_0_0_0[i] * a_x * faz_0;

        tg_x_yy_g_0_0_0[i] = -9.0 * tg_0_yy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_yy_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_yy_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_yy_g_0_0_0[i] * a_x * faz_0;

        tg_x_yz_g_0_0_0[i] = -9.0 * tg_0_yz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_yz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_yz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_yz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_yz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_yz_g_0_0_0[i] * a_x * faz_0;

        tg_x_zz_g_0_0_0[i] = -9.0 * tg_0_zz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_x[i] * fbzi_0 - 9.0 * tg_0_zz_d_1_0_1[i] * f2abz_0 * a_x * fbzi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * rb_x[i] * fbzi_0 + 2.0 * tg_0_zz_g_1_0_0[i] * a_x * a_exp * fbzi_0 * fbzi_0 + tg_0_zz_g_0_0_0[i] * a_x * faz_0;

        tg_y_xx_g_0_0_0[i] = -9.0 * tg_0_xx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_xx_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_xx_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_xx_g_0_0_0[i] * a_y * faz_0;

        tg_y_xy_g_0_0_0[i] = 9.0 / 2.0 * tg_0_x_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_x_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_xy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_xy_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xy_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_xy_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_xy_g_0_0_0[i] * a_y * faz_0;

        tg_y_xz_g_0_0_0[i] = -9.0 * tg_0_xz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_xz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_xz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_xz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_xz_g_0_0_0[i] * a_y * faz_0;

        tg_y_yy_g_0_0_0[i] = 9.0 * tg_0_y_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_0_y_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_yy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_yy_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_yy_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_yy_g_0_0_0[i] * a_y * faz_0;

        tg_y_yz_g_0_0_0[i] = 9.0 / 2.0 * tg_0_z_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_z_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_yz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_yz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_yz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_yz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_yz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_yz_g_0_0_0[i] * a_y * faz_0;

        tg_y_zz_g_0_0_0[i] = -9.0 * tg_0_zz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_y[i] * fbzi_0 - 9.0 * tg_0_zz_d_1_0_1[i] * f2abz_0 * a_y * fbzi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * rb_y[i] * fbzi_0 + 2.0 * tg_0_zz_g_1_0_0[i] * a_y * a_exp * fbzi_0 * fbzi_0 + tg_0_zz_g_0_0_0[i] * a_y * faz_0;

        tg_z_xx_g_0_0_0[i] = -9.0 * tg_0_xx_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_xx_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_xx_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_xx_g_0_0_0[i] * a_z * faz_0;

        tg_z_xy_g_0_0_0[i] = -9.0 * tg_0_xy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_xy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_xy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_xy_g_0_0_0[i] * a_z * faz_0;

        tg_z_xz_g_0_0_0[i] = 9.0 / 2.0 * tg_0_x_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_x_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_xz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_xz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_xz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_xz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_xz_g_0_0_0[i] * a_z * faz_0;

        tg_z_yy_g_0_0_0[i] = -9.0 * tg_0_yy_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_yy_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_yy_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_yy_g_0_0_0[i] * a_z * faz_0;

        tg_z_yz_g_0_0_0[i] = 9.0 / 2.0 * tg_0_y_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 / 2.0 * tg_0_y_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_yz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_yz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_yz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_yz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_yz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_yz_g_0_0_0[i] * a_z * faz_0;

        tg_z_zz_g_0_0_0[i] = 9.0 * tg_0_z_p_1_1_1[i] * fbi_0 * f2abz_0 * f2abz_0 * fbzi_0 + 9.0 * tg_0_z_f_0_0_1[i] * fbi_0 * fbzi_0 - 9.0 * tg_0_zz_s_2_1_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * rb_z[i] * fbzi_0 - 9.0 * tg_0_zz_d_1_0_1[i] * f2abz_0 * a_z * fbzi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * rb_z[i] * fbzi_0 + 2.0 * tg_0_zz_g_1_0_0[i] * a_z * a_exp * fbzi_0 * fbzi_0 + tg_0_zz_g_0_0_0[i] * a_z * faz_0;
    }

    if (p > 0)
    {
        const double fp_0 = (double)p;

        // Set up components of auxiliary buffer : SD

        auto tg_0_xx_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1);

        auto tg_0_xy_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 1);

        auto tg_0_xz_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 2);

        auto tg_0_yy_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 3);

        auto tg_0_yz_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 4);

        auto tg_0_zz_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 5);

        #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_xx_g_0_0_1, tg_0_xy_g_0_0_1, tg_0_xz_g_0_0_1, tg_0_yy_g_0_0_1, tg_0_yz_g_0_0_1, tg_0_zz_g_0_0_1, tg_x_xx_g_0_0_0, tg_x_xy_g_0_0_0, tg_x_xz_g_0_0_0, tg_x_yy_g_0_0_0, tg_x_yz_g_0_0_0, tg_x_zz_g_0_0_0, tg_y_xx_g_0_0_0, tg_y_xy_g_0_0_0, tg_y_xz_g_0_0_0, tg_y_yy_g_0_0_0, tg_y_yz_g_0_0_0, tg_y_zz_g_0_0_0, tg_z_xx_g_0_0_0, tg_z_xy_g_0_0_0, tg_z_xz_g_0_0_0, tg_z_yy_g_0_0_0, tg_z_yz_g_0_0_0, tg_z_zz_g_0_0_0  : 64)
        for (size_t i = 0; i < nelems; i++)
        {
            const double fai_0 = 1.0 / a_exp;

            tg_x_xx_g_0_0_0[i] += tg_0_xx_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_x_xy_g_0_0_0[i] += tg_0_xy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_x_xz_g_0_0_0[i] += tg_0_xz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_x_yy_g_0_0_0[i] += tg_0_yy_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_x_yz_g_0_0_0[i] += tg_0_yz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_x_zz_g_0_0_0[i] += tg_0_zz_g_0_0_1[i] * fai_0 * a_x * fp_0;

            tg_y_xx_g_0_0_0[i] += tg_0_xx_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_y_xy_g_0_0_0[i] += tg_0_xy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_y_xz_g_0_0_0[i] += tg_0_xz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_y_yy_g_0_0_0[i] += tg_0_yy_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_y_yz_g_0_0_0[i] += tg_0_yz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_y_zz_g_0_0_0[i] += tg_0_zz_g_0_0_1[i] * fai_0 * a_y * fp_0;

            tg_z_xx_g_0_0_0[i] += tg_0_xx_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_z_xy_g_0_0_0[i] += tg_0_xy_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_z_xz_g_0_0_0[i] += tg_0_xz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_z_yy_g_0_0_0[i] += tg_0_yy_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_z_yz_g_0_0_0[i] += tg_0_yz_g_0_0_1[i] * fai_0 * a_z * fp_0;

            tg_z_zz_g_0_0_0[i] += tg_0_zz_g_0_0_1[i] * fai_0 * a_z * fp_0;
        }
    }
}

} // t2pecp namespace

