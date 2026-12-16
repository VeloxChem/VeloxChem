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

#include "ProjectedCorePotentialPrimRecSFForG.hpp"

namespace t2pecp { // t2pecp namespace

auto
comp_prim_projected_core_potential_sf_g(CSimdArray<double>& pbuffer, 
                                        const size_t idx_sf_g_0_0_0,
                                        const size_t idx_sp_g_0_0_0,
                                        const size_t idx_sd_g_0_0_0,
                                        const size_t idx_sd_f_0_0_1,
                                        const size_t idx_sp_g_0_1_0,
                                        const size_t idx_sd_g_0_1_0,
                                        const size_t idx_sp_d_0_1_1,
                                        const size_t idx_sd_d_0_1_1,
                                        const size_t idx_sd_p_1_1_1,
                                        const size_t idx_sp_s_1_2_1,
                                        const size_t idx_sd_s_1_2_1,
                                        const int m,
                                        const size_t idx_sp_g_0_0_1,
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

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_g_0_0_0 = pbuffer.data(idx_sp_g_0_0_0);

    auto tg_0_y_g_0_0_0 = pbuffer.data(idx_sp_g_0_0_0 + 1);

    auto tg_0_z_g_0_0_0 = pbuffer.data(idx_sp_g_0_0_0 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0);



    auto tg_0_yy_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 3);

    auto tg_0_yz_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 4);

    auto tg_0_zz_g_0_0_0 = pbuffer.data(idx_sd_g_0_0_0 + 5);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1);



    auto tg_0_yy_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 3);

    auto tg_0_yz_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 4);

    auto tg_0_zz_f_0_0_1 = pbuffer.data(idx_sd_f_0_0_1 + 5);

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_g_0_1_0 = pbuffer.data(idx_sp_g_0_1_0);

    auto tg_0_y_g_0_1_0 = pbuffer.data(idx_sp_g_0_1_0 + 1);

    auto tg_0_z_g_0_1_0 = pbuffer.data(idx_sp_g_0_1_0 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_g_0_1_0 = pbuffer.data(idx_sd_g_0_1_0);



    auto tg_0_yy_g_0_1_0 = pbuffer.data(idx_sd_g_0_1_0 + 3);

    auto tg_0_yz_g_0_1_0 = pbuffer.data(idx_sd_g_0_1_0 + 4);

    auto tg_0_zz_g_0_1_0 = pbuffer.data(idx_sd_g_0_1_0 + 5);

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_d_0_1_1 = pbuffer.data(idx_sp_d_0_1_1);

    auto tg_0_y_d_0_1_1 = pbuffer.data(idx_sp_d_0_1_1 + 1);

    auto tg_0_z_d_0_1_1 = pbuffer.data(idx_sp_d_0_1_1 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_d_0_1_1 = pbuffer.data(idx_sd_d_0_1_1);



    auto tg_0_yy_d_0_1_1 = pbuffer.data(idx_sd_d_0_1_1 + 3);

    auto tg_0_yz_d_0_1_1 = pbuffer.data(idx_sd_d_0_1_1 + 4);

    auto tg_0_zz_d_0_1_1 = pbuffer.data(idx_sd_d_0_1_1 + 5);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1);



    auto tg_0_yy_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 3);

    auto tg_0_yz_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 4);

    auto tg_0_zz_p_1_1_1 = pbuffer.data(idx_sd_p_1_1_1 + 5);

    // Set up components of auxiliary buffer : SP

    auto tg_0_x_s_1_2_1 = pbuffer.data(idx_sp_s_1_2_1);

    auto tg_0_y_s_1_2_1 = pbuffer.data(idx_sp_s_1_2_1 + 1);

    auto tg_0_z_s_1_2_1 = pbuffer.data(idx_sp_s_1_2_1 + 2);

    // Set up components of auxiliary buffer : SD

    auto tg_0_xx_s_1_2_1 = pbuffer.data(idx_sd_s_1_2_1);



    auto tg_0_yy_s_1_2_1 = pbuffer.data(idx_sd_s_1_2_1 + 3);

    auto tg_0_yz_s_1_2_1 = pbuffer.data(idx_sd_s_1_2_1 + 4);

    auto tg_0_zz_s_1_2_1 = pbuffer.data(idx_sd_s_1_2_1 + 5);

    // Set up components of targeted buffer : SF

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

    #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_x_d_0_1_1, tg_0_x_g_0_0_0, tg_0_x_g_0_1_0, tg_0_x_s_1_2_1, tg_0_xx_d_0_1_1, tg_0_xx_f_0_0_1, tg_0_xx_g_0_0_0, tg_0_xx_g_0_1_0, tg_0_xx_p_1_1_1, tg_0_xx_s_1_2_1, tg_0_xxx_g_0_0_0, tg_0_xxy_g_0_0_0, tg_0_xxz_g_0_0_0, tg_0_xyy_g_0_0_0, tg_0_xyz_g_0_0_0, tg_0_xzz_g_0_0_0, tg_0_y_d_0_1_1, tg_0_y_g_0_0_0, tg_0_y_g_0_1_0, tg_0_y_s_1_2_1, tg_0_yy_d_0_1_1, tg_0_yy_f_0_0_1, tg_0_yy_g_0_0_0, tg_0_yy_g_0_1_0, tg_0_yy_p_1_1_1, tg_0_yy_s_1_2_1, tg_0_yyy_g_0_0_0, tg_0_yyz_g_0_0_0, tg_0_yz_d_0_1_1, tg_0_yz_f_0_0_1, tg_0_yz_g_0_0_0, tg_0_yz_g_0_1_0, tg_0_yz_p_1_1_1, tg_0_yz_s_1_2_1, tg_0_yzz_g_0_0_0, tg_0_z_d_0_1_1, tg_0_z_g_0_0_0, tg_0_z_g_0_1_0, tg_0_z_s_1_2_1, tg_0_zz_d_0_1_1, tg_0_zz_f_0_0_1, tg_0_zz_g_0_0_0, tg_0_zz_g_0_1_0, tg_0_zz_p_1_1_1, tg_0_zz_s_1_2_1, tg_0_zzz_g_0_0_0  : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double fzi_0 = 1.0 / (a_exp + b_exps[i] + c_exp);

        const double fbz_0 = -(a_exp + c_exp) * fzi_0;

        const double fazi_0 = a_exp * fzi_0;

        const double fb_0 = b_exps[i];

        const double f2abz_0 = 2.0 * a_exp * b_exps[i] * fzi_0;

            const double fbi_0 = 1.0 / b_exps[i];

        tg_0_xxx_g_0_0_0[i] = -9.0 * tg_0_x_s_1_2_1[i] * fbi_0 * f2abz_0 * f2abz_0 * f2abz_0 * fazi_0 - 9.0 * tg_0_x_d_0_1_1[i] * fbi_0 * f2abz_0 * fazi_0 + tg_0_x_g_0_0_0[i] * fzi_0 + 2.0 * tg_0_x_g_0_1_0[i] * fazi_0 * fazi_0 - 9.0 * tg_0_xx_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_x * fazi_0 - 9.0 * tg_0_xx_d_0_1_1[i] * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * a_x * fazi_0 + 2.0 * tg_0_xx_g_0_1_0[i] * rb_x[i] * fazi_0 * fazi_0 * fb_0 + tg_0_xx_g_0_0_0[i] * rb_x[i] * fbz_0;

        tg_0_xxy_g_0_0_0[i] = -9.0 * tg_0_xx_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_y * fazi_0 - 9.0 * tg_0_xx_d_0_1_1[i] * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * a_y * fazi_0 + 2.0 * tg_0_xx_g_0_1_0[i] * rb_y[i] * fazi_0 * fazi_0 * fb_0 + tg_0_xx_g_0_0_0[i] * rb_y[i] * fbz_0;

        tg_0_xxz_g_0_0_0[i] = -9.0 * tg_0_xx_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_xx_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_z * fazi_0 - 9.0 * tg_0_xx_d_0_1_1[i] * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_xx_f_0_0_1[i] * a_z * fazi_0 + 2.0 * tg_0_xx_g_0_1_0[i] * rb_z[i] * fazi_0 * fazi_0 * fb_0 + tg_0_xx_g_0_0_0[i] * rb_z[i] * fbz_0;

        tg_0_xyy_g_0_0_0[i] = -9.0 * tg_0_yy_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_x * fazi_0 - 9.0 * tg_0_yy_d_0_1_1[i] * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * a_x * fazi_0 + 2.0 * tg_0_yy_g_0_1_0[i] * rb_x[i] * fazi_0 * fazi_0 * fb_0 + tg_0_yy_g_0_0_0[i] * rb_x[i] * fbz_0;

        tg_0_xyz_g_0_0_0[i] = -9.0 * tg_0_yz_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_yz_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_x * fazi_0 - 9.0 * tg_0_yz_d_0_1_1[i] * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_yz_f_0_0_1[i] * a_x * fazi_0 + 2.0 * tg_0_yz_g_0_1_0[i] * rb_x[i] * fazi_0 * fazi_0 * fb_0 + tg_0_yz_g_0_0_0[i] * rb_x[i] * fbz_0;

        tg_0_xzz_g_0_0_0[i] = -9.0 * tg_0_zz_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_x * fazi_0 - 9.0 * tg_0_zz_d_0_1_1[i] * f2abz_0 * rb_x[i] * fazi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * a_x * fazi_0 + 2.0 * tg_0_zz_g_0_1_0[i] * rb_x[i] * fazi_0 * fazi_0 * fb_0 + tg_0_zz_g_0_0_0[i] * rb_x[i] * fbz_0;

        tg_0_yyy_g_0_0_0[i] = -9.0 * tg_0_y_s_1_2_1[i] * fbi_0 * f2abz_0 * f2abz_0 * f2abz_0 * fazi_0 - 9.0 * tg_0_y_d_0_1_1[i] * fbi_0 * f2abz_0 * fazi_0 + tg_0_y_g_0_0_0[i] * fzi_0 + 2.0 * tg_0_y_g_0_1_0[i] * fazi_0 * fazi_0 - 9.0 * tg_0_yy_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_y * fazi_0 - 9.0 * tg_0_yy_d_0_1_1[i] * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * a_y * fazi_0 + 2.0 * tg_0_yy_g_0_1_0[i] * rb_y[i] * fazi_0 * fazi_0 * fb_0 + tg_0_yy_g_0_0_0[i] * rb_y[i] * fbz_0;

        tg_0_yyz_g_0_0_0[i] = -9.0 * tg_0_yy_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_yy_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_z * fazi_0 - 9.0 * tg_0_yy_d_0_1_1[i] * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_yy_f_0_0_1[i] * a_z * fazi_0 + 2.0 * tg_0_yy_g_0_1_0[i] * rb_z[i] * fazi_0 * fazi_0 * fb_0 + tg_0_yy_g_0_0_0[i] * rb_z[i] * fbz_0;

        tg_0_yzz_g_0_0_0[i] = -9.0 * tg_0_zz_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_y * fazi_0 - 9.0 * tg_0_zz_d_0_1_1[i] * f2abz_0 * rb_y[i] * fazi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * a_y * fazi_0 + 2.0 * tg_0_zz_g_0_1_0[i] * rb_y[i] * fazi_0 * fazi_0 * fb_0 + tg_0_zz_g_0_0_0[i] * rb_y[i] * fbz_0;

        tg_0_zzz_g_0_0_0[i] = -9.0 * tg_0_z_s_1_2_1[i] * fbi_0 * f2abz_0 * f2abz_0 * f2abz_0 * fazi_0 - 9.0 * tg_0_z_d_0_1_1[i] * fbi_0 * f2abz_0 * fazi_0 + tg_0_z_g_0_0_0[i] * fzi_0 + 2.0 * tg_0_z_g_0_1_0[i] * fazi_0 * fazi_0 - 9.0 * tg_0_zz_s_1_2_1[i] * f2abz_0 * f2abz_0 * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_zz_p_1_1_1[i] * f2abz_0 * f2abz_0 * a_z * fazi_0 - 9.0 * tg_0_zz_d_0_1_1[i] * f2abz_0 * rb_z[i] * fazi_0 + 9.0 * tg_0_zz_f_0_0_1[i] * a_z * fazi_0 + 2.0 * tg_0_zz_g_0_1_0[i] * rb_z[i] * fazi_0 * fazi_0 * fb_0 + tg_0_zz_g_0_0_0[i] * rb_z[i] * fbz_0;
    }

    if (m > 0)
    {
        const double fm_0 = (double)m;

        // Set up components of auxiliary buffer : SP

        auto tg_0_x_g_0_0_1 = pbuffer.data(idx_sp_g_0_0_1);

        auto tg_0_y_g_0_0_1 = pbuffer.data(idx_sp_g_0_0_1 + 1);

        auto tg_0_z_g_0_0_1 = pbuffer.data(idx_sp_g_0_0_1 + 2);

        // Set up components of auxiliary buffer : SD

        auto tg_0_xx_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1);



        auto tg_0_yy_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 3);

        auto tg_0_yz_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 4);

        auto tg_0_zz_g_0_0_1 = pbuffer.data(idx_sd_g_0_0_1 + 5);

        #pragma omp simd aligned(b_exps, rb_x, rb_y, rb_z, tg_0_x_g_0_0_1, tg_0_xx_g_0_0_1, tg_0_xxx_g_0_0_0, tg_0_xxy_g_0_0_0, tg_0_xxz_g_0_0_0, tg_0_xyy_g_0_0_0, tg_0_xyz_g_0_0_0, tg_0_xzz_g_0_0_0, tg_0_y_g_0_0_1, tg_0_yy_g_0_0_1, tg_0_yyy_g_0_0_0, tg_0_yyz_g_0_0_0, tg_0_yz_g_0_0_1, tg_0_yzz_g_0_0_0, tg_0_z_g_0_0_1, tg_0_zz_g_0_0_1, tg_0_zzz_g_0_0_0  : 64)
        for (size_t i = 0; i < nelems; i++)
        {
            const double fbi_0 = 1.0 / b_exps[i];

            tg_0_xxx_g_0_0_0[i] += tg_0_x_g_0_0_1[i] * fbi_0 * fbi_0 * fm_0 + tg_0_xx_g_0_0_1[i] * fbi_0 * rb_x[i] * fm_0;

            tg_0_xxy_g_0_0_0[i] += tg_0_xx_g_0_0_1[i] * fbi_0 * rb_y[i] * fm_0;

            tg_0_xxz_g_0_0_0[i] += tg_0_xx_g_0_0_1[i] * fbi_0 * rb_z[i] * fm_0;

            tg_0_xyy_g_0_0_0[i] += tg_0_yy_g_0_0_1[i] * fbi_0 * rb_x[i] * fm_0;

            tg_0_xyz_g_0_0_0[i] += tg_0_yz_g_0_0_1[i] * fbi_0 * rb_x[i] * fm_0;

            tg_0_xzz_g_0_0_0[i] += tg_0_zz_g_0_0_1[i] * fbi_0 * rb_x[i] * fm_0;

            tg_0_yyy_g_0_0_0[i] += tg_0_y_g_0_0_1[i] * fbi_0 * fbi_0 * fm_0 + tg_0_yy_g_0_0_1[i] * fbi_0 * rb_y[i] * fm_0;

            tg_0_yyz_g_0_0_0[i] += tg_0_yy_g_0_0_1[i] * fbi_0 * rb_z[i] * fm_0;

            tg_0_yzz_g_0_0_0[i] += tg_0_zz_g_0_0_1[i] * fbi_0 * rb_y[i] * fm_0;

            tg_0_zzz_g_0_0_0[i] += tg_0_z_g_0_0_1[i] * fbi_0 * fbi_0 * fm_0 + tg_0_zz_g_0_0_1[i] * fbi_0 * rb_z[i] * fm_0;
        }
    }
}

} // t2pecp namespace

