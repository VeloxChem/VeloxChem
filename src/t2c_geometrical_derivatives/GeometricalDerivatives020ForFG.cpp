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

#include "GeometricalDerivatives020ForFG.hpp"

namespace t2cgeom { // t2cgeom namespace

auto
comp_prim_op_geom_020_fg(CSimdArray<double>& pbuffer,
                         const int idx_op_geom_020_fg,
                         const int idx_op_pg,
                         const int idx_op_df,
                         const int idx_op_dh,
                         const int idx_op_fd,
                         const int idx_op_fg,
                         const int idx_op_fi,
                         const int idx_op_gf,
                         const int idx_op_gh,
                         const int idx_op_hg,
                         const CSimdArray<double>& factors,
                         const double a_exp) -> void
{
    const auto nelems = pbuffer.number_of_active_elements();

    // Set up exponents

    auto b_exps = factors.data(0);

    // Set up components of auxiliary buffer : PG

    auto tr_x_xxxx = pbuffer.data(idx_op_pg);

    auto tr_x_xxxy = pbuffer.data(idx_op_pg + 1);

    auto tr_x_xxxz = pbuffer.data(idx_op_pg + 2);

    auto tr_x_xxyy = pbuffer.data(idx_op_pg + 3);

    auto tr_x_xxyz = pbuffer.data(idx_op_pg + 4);

    auto tr_x_xxzz = pbuffer.data(idx_op_pg + 5);

    auto tr_x_xyyy = pbuffer.data(idx_op_pg + 6);

    auto tr_x_xyyz = pbuffer.data(idx_op_pg + 7);

    auto tr_x_xyzz = pbuffer.data(idx_op_pg + 8);

    auto tr_x_xzzz = pbuffer.data(idx_op_pg + 9);

    auto tr_x_yyyy = pbuffer.data(idx_op_pg + 10);

    auto tr_x_yyyz = pbuffer.data(idx_op_pg + 11);

    auto tr_x_yyzz = pbuffer.data(idx_op_pg + 12);

    auto tr_x_yzzz = pbuffer.data(idx_op_pg + 13);

    auto tr_x_zzzz = pbuffer.data(idx_op_pg + 14);

    auto tr_y_xxxx = pbuffer.data(idx_op_pg + 15);

    auto tr_y_xxxy = pbuffer.data(idx_op_pg + 16);

    auto tr_y_xxxz = pbuffer.data(idx_op_pg + 17);

    auto tr_y_xxyy = pbuffer.data(idx_op_pg + 18);

    auto tr_y_xxyz = pbuffer.data(idx_op_pg + 19);

    auto tr_y_xxzz = pbuffer.data(idx_op_pg + 20);

    auto tr_y_xyyy = pbuffer.data(idx_op_pg + 21);

    auto tr_y_xyyz = pbuffer.data(idx_op_pg + 22);

    auto tr_y_xyzz = pbuffer.data(idx_op_pg + 23);

    auto tr_y_xzzz = pbuffer.data(idx_op_pg + 24);

    auto tr_y_yyyy = pbuffer.data(idx_op_pg + 25);

    auto tr_y_yyyz = pbuffer.data(idx_op_pg + 26);

    auto tr_y_yyzz = pbuffer.data(idx_op_pg + 27);

    auto tr_y_yzzz = pbuffer.data(idx_op_pg + 28);

    auto tr_y_zzzz = pbuffer.data(idx_op_pg + 29);

    auto tr_z_xxxx = pbuffer.data(idx_op_pg + 30);

    auto tr_z_xxxy = pbuffer.data(idx_op_pg + 31);

    auto tr_z_xxxz = pbuffer.data(idx_op_pg + 32);

    auto tr_z_xxyy = pbuffer.data(idx_op_pg + 33);

    auto tr_z_xxyz = pbuffer.data(idx_op_pg + 34);

    auto tr_z_xxzz = pbuffer.data(idx_op_pg + 35);

    auto tr_z_xyyy = pbuffer.data(idx_op_pg + 36);

    auto tr_z_xyyz = pbuffer.data(idx_op_pg + 37);

    auto tr_z_xyzz = pbuffer.data(idx_op_pg + 38);

    auto tr_z_xzzz = pbuffer.data(idx_op_pg + 39);

    auto tr_z_yyyy = pbuffer.data(idx_op_pg + 40);

    auto tr_z_yyyz = pbuffer.data(idx_op_pg + 41);

    auto tr_z_yyzz = pbuffer.data(idx_op_pg + 42);

    auto tr_z_yzzz = pbuffer.data(idx_op_pg + 43);

    auto tr_z_zzzz = pbuffer.data(idx_op_pg + 44);

    // Set up components of auxiliary buffer : DF

    auto tr_xx_xxx = pbuffer.data(idx_op_df);

    auto tr_xx_xxy = pbuffer.data(idx_op_df + 1);

    auto tr_xx_xxz = pbuffer.data(idx_op_df + 2);

    auto tr_xx_xyy = pbuffer.data(idx_op_df + 3);

    auto tr_xx_xyz = pbuffer.data(idx_op_df + 4);

    auto tr_xx_xzz = pbuffer.data(idx_op_df + 5);

    auto tr_xx_yyy = pbuffer.data(idx_op_df + 6);

    auto tr_xx_yyz = pbuffer.data(idx_op_df + 7);

    auto tr_xx_yzz = pbuffer.data(idx_op_df + 8);

    auto tr_xx_zzz = pbuffer.data(idx_op_df + 9);

    auto tr_xy_xxx = pbuffer.data(idx_op_df + 10);

    auto tr_xy_xxy = pbuffer.data(idx_op_df + 11);

    auto tr_xy_xxz = pbuffer.data(idx_op_df + 12);

    auto tr_xy_xyy = pbuffer.data(idx_op_df + 13);

    auto tr_xy_xyz = pbuffer.data(idx_op_df + 14);

    auto tr_xy_xzz = pbuffer.data(idx_op_df + 15);

    auto tr_xy_yyy = pbuffer.data(idx_op_df + 16);

    auto tr_xy_yyz = pbuffer.data(idx_op_df + 17);

    auto tr_xy_yzz = pbuffer.data(idx_op_df + 18);

    auto tr_xy_zzz = pbuffer.data(idx_op_df + 19);

    auto tr_xz_xxx = pbuffer.data(idx_op_df + 20);

    auto tr_xz_xxy = pbuffer.data(idx_op_df + 21);

    auto tr_xz_xxz = pbuffer.data(idx_op_df + 22);

    auto tr_xz_xyy = pbuffer.data(idx_op_df + 23);

    auto tr_xz_xyz = pbuffer.data(idx_op_df + 24);

    auto tr_xz_xzz = pbuffer.data(idx_op_df + 25);

    auto tr_xz_yyy = pbuffer.data(idx_op_df + 26);

    auto tr_xz_yyz = pbuffer.data(idx_op_df + 27);

    auto tr_xz_yzz = pbuffer.data(idx_op_df + 28);

    auto tr_xz_zzz = pbuffer.data(idx_op_df + 29);

    auto tr_yy_xxx = pbuffer.data(idx_op_df + 30);

    auto tr_yy_xxy = pbuffer.data(idx_op_df + 31);

    auto tr_yy_xxz = pbuffer.data(idx_op_df + 32);

    auto tr_yy_xyy = pbuffer.data(idx_op_df + 33);

    auto tr_yy_xyz = pbuffer.data(idx_op_df + 34);

    auto tr_yy_xzz = pbuffer.data(idx_op_df + 35);

    auto tr_yy_yyy = pbuffer.data(idx_op_df + 36);

    auto tr_yy_yyz = pbuffer.data(idx_op_df + 37);

    auto tr_yy_yzz = pbuffer.data(idx_op_df + 38);

    auto tr_yy_zzz = pbuffer.data(idx_op_df + 39);

    auto tr_yz_xxx = pbuffer.data(idx_op_df + 40);

    auto tr_yz_xxy = pbuffer.data(idx_op_df + 41);

    auto tr_yz_xxz = pbuffer.data(idx_op_df + 42);

    auto tr_yz_xyy = pbuffer.data(idx_op_df + 43);

    auto tr_yz_xyz = pbuffer.data(idx_op_df + 44);

    auto tr_yz_xzz = pbuffer.data(idx_op_df + 45);

    auto tr_yz_yyy = pbuffer.data(idx_op_df + 46);

    auto tr_yz_yyz = pbuffer.data(idx_op_df + 47);

    auto tr_yz_yzz = pbuffer.data(idx_op_df + 48);

    auto tr_yz_zzz = pbuffer.data(idx_op_df + 49);

    auto tr_zz_xxx = pbuffer.data(idx_op_df + 50);

    auto tr_zz_xxy = pbuffer.data(idx_op_df + 51);

    auto tr_zz_xxz = pbuffer.data(idx_op_df + 52);

    auto tr_zz_xyy = pbuffer.data(idx_op_df + 53);

    auto tr_zz_xyz = pbuffer.data(idx_op_df + 54);

    auto tr_zz_xzz = pbuffer.data(idx_op_df + 55);

    auto tr_zz_yyy = pbuffer.data(idx_op_df + 56);

    auto tr_zz_yyz = pbuffer.data(idx_op_df + 57);

    auto tr_zz_yzz = pbuffer.data(idx_op_df + 58);

    auto tr_zz_zzz = pbuffer.data(idx_op_df + 59);

    // Set up components of auxiliary buffer : DH

    auto tr_xx_xxxxx = pbuffer.data(idx_op_dh);

    auto tr_xx_xxxxy = pbuffer.data(idx_op_dh + 1);

    auto tr_xx_xxxxz = pbuffer.data(idx_op_dh + 2);

    auto tr_xx_xxxyy = pbuffer.data(idx_op_dh + 3);

    auto tr_xx_xxxyz = pbuffer.data(idx_op_dh + 4);

    auto tr_xx_xxxzz = pbuffer.data(idx_op_dh + 5);

    auto tr_xx_xxyyy = pbuffer.data(idx_op_dh + 6);

    auto tr_xx_xxyyz = pbuffer.data(idx_op_dh + 7);

    auto tr_xx_xxyzz = pbuffer.data(idx_op_dh + 8);

    auto tr_xx_xxzzz = pbuffer.data(idx_op_dh + 9);

    auto tr_xx_xyyyy = pbuffer.data(idx_op_dh + 10);

    auto tr_xx_xyyyz = pbuffer.data(idx_op_dh + 11);

    auto tr_xx_xyyzz = pbuffer.data(idx_op_dh + 12);

    auto tr_xx_xyzzz = pbuffer.data(idx_op_dh + 13);

    auto tr_xx_xzzzz = pbuffer.data(idx_op_dh + 14);

    auto tr_xx_yyyyy = pbuffer.data(idx_op_dh + 15);

    auto tr_xx_yyyyz = pbuffer.data(idx_op_dh + 16);

    auto tr_xx_yyyzz = pbuffer.data(idx_op_dh + 17);

    auto tr_xx_yyzzz = pbuffer.data(idx_op_dh + 18);

    auto tr_xx_yzzzz = pbuffer.data(idx_op_dh + 19);

    auto tr_xx_zzzzz = pbuffer.data(idx_op_dh + 20);

    auto tr_xy_xxxxx = pbuffer.data(idx_op_dh + 21);

    auto tr_xy_xxxxy = pbuffer.data(idx_op_dh + 22);

    auto tr_xy_xxxxz = pbuffer.data(idx_op_dh + 23);

    auto tr_xy_xxxyy = pbuffer.data(idx_op_dh + 24);

    auto tr_xy_xxxyz = pbuffer.data(idx_op_dh + 25);

    auto tr_xy_xxxzz = pbuffer.data(idx_op_dh + 26);

    auto tr_xy_xxyyy = pbuffer.data(idx_op_dh + 27);

    auto tr_xy_xxyyz = pbuffer.data(idx_op_dh + 28);

    auto tr_xy_xxyzz = pbuffer.data(idx_op_dh + 29);

    auto tr_xy_xxzzz = pbuffer.data(idx_op_dh + 30);

    auto tr_xy_xyyyy = pbuffer.data(idx_op_dh + 31);

    auto tr_xy_xyyyz = pbuffer.data(idx_op_dh + 32);

    auto tr_xy_xyyzz = pbuffer.data(idx_op_dh + 33);

    auto tr_xy_xyzzz = pbuffer.data(idx_op_dh + 34);

    auto tr_xy_xzzzz = pbuffer.data(idx_op_dh + 35);

    auto tr_xy_yyyyy = pbuffer.data(idx_op_dh + 36);

    auto tr_xy_yyyyz = pbuffer.data(idx_op_dh + 37);

    auto tr_xy_yyyzz = pbuffer.data(idx_op_dh + 38);

    auto tr_xy_yyzzz = pbuffer.data(idx_op_dh + 39);

    auto tr_xy_yzzzz = pbuffer.data(idx_op_dh + 40);

    auto tr_xy_zzzzz = pbuffer.data(idx_op_dh + 41);

    auto tr_xz_xxxxx = pbuffer.data(idx_op_dh + 42);

    auto tr_xz_xxxxy = pbuffer.data(idx_op_dh + 43);

    auto tr_xz_xxxxz = pbuffer.data(idx_op_dh + 44);

    auto tr_xz_xxxyy = pbuffer.data(idx_op_dh + 45);

    auto tr_xz_xxxyz = pbuffer.data(idx_op_dh + 46);

    auto tr_xz_xxxzz = pbuffer.data(idx_op_dh + 47);

    auto tr_xz_xxyyy = pbuffer.data(idx_op_dh + 48);

    auto tr_xz_xxyyz = pbuffer.data(idx_op_dh + 49);

    auto tr_xz_xxyzz = pbuffer.data(idx_op_dh + 50);

    auto tr_xz_xxzzz = pbuffer.data(idx_op_dh + 51);

    auto tr_xz_xyyyy = pbuffer.data(idx_op_dh + 52);

    auto tr_xz_xyyyz = pbuffer.data(idx_op_dh + 53);

    auto tr_xz_xyyzz = pbuffer.data(idx_op_dh + 54);

    auto tr_xz_xyzzz = pbuffer.data(idx_op_dh + 55);

    auto tr_xz_xzzzz = pbuffer.data(idx_op_dh + 56);

    auto tr_xz_yyyyy = pbuffer.data(idx_op_dh + 57);

    auto tr_xz_yyyyz = pbuffer.data(idx_op_dh + 58);

    auto tr_xz_yyyzz = pbuffer.data(idx_op_dh + 59);

    auto tr_xz_yyzzz = pbuffer.data(idx_op_dh + 60);

    auto tr_xz_yzzzz = pbuffer.data(idx_op_dh + 61);

    auto tr_xz_zzzzz = pbuffer.data(idx_op_dh + 62);

    auto tr_yy_xxxxx = pbuffer.data(idx_op_dh + 63);

    auto tr_yy_xxxxy = pbuffer.data(idx_op_dh + 64);

    auto tr_yy_xxxxz = pbuffer.data(idx_op_dh + 65);

    auto tr_yy_xxxyy = pbuffer.data(idx_op_dh + 66);

    auto tr_yy_xxxyz = pbuffer.data(idx_op_dh + 67);

    auto tr_yy_xxxzz = pbuffer.data(idx_op_dh + 68);

    auto tr_yy_xxyyy = pbuffer.data(idx_op_dh + 69);

    auto tr_yy_xxyyz = pbuffer.data(idx_op_dh + 70);

    auto tr_yy_xxyzz = pbuffer.data(idx_op_dh + 71);

    auto tr_yy_xxzzz = pbuffer.data(idx_op_dh + 72);

    auto tr_yy_xyyyy = pbuffer.data(idx_op_dh + 73);

    auto tr_yy_xyyyz = pbuffer.data(idx_op_dh + 74);

    auto tr_yy_xyyzz = pbuffer.data(idx_op_dh + 75);

    auto tr_yy_xyzzz = pbuffer.data(idx_op_dh + 76);

    auto tr_yy_xzzzz = pbuffer.data(idx_op_dh + 77);

    auto tr_yy_yyyyy = pbuffer.data(idx_op_dh + 78);

    auto tr_yy_yyyyz = pbuffer.data(idx_op_dh + 79);

    auto tr_yy_yyyzz = pbuffer.data(idx_op_dh + 80);

    auto tr_yy_yyzzz = pbuffer.data(idx_op_dh + 81);

    auto tr_yy_yzzzz = pbuffer.data(idx_op_dh + 82);

    auto tr_yy_zzzzz = pbuffer.data(idx_op_dh + 83);

    auto tr_yz_xxxxx = pbuffer.data(idx_op_dh + 84);

    auto tr_yz_xxxxy = pbuffer.data(idx_op_dh + 85);

    auto tr_yz_xxxxz = pbuffer.data(idx_op_dh + 86);

    auto tr_yz_xxxyy = pbuffer.data(idx_op_dh + 87);

    auto tr_yz_xxxyz = pbuffer.data(idx_op_dh + 88);

    auto tr_yz_xxxzz = pbuffer.data(idx_op_dh + 89);

    auto tr_yz_xxyyy = pbuffer.data(idx_op_dh + 90);

    auto tr_yz_xxyyz = pbuffer.data(idx_op_dh + 91);

    auto tr_yz_xxyzz = pbuffer.data(idx_op_dh + 92);

    auto tr_yz_xxzzz = pbuffer.data(idx_op_dh + 93);

    auto tr_yz_xyyyy = pbuffer.data(idx_op_dh + 94);

    auto tr_yz_xyyyz = pbuffer.data(idx_op_dh + 95);

    auto tr_yz_xyyzz = pbuffer.data(idx_op_dh + 96);

    auto tr_yz_xyzzz = pbuffer.data(idx_op_dh + 97);

    auto tr_yz_xzzzz = pbuffer.data(idx_op_dh + 98);

    auto tr_yz_yyyyy = pbuffer.data(idx_op_dh + 99);

    auto tr_yz_yyyyz = pbuffer.data(idx_op_dh + 100);

    auto tr_yz_yyyzz = pbuffer.data(idx_op_dh + 101);

    auto tr_yz_yyzzz = pbuffer.data(idx_op_dh + 102);

    auto tr_yz_yzzzz = pbuffer.data(idx_op_dh + 103);

    auto tr_yz_zzzzz = pbuffer.data(idx_op_dh + 104);

    auto tr_zz_xxxxx = pbuffer.data(idx_op_dh + 105);

    auto tr_zz_xxxxy = pbuffer.data(idx_op_dh + 106);

    auto tr_zz_xxxxz = pbuffer.data(idx_op_dh + 107);

    auto tr_zz_xxxyy = pbuffer.data(idx_op_dh + 108);

    auto tr_zz_xxxyz = pbuffer.data(idx_op_dh + 109);

    auto tr_zz_xxxzz = pbuffer.data(idx_op_dh + 110);

    auto tr_zz_xxyyy = pbuffer.data(idx_op_dh + 111);

    auto tr_zz_xxyyz = pbuffer.data(idx_op_dh + 112);

    auto tr_zz_xxyzz = pbuffer.data(idx_op_dh + 113);

    auto tr_zz_xxzzz = pbuffer.data(idx_op_dh + 114);

    auto tr_zz_xyyyy = pbuffer.data(idx_op_dh + 115);

    auto tr_zz_xyyyz = pbuffer.data(idx_op_dh + 116);

    auto tr_zz_xyyzz = pbuffer.data(idx_op_dh + 117);

    auto tr_zz_xyzzz = pbuffer.data(idx_op_dh + 118);

    auto tr_zz_xzzzz = pbuffer.data(idx_op_dh + 119);

    auto tr_zz_yyyyy = pbuffer.data(idx_op_dh + 120);

    auto tr_zz_yyyyz = pbuffer.data(idx_op_dh + 121);

    auto tr_zz_yyyzz = pbuffer.data(idx_op_dh + 122);

    auto tr_zz_yyzzz = pbuffer.data(idx_op_dh + 123);

    auto tr_zz_yzzzz = pbuffer.data(idx_op_dh + 124);

    auto tr_zz_zzzzz = pbuffer.data(idx_op_dh + 125);

    // Set up components of auxiliary buffer : FD

    auto tr_xxx_xx = pbuffer.data(idx_op_fd);

    auto tr_xxx_xy = pbuffer.data(idx_op_fd + 1);

    auto tr_xxx_xz = pbuffer.data(idx_op_fd + 2);

    auto tr_xxx_yy = pbuffer.data(idx_op_fd + 3);

    auto tr_xxx_yz = pbuffer.data(idx_op_fd + 4);

    auto tr_xxx_zz = pbuffer.data(idx_op_fd + 5);

    auto tr_xxy_xx = pbuffer.data(idx_op_fd + 6);

    auto tr_xxy_xy = pbuffer.data(idx_op_fd + 7);

    auto tr_xxy_xz = pbuffer.data(idx_op_fd + 8);

    auto tr_xxy_yy = pbuffer.data(idx_op_fd + 9);

    auto tr_xxy_yz = pbuffer.data(idx_op_fd + 10);

    auto tr_xxy_zz = pbuffer.data(idx_op_fd + 11);

    auto tr_xxz_xx = pbuffer.data(idx_op_fd + 12);

    auto tr_xxz_xy = pbuffer.data(idx_op_fd + 13);

    auto tr_xxz_xz = pbuffer.data(idx_op_fd + 14);

    auto tr_xxz_yy = pbuffer.data(idx_op_fd + 15);

    auto tr_xxz_yz = pbuffer.data(idx_op_fd + 16);

    auto tr_xxz_zz = pbuffer.data(idx_op_fd + 17);

    auto tr_xyy_xx = pbuffer.data(idx_op_fd + 18);

    auto tr_xyy_xy = pbuffer.data(idx_op_fd + 19);

    auto tr_xyy_xz = pbuffer.data(idx_op_fd + 20);

    auto tr_xyy_yy = pbuffer.data(idx_op_fd + 21);

    auto tr_xyy_yz = pbuffer.data(idx_op_fd + 22);

    auto tr_xyy_zz = pbuffer.data(idx_op_fd + 23);

    auto tr_xyz_xx = pbuffer.data(idx_op_fd + 24);

    auto tr_xyz_xy = pbuffer.data(idx_op_fd + 25);

    auto tr_xyz_xz = pbuffer.data(idx_op_fd + 26);

    auto tr_xyz_yy = pbuffer.data(idx_op_fd + 27);

    auto tr_xyz_yz = pbuffer.data(idx_op_fd + 28);

    auto tr_xyz_zz = pbuffer.data(idx_op_fd + 29);

    auto tr_xzz_xx = pbuffer.data(idx_op_fd + 30);

    auto tr_xzz_xy = pbuffer.data(idx_op_fd + 31);

    auto tr_xzz_xz = pbuffer.data(idx_op_fd + 32);

    auto tr_xzz_yy = pbuffer.data(idx_op_fd + 33);

    auto tr_xzz_yz = pbuffer.data(idx_op_fd + 34);

    auto tr_xzz_zz = pbuffer.data(idx_op_fd + 35);

    auto tr_yyy_xx = pbuffer.data(idx_op_fd + 36);

    auto tr_yyy_xy = pbuffer.data(idx_op_fd + 37);

    auto tr_yyy_xz = pbuffer.data(idx_op_fd + 38);

    auto tr_yyy_yy = pbuffer.data(idx_op_fd + 39);

    auto tr_yyy_yz = pbuffer.data(idx_op_fd + 40);

    auto tr_yyy_zz = pbuffer.data(idx_op_fd + 41);

    auto tr_yyz_xx = pbuffer.data(idx_op_fd + 42);

    auto tr_yyz_xy = pbuffer.data(idx_op_fd + 43);

    auto tr_yyz_xz = pbuffer.data(idx_op_fd + 44);

    auto tr_yyz_yy = pbuffer.data(idx_op_fd + 45);

    auto tr_yyz_yz = pbuffer.data(idx_op_fd + 46);

    auto tr_yyz_zz = pbuffer.data(idx_op_fd + 47);

    auto tr_yzz_xx = pbuffer.data(idx_op_fd + 48);

    auto tr_yzz_xy = pbuffer.data(idx_op_fd + 49);

    auto tr_yzz_xz = pbuffer.data(idx_op_fd + 50);

    auto tr_yzz_yy = pbuffer.data(idx_op_fd + 51);

    auto tr_yzz_yz = pbuffer.data(idx_op_fd + 52);

    auto tr_yzz_zz = pbuffer.data(idx_op_fd + 53);

    auto tr_zzz_xx = pbuffer.data(idx_op_fd + 54);

    auto tr_zzz_xy = pbuffer.data(idx_op_fd + 55);

    auto tr_zzz_xz = pbuffer.data(idx_op_fd + 56);

    auto tr_zzz_yy = pbuffer.data(idx_op_fd + 57);

    auto tr_zzz_yz = pbuffer.data(idx_op_fd + 58);

    auto tr_zzz_zz = pbuffer.data(idx_op_fd + 59);

    // Set up components of auxiliary buffer : FG

    auto tr_xxx_xxxx = pbuffer.data(idx_op_fg);

    auto tr_xxx_xxxy = pbuffer.data(idx_op_fg + 1);

    auto tr_xxx_xxxz = pbuffer.data(idx_op_fg + 2);

    auto tr_xxx_xxyy = pbuffer.data(idx_op_fg + 3);

    auto tr_xxx_xxyz = pbuffer.data(idx_op_fg + 4);

    auto tr_xxx_xxzz = pbuffer.data(idx_op_fg + 5);

    auto tr_xxx_xyyy = pbuffer.data(idx_op_fg + 6);

    auto tr_xxx_xyyz = pbuffer.data(idx_op_fg + 7);

    auto tr_xxx_xyzz = pbuffer.data(idx_op_fg + 8);

    auto tr_xxx_xzzz = pbuffer.data(idx_op_fg + 9);

    auto tr_xxx_yyyy = pbuffer.data(idx_op_fg + 10);

    auto tr_xxx_yyyz = pbuffer.data(idx_op_fg + 11);

    auto tr_xxx_yyzz = pbuffer.data(idx_op_fg + 12);

    auto tr_xxx_yzzz = pbuffer.data(idx_op_fg + 13);

    auto tr_xxx_zzzz = pbuffer.data(idx_op_fg + 14);

    auto tr_xxy_xxxx = pbuffer.data(idx_op_fg + 15);

    auto tr_xxy_xxxy = pbuffer.data(idx_op_fg + 16);

    auto tr_xxy_xxxz = pbuffer.data(idx_op_fg + 17);

    auto tr_xxy_xxyy = pbuffer.data(idx_op_fg + 18);

    auto tr_xxy_xxyz = pbuffer.data(idx_op_fg + 19);

    auto tr_xxy_xxzz = pbuffer.data(idx_op_fg + 20);

    auto tr_xxy_xyyy = pbuffer.data(idx_op_fg + 21);

    auto tr_xxy_xyyz = pbuffer.data(idx_op_fg + 22);

    auto tr_xxy_xyzz = pbuffer.data(idx_op_fg + 23);

    auto tr_xxy_xzzz = pbuffer.data(idx_op_fg + 24);

    auto tr_xxy_yyyy = pbuffer.data(idx_op_fg + 25);

    auto tr_xxy_yyyz = pbuffer.data(idx_op_fg + 26);

    auto tr_xxy_yyzz = pbuffer.data(idx_op_fg + 27);

    auto tr_xxy_yzzz = pbuffer.data(idx_op_fg + 28);

    auto tr_xxy_zzzz = pbuffer.data(idx_op_fg + 29);

    auto tr_xxz_xxxx = pbuffer.data(idx_op_fg + 30);

    auto tr_xxz_xxxy = pbuffer.data(idx_op_fg + 31);

    auto tr_xxz_xxxz = pbuffer.data(idx_op_fg + 32);

    auto tr_xxz_xxyy = pbuffer.data(idx_op_fg + 33);

    auto tr_xxz_xxyz = pbuffer.data(idx_op_fg + 34);

    auto tr_xxz_xxzz = pbuffer.data(idx_op_fg + 35);

    auto tr_xxz_xyyy = pbuffer.data(idx_op_fg + 36);

    auto tr_xxz_xyyz = pbuffer.data(idx_op_fg + 37);

    auto tr_xxz_xyzz = pbuffer.data(idx_op_fg + 38);

    auto tr_xxz_xzzz = pbuffer.data(idx_op_fg + 39);

    auto tr_xxz_yyyy = pbuffer.data(idx_op_fg + 40);

    auto tr_xxz_yyyz = pbuffer.data(idx_op_fg + 41);

    auto tr_xxz_yyzz = pbuffer.data(idx_op_fg + 42);

    auto tr_xxz_yzzz = pbuffer.data(idx_op_fg + 43);

    auto tr_xxz_zzzz = pbuffer.data(idx_op_fg + 44);

    auto tr_xyy_xxxx = pbuffer.data(idx_op_fg + 45);

    auto tr_xyy_xxxy = pbuffer.data(idx_op_fg + 46);

    auto tr_xyy_xxxz = pbuffer.data(idx_op_fg + 47);

    auto tr_xyy_xxyy = pbuffer.data(idx_op_fg + 48);

    auto tr_xyy_xxyz = pbuffer.data(idx_op_fg + 49);

    auto tr_xyy_xxzz = pbuffer.data(idx_op_fg + 50);

    auto tr_xyy_xyyy = pbuffer.data(idx_op_fg + 51);

    auto tr_xyy_xyyz = pbuffer.data(idx_op_fg + 52);

    auto tr_xyy_xyzz = pbuffer.data(idx_op_fg + 53);

    auto tr_xyy_xzzz = pbuffer.data(idx_op_fg + 54);

    auto tr_xyy_yyyy = pbuffer.data(idx_op_fg + 55);

    auto tr_xyy_yyyz = pbuffer.data(idx_op_fg + 56);

    auto tr_xyy_yyzz = pbuffer.data(idx_op_fg + 57);

    auto tr_xyy_yzzz = pbuffer.data(idx_op_fg + 58);

    auto tr_xyy_zzzz = pbuffer.data(idx_op_fg + 59);

    auto tr_xyz_xxxx = pbuffer.data(idx_op_fg + 60);

    auto tr_xyz_xxxy = pbuffer.data(idx_op_fg + 61);

    auto tr_xyz_xxxz = pbuffer.data(idx_op_fg + 62);

    auto tr_xyz_xxyy = pbuffer.data(idx_op_fg + 63);

    auto tr_xyz_xxyz = pbuffer.data(idx_op_fg + 64);

    auto tr_xyz_xxzz = pbuffer.data(idx_op_fg + 65);

    auto tr_xyz_xyyy = pbuffer.data(idx_op_fg + 66);

    auto tr_xyz_xyyz = pbuffer.data(idx_op_fg + 67);

    auto tr_xyz_xyzz = pbuffer.data(idx_op_fg + 68);

    auto tr_xyz_xzzz = pbuffer.data(idx_op_fg + 69);

    auto tr_xyz_yyyy = pbuffer.data(idx_op_fg + 70);

    auto tr_xyz_yyyz = pbuffer.data(idx_op_fg + 71);

    auto tr_xyz_yyzz = pbuffer.data(idx_op_fg + 72);

    auto tr_xyz_yzzz = pbuffer.data(idx_op_fg + 73);

    auto tr_xyz_zzzz = pbuffer.data(idx_op_fg + 74);

    auto tr_xzz_xxxx = pbuffer.data(idx_op_fg + 75);

    auto tr_xzz_xxxy = pbuffer.data(idx_op_fg + 76);

    auto tr_xzz_xxxz = pbuffer.data(idx_op_fg + 77);

    auto tr_xzz_xxyy = pbuffer.data(idx_op_fg + 78);

    auto tr_xzz_xxyz = pbuffer.data(idx_op_fg + 79);

    auto tr_xzz_xxzz = pbuffer.data(idx_op_fg + 80);

    auto tr_xzz_xyyy = pbuffer.data(idx_op_fg + 81);

    auto tr_xzz_xyyz = pbuffer.data(idx_op_fg + 82);

    auto tr_xzz_xyzz = pbuffer.data(idx_op_fg + 83);

    auto tr_xzz_xzzz = pbuffer.data(idx_op_fg + 84);

    auto tr_xzz_yyyy = pbuffer.data(idx_op_fg + 85);

    auto tr_xzz_yyyz = pbuffer.data(idx_op_fg + 86);

    auto tr_xzz_yyzz = pbuffer.data(idx_op_fg + 87);

    auto tr_xzz_yzzz = pbuffer.data(idx_op_fg + 88);

    auto tr_xzz_zzzz = pbuffer.data(idx_op_fg + 89);

    auto tr_yyy_xxxx = pbuffer.data(idx_op_fg + 90);

    auto tr_yyy_xxxy = pbuffer.data(idx_op_fg + 91);

    auto tr_yyy_xxxz = pbuffer.data(idx_op_fg + 92);

    auto tr_yyy_xxyy = pbuffer.data(idx_op_fg + 93);

    auto tr_yyy_xxyz = pbuffer.data(idx_op_fg + 94);

    auto tr_yyy_xxzz = pbuffer.data(idx_op_fg + 95);

    auto tr_yyy_xyyy = pbuffer.data(idx_op_fg + 96);

    auto tr_yyy_xyyz = pbuffer.data(idx_op_fg + 97);

    auto tr_yyy_xyzz = pbuffer.data(idx_op_fg + 98);

    auto tr_yyy_xzzz = pbuffer.data(idx_op_fg + 99);

    auto tr_yyy_yyyy = pbuffer.data(idx_op_fg + 100);

    auto tr_yyy_yyyz = pbuffer.data(idx_op_fg + 101);

    auto tr_yyy_yyzz = pbuffer.data(idx_op_fg + 102);

    auto tr_yyy_yzzz = pbuffer.data(idx_op_fg + 103);

    auto tr_yyy_zzzz = pbuffer.data(idx_op_fg + 104);

    auto tr_yyz_xxxx = pbuffer.data(idx_op_fg + 105);

    auto tr_yyz_xxxy = pbuffer.data(idx_op_fg + 106);

    auto tr_yyz_xxxz = pbuffer.data(idx_op_fg + 107);

    auto tr_yyz_xxyy = pbuffer.data(idx_op_fg + 108);

    auto tr_yyz_xxyz = pbuffer.data(idx_op_fg + 109);

    auto tr_yyz_xxzz = pbuffer.data(idx_op_fg + 110);

    auto tr_yyz_xyyy = pbuffer.data(idx_op_fg + 111);

    auto tr_yyz_xyyz = pbuffer.data(idx_op_fg + 112);

    auto tr_yyz_xyzz = pbuffer.data(idx_op_fg + 113);

    auto tr_yyz_xzzz = pbuffer.data(idx_op_fg + 114);

    auto tr_yyz_yyyy = pbuffer.data(idx_op_fg + 115);

    auto tr_yyz_yyyz = pbuffer.data(idx_op_fg + 116);

    auto tr_yyz_yyzz = pbuffer.data(idx_op_fg + 117);

    auto tr_yyz_yzzz = pbuffer.data(idx_op_fg + 118);

    auto tr_yyz_zzzz = pbuffer.data(idx_op_fg + 119);

    auto tr_yzz_xxxx = pbuffer.data(idx_op_fg + 120);

    auto tr_yzz_xxxy = pbuffer.data(idx_op_fg + 121);

    auto tr_yzz_xxxz = pbuffer.data(idx_op_fg + 122);

    auto tr_yzz_xxyy = pbuffer.data(idx_op_fg + 123);

    auto tr_yzz_xxyz = pbuffer.data(idx_op_fg + 124);

    auto tr_yzz_xxzz = pbuffer.data(idx_op_fg + 125);

    auto tr_yzz_xyyy = pbuffer.data(idx_op_fg + 126);

    auto tr_yzz_xyyz = pbuffer.data(idx_op_fg + 127);

    auto tr_yzz_xyzz = pbuffer.data(idx_op_fg + 128);

    auto tr_yzz_xzzz = pbuffer.data(idx_op_fg + 129);

    auto tr_yzz_yyyy = pbuffer.data(idx_op_fg + 130);

    auto tr_yzz_yyyz = pbuffer.data(idx_op_fg + 131);

    auto tr_yzz_yyzz = pbuffer.data(idx_op_fg + 132);

    auto tr_yzz_yzzz = pbuffer.data(idx_op_fg + 133);

    auto tr_yzz_zzzz = pbuffer.data(idx_op_fg + 134);

    auto tr_zzz_xxxx = pbuffer.data(idx_op_fg + 135);

    auto tr_zzz_xxxy = pbuffer.data(idx_op_fg + 136);

    auto tr_zzz_xxxz = pbuffer.data(idx_op_fg + 137);

    auto tr_zzz_xxyy = pbuffer.data(idx_op_fg + 138);

    auto tr_zzz_xxyz = pbuffer.data(idx_op_fg + 139);

    auto tr_zzz_xxzz = pbuffer.data(idx_op_fg + 140);

    auto tr_zzz_xyyy = pbuffer.data(idx_op_fg + 141);

    auto tr_zzz_xyyz = pbuffer.data(idx_op_fg + 142);

    auto tr_zzz_xyzz = pbuffer.data(idx_op_fg + 143);

    auto tr_zzz_xzzz = pbuffer.data(idx_op_fg + 144);

    auto tr_zzz_yyyy = pbuffer.data(idx_op_fg + 145);

    auto tr_zzz_yyyz = pbuffer.data(idx_op_fg + 146);

    auto tr_zzz_yyzz = pbuffer.data(idx_op_fg + 147);

    auto tr_zzz_yzzz = pbuffer.data(idx_op_fg + 148);

    auto tr_zzz_zzzz = pbuffer.data(idx_op_fg + 149);

    // Set up components of auxiliary buffer : FI

    auto tr_xxx_xxxxxx = pbuffer.data(idx_op_fi);

    auto tr_xxx_xxxxxy = pbuffer.data(idx_op_fi + 1);

    auto tr_xxx_xxxxxz = pbuffer.data(idx_op_fi + 2);

    auto tr_xxx_xxxxyy = pbuffer.data(idx_op_fi + 3);

    auto tr_xxx_xxxxyz = pbuffer.data(idx_op_fi + 4);

    auto tr_xxx_xxxxzz = pbuffer.data(idx_op_fi + 5);

    auto tr_xxx_xxxyyy = pbuffer.data(idx_op_fi + 6);

    auto tr_xxx_xxxyyz = pbuffer.data(idx_op_fi + 7);

    auto tr_xxx_xxxyzz = pbuffer.data(idx_op_fi + 8);

    auto tr_xxx_xxxzzz = pbuffer.data(idx_op_fi + 9);

    auto tr_xxx_xxyyyy = pbuffer.data(idx_op_fi + 10);

    auto tr_xxx_xxyyyz = pbuffer.data(idx_op_fi + 11);

    auto tr_xxx_xxyyzz = pbuffer.data(idx_op_fi + 12);

    auto tr_xxx_xxyzzz = pbuffer.data(idx_op_fi + 13);

    auto tr_xxx_xxzzzz = pbuffer.data(idx_op_fi + 14);

    auto tr_xxx_xyyyyy = pbuffer.data(idx_op_fi + 15);

    auto tr_xxx_xyyyyz = pbuffer.data(idx_op_fi + 16);

    auto tr_xxx_xyyyzz = pbuffer.data(idx_op_fi + 17);

    auto tr_xxx_xyyzzz = pbuffer.data(idx_op_fi + 18);

    auto tr_xxx_xyzzzz = pbuffer.data(idx_op_fi + 19);

    auto tr_xxx_xzzzzz = pbuffer.data(idx_op_fi + 20);

    auto tr_xxx_yyyyyy = pbuffer.data(idx_op_fi + 21);

    auto tr_xxx_yyyyyz = pbuffer.data(idx_op_fi + 22);

    auto tr_xxx_yyyyzz = pbuffer.data(idx_op_fi + 23);

    auto tr_xxx_yyyzzz = pbuffer.data(idx_op_fi + 24);

    auto tr_xxx_yyzzzz = pbuffer.data(idx_op_fi + 25);

    auto tr_xxx_yzzzzz = pbuffer.data(idx_op_fi + 26);

    auto tr_xxx_zzzzzz = pbuffer.data(idx_op_fi + 27);

    auto tr_xxy_xxxxxx = pbuffer.data(idx_op_fi + 28);

    auto tr_xxy_xxxxxy = pbuffer.data(idx_op_fi + 29);

    auto tr_xxy_xxxxxz = pbuffer.data(idx_op_fi + 30);

    auto tr_xxy_xxxxyy = pbuffer.data(idx_op_fi + 31);

    auto tr_xxy_xxxxyz = pbuffer.data(idx_op_fi + 32);

    auto tr_xxy_xxxxzz = pbuffer.data(idx_op_fi + 33);

    auto tr_xxy_xxxyyy = pbuffer.data(idx_op_fi + 34);

    auto tr_xxy_xxxyyz = pbuffer.data(idx_op_fi + 35);

    auto tr_xxy_xxxyzz = pbuffer.data(idx_op_fi + 36);

    auto tr_xxy_xxxzzz = pbuffer.data(idx_op_fi + 37);

    auto tr_xxy_xxyyyy = pbuffer.data(idx_op_fi + 38);

    auto tr_xxy_xxyyyz = pbuffer.data(idx_op_fi + 39);

    auto tr_xxy_xxyyzz = pbuffer.data(idx_op_fi + 40);

    auto tr_xxy_xxyzzz = pbuffer.data(idx_op_fi + 41);

    auto tr_xxy_xxzzzz = pbuffer.data(idx_op_fi + 42);

    auto tr_xxy_xyyyyy = pbuffer.data(idx_op_fi + 43);

    auto tr_xxy_xyyyyz = pbuffer.data(idx_op_fi + 44);

    auto tr_xxy_xyyyzz = pbuffer.data(idx_op_fi + 45);

    auto tr_xxy_xyyzzz = pbuffer.data(idx_op_fi + 46);

    auto tr_xxy_xyzzzz = pbuffer.data(idx_op_fi + 47);

    auto tr_xxy_xzzzzz = pbuffer.data(idx_op_fi + 48);

    auto tr_xxy_yyyyyy = pbuffer.data(idx_op_fi + 49);

    auto tr_xxy_yyyyyz = pbuffer.data(idx_op_fi + 50);

    auto tr_xxy_yyyyzz = pbuffer.data(idx_op_fi + 51);

    auto tr_xxy_yyyzzz = pbuffer.data(idx_op_fi + 52);

    auto tr_xxy_yyzzzz = pbuffer.data(idx_op_fi + 53);

    auto tr_xxy_yzzzzz = pbuffer.data(idx_op_fi + 54);

    auto tr_xxy_zzzzzz = pbuffer.data(idx_op_fi + 55);

    auto tr_xxz_xxxxxx = pbuffer.data(idx_op_fi + 56);

    auto tr_xxz_xxxxxy = pbuffer.data(idx_op_fi + 57);

    auto tr_xxz_xxxxxz = pbuffer.data(idx_op_fi + 58);

    auto tr_xxz_xxxxyy = pbuffer.data(idx_op_fi + 59);

    auto tr_xxz_xxxxyz = pbuffer.data(idx_op_fi + 60);

    auto tr_xxz_xxxxzz = pbuffer.data(idx_op_fi + 61);

    auto tr_xxz_xxxyyy = pbuffer.data(idx_op_fi + 62);

    auto tr_xxz_xxxyyz = pbuffer.data(idx_op_fi + 63);

    auto tr_xxz_xxxyzz = pbuffer.data(idx_op_fi + 64);

    auto tr_xxz_xxxzzz = pbuffer.data(idx_op_fi + 65);

    auto tr_xxz_xxyyyy = pbuffer.data(idx_op_fi + 66);

    auto tr_xxz_xxyyyz = pbuffer.data(idx_op_fi + 67);

    auto tr_xxz_xxyyzz = pbuffer.data(idx_op_fi + 68);

    auto tr_xxz_xxyzzz = pbuffer.data(idx_op_fi + 69);

    auto tr_xxz_xxzzzz = pbuffer.data(idx_op_fi + 70);

    auto tr_xxz_xyyyyy = pbuffer.data(idx_op_fi + 71);

    auto tr_xxz_xyyyyz = pbuffer.data(idx_op_fi + 72);

    auto tr_xxz_xyyyzz = pbuffer.data(idx_op_fi + 73);

    auto tr_xxz_xyyzzz = pbuffer.data(idx_op_fi + 74);

    auto tr_xxz_xyzzzz = pbuffer.data(idx_op_fi + 75);

    auto tr_xxz_xzzzzz = pbuffer.data(idx_op_fi + 76);

    auto tr_xxz_yyyyyy = pbuffer.data(idx_op_fi + 77);

    auto tr_xxz_yyyyyz = pbuffer.data(idx_op_fi + 78);

    auto tr_xxz_yyyyzz = pbuffer.data(idx_op_fi + 79);

    auto tr_xxz_yyyzzz = pbuffer.data(idx_op_fi + 80);

    auto tr_xxz_yyzzzz = pbuffer.data(idx_op_fi + 81);

    auto tr_xxz_yzzzzz = pbuffer.data(idx_op_fi + 82);

    auto tr_xxz_zzzzzz = pbuffer.data(idx_op_fi + 83);

    auto tr_xyy_xxxxxx = pbuffer.data(idx_op_fi + 84);

    auto tr_xyy_xxxxxy = pbuffer.data(idx_op_fi + 85);

    auto tr_xyy_xxxxxz = pbuffer.data(idx_op_fi + 86);

    auto tr_xyy_xxxxyy = pbuffer.data(idx_op_fi + 87);

    auto tr_xyy_xxxxyz = pbuffer.data(idx_op_fi + 88);

    auto tr_xyy_xxxxzz = pbuffer.data(idx_op_fi + 89);

    auto tr_xyy_xxxyyy = pbuffer.data(idx_op_fi + 90);

    auto tr_xyy_xxxyyz = pbuffer.data(idx_op_fi + 91);

    auto tr_xyy_xxxyzz = pbuffer.data(idx_op_fi + 92);

    auto tr_xyy_xxxzzz = pbuffer.data(idx_op_fi + 93);

    auto tr_xyy_xxyyyy = pbuffer.data(idx_op_fi + 94);

    auto tr_xyy_xxyyyz = pbuffer.data(idx_op_fi + 95);

    auto tr_xyy_xxyyzz = pbuffer.data(idx_op_fi + 96);

    auto tr_xyy_xxyzzz = pbuffer.data(idx_op_fi + 97);

    auto tr_xyy_xxzzzz = pbuffer.data(idx_op_fi + 98);

    auto tr_xyy_xyyyyy = pbuffer.data(idx_op_fi + 99);

    auto tr_xyy_xyyyyz = pbuffer.data(idx_op_fi + 100);

    auto tr_xyy_xyyyzz = pbuffer.data(idx_op_fi + 101);

    auto tr_xyy_xyyzzz = pbuffer.data(idx_op_fi + 102);

    auto tr_xyy_xyzzzz = pbuffer.data(idx_op_fi + 103);

    auto tr_xyy_xzzzzz = pbuffer.data(idx_op_fi + 104);

    auto tr_xyy_yyyyyy = pbuffer.data(idx_op_fi + 105);

    auto tr_xyy_yyyyyz = pbuffer.data(idx_op_fi + 106);

    auto tr_xyy_yyyyzz = pbuffer.data(idx_op_fi + 107);

    auto tr_xyy_yyyzzz = pbuffer.data(idx_op_fi + 108);

    auto tr_xyy_yyzzzz = pbuffer.data(idx_op_fi + 109);

    auto tr_xyy_yzzzzz = pbuffer.data(idx_op_fi + 110);

    auto tr_xyy_zzzzzz = pbuffer.data(idx_op_fi + 111);

    auto tr_xyz_xxxxxx = pbuffer.data(idx_op_fi + 112);

    auto tr_xyz_xxxxxy = pbuffer.data(idx_op_fi + 113);

    auto tr_xyz_xxxxxz = pbuffer.data(idx_op_fi + 114);

    auto tr_xyz_xxxxyy = pbuffer.data(idx_op_fi + 115);

    auto tr_xyz_xxxxyz = pbuffer.data(idx_op_fi + 116);

    auto tr_xyz_xxxxzz = pbuffer.data(idx_op_fi + 117);

    auto tr_xyz_xxxyyy = pbuffer.data(idx_op_fi + 118);

    auto tr_xyz_xxxyyz = pbuffer.data(idx_op_fi + 119);

    auto tr_xyz_xxxyzz = pbuffer.data(idx_op_fi + 120);

    auto tr_xyz_xxxzzz = pbuffer.data(idx_op_fi + 121);

    auto tr_xyz_xxyyyy = pbuffer.data(idx_op_fi + 122);

    auto tr_xyz_xxyyyz = pbuffer.data(idx_op_fi + 123);

    auto tr_xyz_xxyyzz = pbuffer.data(idx_op_fi + 124);

    auto tr_xyz_xxyzzz = pbuffer.data(idx_op_fi + 125);

    auto tr_xyz_xxzzzz = pbuffer.data(idx_op_fi + 126);

    auto tr_xyz_xyyyyy = pbuffer.data(idx_op_fi + 127);

    auto tr_xyz_xyyyyz = pbuffer.data(idx_op_fi + 128);

    auto tr_xyz_xyyyzz = pbuffer.data(idx_op_fi + 129);

    auto tr_xyz_xyyzzz = pbuffer.data(idx_op_fi + 130);

    auto tr_xyz_xyzzzz = pbuffer.data(idx_op_fi + 131);

    auto tr_xyz_xzzzzz = pbuffer.data(idx_op_fi + 132);

    auto tr_xyz_yyyyyy = pbuffer.data(idx_op_fi + 133);

    auto tr_xyz_yyyyyz = pbuffer.data(idx_op_fi + 134);

    auto tr_xyz_yyyyzz = pbuffer.data(idx_op_fi + 135);

    auto tr_xyz_yyyzzz = pbuffer.data(idx_op_fi + 136);

    auto tr_xyz_yyzzzz = pbuffer.data(idx_op_fi + 137);

    auto tr_xyz_yzzzzz = pbuffer.data(idx_op_fi + 138);

    auto tr_xyz_zzzzzz = pbuffer.data(idx_op_fi + 139);

    auto tr_xzz_xxxxxx = pbuffer.data(idx_op_fi + 140);

    auto tr_xzz_xxxxxy = pbuffer.data(idx_op_fi + 141);

    auto tr_xzz_xxxxxz = pbuffer.data(idx_op_fi + 142);

    auto tr_xzz_xxxxyy = pbuffer.data(idx_op_fi + 143);

    auto tr_xzz_xxxxyz = pbuffer.data(idx_op_fi + 144);

    auto tr_xzz_xxxxzz = pbuffer.data(idx_op_fi + 145);

    auto tr_xzz_xxxyyy = pbuffer.data(idx_op_fi + 146);

    auto tr_xzz_xxxyyz = pbuffer.data(idx_op_fi + 147);

    auto tr_xzz_xxxyzz = pbuffer.data(idx_op_fi + 148);

    auto tr_xzz_xxxzzz = pbuffer.data(idx_op_fi + 149);

    auto tr_xzz_xxyyyy = pbuffer.data(idx_op_fi + 150);

    auto tr_xzz_xxyyyz = pbuffer.data(idx_op_fi + 151);

    auto tr_xzz_xxyyzz = pbuffer.data(idx_op_fi + 152);

    auto tr_xzz_xxyzzz = pbuffer.data(idx_op_fi + 153);

    auto tr_xzz_xxzzzz = pbuffer.data(idx_op_fi + 154);

    auto tr_xzz_xyyyyy = pbuffer.data(idx_op_fi + 155);

    auto tr_xzz_xyyyyz = pbuffer.data(idx_op_fi + 156);

    auto tr_xzz_xyyyzz = pbuffer.data(idx_op_fi + 157);

    auto tr_xzz_xyyzzz = pbuffer.data(idx_op_fi + 158);

    auto tr_xzz_xyzzzz = pbuffer.data(idx_op_fi + 159);

    auto tr_xzz_xzzzzz = pbuffer.data(idx_op_fi + 160);

    auto tr_xzz_yyyyyy = pbuffer.data(idx_op_fi + 161);

    auto tr_xzz_yyyyyz = pbuffer.data(idx_op_fi + 162);

    auto tr_xzz_yyyyzz = pbuffer.data(idx_op_fi + 163);

    auto tr_xzz_yyyzzz = pbuffer.data(idx_op_fi + 164);

    auto tr_xzz_yyzzzz = pbuffer.data(idx_op_fi + 165);

    auto tr_xzz_yzzzzz = pbuffer.data(idx_op_fi + 166);

    auto tr_xzz_zzzzzz = pbuffer.data(idx_op_fi + 167);

    auto tr_yyy_xxxxxx = pbuffer.data(idx_op_fi + 168);

    auto tr_yyy_xxxxxy = pbuffer.data(idx_op_fi + 169);

    auto tr_yyy_xxxxxz = pbuffer.data(idx_op_fi + 170);

    auto tr_yyy_xxxxyy = pbuffer.data(idx_op_fi + 171);

    auto tr_yyy_xxxxyz = pbuffer.data(idx_op_fi + 172);

    auto tr_yyy_xxxxzz = pbuffer.data(idx_op_fi + 173);

    auto tr_yyy_xxxyyy = pbuffer.data(idx_op_fi + 174);

    auto tr_yyy_xxxyyz = pbuffer.data(idx_op_fi + 175);

    auto tr_yyy_xxxyzz = pbuffer.data(idx_op_fi + 176);

    auto tr_yyy_xxxzzz = pbuffer.data(idx_op_fi + 177);

    auto tr_yyy_xxyyyy = pbuffer.data(idx_op_fi + 178);

    auto tr_yyy_xxyyyz = pbuffer.data(idx_op_fi + 179);

    auto tr_yyy_xxyyzz = pbuffer.data(idx_op_fi + 180);

    auto tr_yyy_xxyzzz = pbuffer.data(idx_op_fi + 181);

    auto tr_yyy_xxzzzz = pbuffer.data(idx_op_fi + 182);

    auto tr_yyy_xyyyyy = pbuffer.data(idx_op_fi + 183);

    auto tr_yyy_xyyyyz = pbuffer.data(idx_op_fi + 184);

    auto tr_yyy_xyyyzz = pbuffer.data(idx_op_fi + 185);

    auto tr_yyy_xyyzzz = pbuffer.data(idx_op_fi + 186);

    auto tr_yyy_xyzzzz = pbuffer.data(idx_op_fi + 187);

    auto tr_yyy_xzzzzz = pbuffer.data(idx_op_fi + 188);

    auto tr_yyy_yyyyyy = pbuffer.data(idx_op_fi + 189);

    auto tr_yyy_yyyyyz = pbuffer.data(idx_op_fi + 190);

    auto tr_yyy_yyyyzz = pbuffer.data(idx_op_fi + 191);

    auto tr_yyy_yyyzzz = pbuffer.data(idx_op_fi + 192);

    auto tr_yyy_yyzzzz = pbuffer.data(idx_op_fi + 193);

    auto tr_yyy_yzzzzz = pbuffer.data(idx_op_fi + 194);

    auto tr_yyy_zzzzzz = pbuffer.data(idx_op_fi + 195);

    auto tr_yyz_xxxxxx = pbuffer.data(idx_op_fi + 196);

    auto tr_yyz_xxxxxy = pbuffer.data(idx_op_fi + 197);

    auto tr_yyz_xxxxxz = pbuffer.data(idx_op_fi + 198);

    auto tr_yyz_xxxxyy = pbuffer.data(idx_op_fi + 199);

    auto tr_yyz_xxxxyz = pbuffer.data(idx_op_fi + 200);

    auto tr_yyz_xxxxzz = pbuffer.data(idx_op_fi + 201);

    auto tr_yyz_xxxyyy = pbuffer.data(idx_op_fi + 202);

    auto tr_yyz_xxxyyz = pbuffer.data(idx_op_fi + 203);

    auto tr_yyz_xxxyzz = pbuffer.data(idx_op_fi + 204);

    auto tr_yyz_xxxzzz = pbuffer.data(idx_op_fi + 205);

    auto tr_yyz_xxyyyy = pbuffer.data(idx_op_fi + 206);

    auto tr_yyz_xxyyyz = pbuffer.data(idx_op_fi + 207);

    auto tr_yyz_xxyyzz = pbuffer.data(idx_op_fi + 208);

    auto tr_yyz_xxyzzz = pbuffer.data(idx_op_fi + 209);

    auto tr_yyz_xxzzzz = pbuffer.data(idx_op_fi + 210);

    auto tr_yyz_xyyyyy = pbuffer.data(idx_op_fi + 211);

    auto tr_yyz_xyyyyz = pbuffer.data(idx_op_fi + 212);

    auto tr_yyz_xyyyzz = pbuffer.data(idx_op_fi + 213);

    auto tr_yyz_xyyzzz = pbuffer.data(idx_op_fi + 214);

    auto tr_yyz_xyzzzz = pbuffer.data(idx_op_fi + 215);

    auto tr_yyz_xzzzzz = pbuffer.data(idx_op_fi + 216);

    auto tr_yyz_yyyyyy = pbuffer.data(idx_op_fi + 217);

    auto tr_yyz_yyyyyz = pbuffer.data(idx_op_fi + 218);

    auto tr_yyz_yyyyzz = pbuffer.data(idx_op_fi + 219);

    auto tr_yyz_yyyzzz = pbuffer.data(idx_op_fi + 220);

    auto tr_yyz_yyzzzz = pbuffer.data(idx_op_fi + 221);

    auto tr_yyz_yzzzzz = pbuffer.data(idx_op_fi + 222);

    auto tr_yyz_zzzzzz = pbuffer.data(idx_op_fi + 223);

    auto tr_yzz_xxxxxx = pbuffer.data(idx_op_fi + 224);

    auto tr_yzz_xxxxxy = pbuffer.data(idx_op_fi + 225);

    auto tr_yzz_xxxxxz = pbuffer.data(idx_op_fi + 226);

    auto tr_yzz_xxxxyy = pbuffer.data(idx_op_fi + 227);

    auto tr_yzz_xxxxyz = pbuffer.data(idx_op_fi + 228);

    auto tr_yzz_xxxxzz = pbuffer.data(idx_op_fi + 229);

    auto tr_yzz_xxxyyy = pbuffer.data(idx_op_fi + 230);

    auto tr_yzz_xxxyyz = pbuffer.data(idx_op_fi + 231);

    auto tr_yzz_xxxyzz = pbuffer.data(idx_op_fi + 232);

    auto tr_yzz_xxxzzz = pbuffer.data(idx_op_fi + 233);

    auto tr_yzz_xxyyyy = pbuffer.data(idx_op_fi + 234);

    auto tr_yzz_xxyyyz = pbuffer.data(idx_op_fi + 235);

    auto tr_yzz_xxyyzz = pbuffer.data(idx_op_fi + 236);

    auto tr_yzz_xxyzzz = pbuffer.data(idx_op_fi + 237);

    auto tr_yzz_xxzzzz = pbuffer.data(idx_op_fi + 238);

    auto tr_yzz_xyyyyy = pbuffer.data(idx_op_fi + 239);

    auto tr_yzz_xyyyyz = pbuffer.data(idx_op_fi + 240);

    auto tr_yzz_xyyyzz = pbuffer.data(idx_op_fi + 241);

    auto tr_yzz_xyyzzz = pbuffer.data(idx_op_fi + 242);

    auto tr_yzz_xyzzzz = pbuffer.data(idx_op_fi + 243);

    auto tr_yzz_xzzzzz = pbuffer.data(idx_op_fi + 244);

    auto tr_yzz_yyyyyy = pbuffer.data(idx_op_fi + 245);

    auto tr_yzz_yyyyyz = pbuffer.data(idx_op_fi + 246);

    auto tr_yzz_yyyyzz = pbuffer.data(idx_op_fi + 247);

    auto tr_yzz_yyyzzz = pbuffer.data(idx_op_fi + 248);

    auto tr_yzz_yyzzzz = pbuffer.data(idx_op_fi + 249);

    auto tr_yzz_yzzzzz = pbuffer.data(idx_op_fi + 250);

    auto tr_yzz_zzzzzz = pbuffer.data(idx_op_fi + 251);

    auto tr_zzz_xxxxxx = pbuffer.data(idx_op_fi + 252);

    auto tr_zzz_xxxxxy = pbuffer.data(idx_op_fi + 253);

    auto tr_zzz_xxxxxz = pbuffer.data(idx_op_fi + 254);

    auto tr_zzz_xxxxyy = pbuffer.data(idx_op_fi + 255);

    auto tr_zzz_xxxxyz = pbuffer.data(idx_op_fi + 256);

    auto tr_zzz_xxxxzz = pbuffer.data(idx_op_fi + 257);

    auto tr_zzz_xxxyyy = pbuffer.data(idx_op_fi + 258);

    auto tr_zzz_xxxyyz = pbuffer.data(idx_op_fi + 259);

    auto tr_zzz_xxxyzz = pbuffer.data(idx_op_fi + 260);

    auto tr_zzz_xxxzzz = pbuffer.data(idx_op_fi + 261);

    auto tr_zzz_xxyyyy = pbuffer.data(idx_op_fi + 262);

    auto tr_zzz_xxyyyz = pbuffer.data(idx_op_fi + 263);

    auto tr_zzz_xxyyzz = pbuffer.data(idx_op_fi + 264);

    auto tr_zzz_xxyzzz = pbuffer.data(idx_op_fi + 265);

    auto tr_zzz_xxzzzz = pbuffer.data(idx_op_fi + 266);

    auto tr_zzz_xyyyyy = pbuffer.data(idx_op_fi + 267);

    auto tr_zzz_xyyyyz = pbuffer.data(idx_op_fi + 268);

    auto tr_zzz_xyyyzz = pbuffer.data(idx_op_fi + 269);

    auto tr_zzz_xyyzzz = pbuffer.data(idx_op_fi + 270);

    auto tr_zzz_xyzzzz = pbuffer.data(idx_op_fi + 271);

    auto tr_zzz_xzzzzz = pbuffer.data(idx_op_fi + 272);

    auto tr_zzz_yyyyyy = pbuffer.data(idx_op_fi + 273);

    auto tr_zzz_yyyyyz = pbuffer.data(idx_op_fi + 274);

    auto tr_zzz_yyyyzz = pbuffer.data(idx_op_fi + 275);

    auto tr_zzz_yyyzzz = pbuffer.data(idx_op_fi + 276);

    auto tr_zzz_yyzzzz = pbuffer.data(idx_op_fi + 277);

    auto tr_zzz_yzzzzz = pbuffer.data(idx_op_fi + 278);

    auto tr_zzz_zzzzzz = pbuffer.data(idx_op_fi + 279);

    // Set up components of auxiliary buffer : GF

    auto tr_xxxx_xxx = pbuffer.data(idx_op_gf);

    auto tr_xxxx_xxy = pbuffer.data(idx_op_gf + 1);

    auto tr_xxxx_xxz = pbuffer.data(idx_op_gf + 2);

    auto tr_xxxx_xyy = pbuffer.data(idx_op_gf + 3);

    auto tr_xxxx_xyz = pbuffer.data(idx_op_gf + 4);

    auto tr_xxxx_xzz = pbuffer.data(idx_op_gf + 5);

    auto tr_xxxx_yyy = pbuffer.data(idx_op_gf + 6);

    auto tr_xxxx_yyz = pbuffer.data(idx_op_gf + 7);

    auto tr_xxxx_yzz = pbuffer.data(idx_op_gf + 8);

    auto tr_xxxx_zzz = pbuffer.data(idx_op_gf + 9);

    auto tr_xxxy_xxx = pbuffer.data(idx_op_gf + 10);

    auto tr_xxxy_xxy = pbuffer.data(idx_op_gf + 11);

    auto tr_xxxy_xxz = pbuffer.data(idx_op_gf + 12);

    auto tr_xxxy_xyy = pbuffer.data(idx_op_gf + 13);

    auto tr_xxxy_xyz = pbuffer.data(idx_op_gf + 14);

    auto tr_xxxy_xzz = pbuffer.data(idx_op_gf + 15);

    auto tr_xxxy_yyy = pbuffer.data(idx_op_gf + 16);

    auto tr_xxxy_yyz = pbuffer.data(idx_op_gf + 17);

    auto tr_xxxy_yzz = pbuffer.data(idx_op_gf + 18);

    auto tr_xxxy_zzz = pbuffer.data(idx_op_gf + 19);

    auto tr_xxxz_xxx = pbuffer.data(idx_op_gf + 20);

    auto tr_xxxz_xxy = pbuffer.data(idx_op_gf + 21);

    auto tr_xxxz_xxz = pbuffer.data(idx_op_gf + 22);

    auto tr_xxxz_xyy = pbuffer.data(idx_op_gf + 23);

    auto tr_xxxz_xyz = pbuffer.data(idx_op_gf + 24);

    auto tr_xxxz_xzz = pbuffer.data(idx_op_gf + 25);

    auto tr_xxxz_yyy = pbuffer.data(idx_op_gf + 26);

    auto tr_xxxz_yyz = pbuffer.data(idx_op_gf + 27);

    auto tr_xxxz_yzz = pbuffer.data(idx_op_gf + 28);

    auto tr_xxxz_zzz = pbuffer.data(idx_op_gf + 29);

    auto tr_xxyy_xxx = pbuffer.data(idx_op_gf + 30);

    auto tr_xxyy_xxy = pbuffer.data(idx_op_gf + 31);

    auto tr_xxyy_xxz = pbuffer.data(idx_op_gf + 32);

    auto tr_xxyy_xyy = pbuffer.data(idx_op_gf + 33);

    auto tr_xxyy_xyz = pbuffer.data(idx_op_gf + 34);

    auto tr_xxyy_xzz = pbuffer.data(idx_op_gf + 35);

    auto tr_xxyy_yyy = pbuffer.data(idx_op_gf + 36);

    auto tr_xxyy_yyz = pbuffer.data(idx_op_gf + 37);

    auto tr_xxyy_yzz = pbuffer.data(idx_op_gf + 38);

    auto tr_xxyy_zzz = pbuffer.data(idx_op_gf + 39);

    auto tr_xxyz_xxx = pbuffer.data(idx_op_gf + 40);

    auto tr_xxyz_xxy = pbuffer.data(idx_op_gf + 41);

    auto tr_xxyz_xxz = pbuffer.data(idx_op_gf + 42);

    auto tr_xxyz_xyy = pbuffer.data(idx_op_gf + 43);

    auto tr_xxyz_xyz = pbuffer.data(idx_op_gf + 44);

    auto tr_xxyz_xzz = pbuffer.data(idx_op_gf + 45);

    auto tr_xxyz_yyy = pbuffer.data(idx_op_gf + 46);

    auto tr_xxyz_yyz = pbuffer.data(idx_op_gf + 47);

    auto tr_xxyz_yzz = pbuffer.data(idx_op_gf + 48);

    auto tr_xxyz_zzz = pbuffer.data(idx_op_gf + 49);

    auto tr_xxzz_xxx = pbuffer.data(idx_op_gf + 50);

    auto tr_xxzz_xxy = pbuffer.data(idx_op_gf + 51);

    auto tr_xxzz_xxz = pbuffer.data(idx_op_gf + 52);

    auto tr_xxzz_xyy = pbuffer.data(idx_op_gf + 53);

    auto tr_xxzz_xyz = pbuffer.data(idx_op_gf + 54);

    auto tr_xxzz_xzz = pbuffer.data(idx_op_gf + 55);

    auto tr_xxzz_yyy = pbuffer.data(idx_op_gf + 56);

    auto tr_xxzz_yyz = pbuffer.data(idx_op_gf + 57);

    auto tr_xxzz_yzz = pbuffer.data(idx_op_gf + 58);

    auto tr_xxzz_zzz = pbuffer.data(idx_op_gf + 59);

    auto tr_xyyy_xxx = pbuffer.data(idx_op_gf + 60);

    auto tr_xyyy_xxy = pbuffer.data(idx_op_gf + 61);

    auto tr_xyyy_xxz = pbuffer.data(idx_op_gf + 62);

    auto tr_xyyy_xyy = pbuffer.data(idx_op_gf + 63);

    auto tr_xyyy_xyz = pbuffer.data(idx_op_gf + 64);

    auto tr_xyyy_xzz = pbuffer.data(idx_op_gf + 65);

    auto tr_xyyy_yyy = pbuffer.data(idx_op_gf + 66);

    auto tr_xyyy_yyz = pbuffer.data(idx_op_gf + 67);

    auto tr_xyyy_yzz = pbuffer.data(idx_op_gf + 68);

    auto tr_xyyy_zzz = pbuffer.data(idx_op_gf + 69);

    auto tr_xyyz_xxx = pbuffer.data(idx_op_gf + 70);

    auto tr_xyyz_xxy = pbuffer.data(idx_op_gf + 71);

    auto tr_xyyz_xxz = pbuffer.data(idx_op_gf + 72);

    auto tr_xyyz_xyy = pbuffer.data(idx_op_gf + 73);

    auto tr_xyyz_xyz = pbuffer.data(idx_op_gf + 74);

    auto tr_xyyz_xzz = pbuffer.data(idx_op_gf + 75);

    auto tr_xyyz_yyy = pbuffer.data(idx_op_gf + 76);

    auto tr_xyyz_yyz = pbuffer.data(idx_op_gf + 77);

    auto tr_xyyz_yzz = pbuffer.data(idx_op_gf + 78);

    auto tr_xyyz_zzz = pbuffer.data(idx_op_gf + 79);

    auto tr_xyzz_xxx = pbuffer.data(idx_op_gf + 80);

    auto tr_xyzz_xxy = pbuffer.data(idx_op_gf + 81);

    auto tr_xyzz_xxz = pbuffer.data(idx_op_gf + 82);

    auto tr_xyzz_xyy = pbuffer.data(idx_op_gf + 83);

    auto tr_xyzz_xyz = pbuffer.data(idx_op_gf + 84);

    auto tr_xyzz_xzz = pbuffer.data(idx_op_gf + 85);

    auto tr_xyzz_yyy = pbuffer.data(idx_op_gf + 86);

    auto tr_xyzz_yyz = pbuffer.data(idx_op_gf + 87);

    auto tr_xyzz_yzz = pbuffer.data(idx_op_gf + 88);

    auto tr_xyzz_zzz = pbuffer.data(idx_op_gf + 89);

    auto tr_xzzz_xxx = pbuffer.data(idx_op_gf + 90);

    auto tr_xzzz_xxy = pbuffer.data(idx_op_gf + 91);

    auto tr_xzzz_xxz = pbuffer.data(idx_op_gf + 92);

    auto tr_xzzz_xyy = pbuffer.data(idx_op_gf + 93);

    auto tr_xzzz_xyz = pbuffer.data(idx_op_gf + 94);

    auto tr_xzzz_xzz = pbuffer.data(idx_op_gf + 95);

    auto tr_xzzz_yyy = pbuffer.data(idx_op_gf + 96);

    auto tr_xzzz_yyz = pbuffer.data(idx_op_gf + 97);

    auto tr_xzzz_yzz = pbuffer.data(idx_op_gf + 98);

    auto tr_xzzz_zzz = pbuffer.data(idx_op_gf + 99);

    auto tr_yyyy_xxx = pbuffer.data(idx_op_gf + 100);

    auto tr_yyyy_xxy = pbuffer.data(idx_op_gf + 101);

    auto tr_yyyy_xxz = pbuffer.data(idx_op_gf + 102);

    auto tr_yyyy_xyy = pbuffer.data(idx_op_gf + 103);

    auto tr_yyyy_xyz = pbuffer.data(idx_op_gf + 104);

    auto tr_yyyy_xzz = pbuffer.data(idx_op_gf + 105);

    auto tr_yyyy_yyy = pbuffer.data(idx_op_gf + 106);

    auto tr_yyyy_yyz = pbuffer.data(idx_op_gf + 107);

    auto tr_yyyy_yzz = pbuffer.data(idx_op_gf + 108);

    auto tr_yyyy_zzz = pbuffer.data(idx_op_gf + 109);

    auto tr_yyyz_xxx = pbuffer.data(idx_op_gf + 110);

    auto tr_yyyz_xxy = pbuffer.data(idx_op_gf + 111);

    auto tr_yyyz_xxz = pbuffer.data(idx_op_gf + 112);

    auto tr_yyyz_xyy = pbuffer.data(idx_op_gf + 113);

    auto tr_yyyz_xyz = pbuffer.data(idx_op_gf + 114);

    auto tr_yyyz_xzz = pbuffer.data(idx_op_gf + 115);

    auto tr_yyyz_yyy = pbuffer.data(idx_op_gf + 116);

    auto tr_yyyz_yyz = pbuffer.data(idx_op_gf + 117);

    auto tr_yyyz_yzz = pbuffer.data(idx_op_gf + 118);

    auto tr_yyyz_zzz = pbuffer.data(idx_op_gf + 119);

    auto tr_yyzz_xxx = pbuffer.data(idx_op_gf + 120);

    auto tr_yyzz_xxy = pbuffer.data(idx_op_gf + 121);

    auto tr_yyzz_xxz = pbuffer.data(idx_op_gf + 122);

    auto tr_yyzz_xyy = pbuffer.data(idx_op_gf + 123);

    auto tr_yyzz_xyz = pbuffer.data(idx_op_gf + 124);

    auto tr_yyzz_xzz = pbuffer.data(idx_op_gf + 125);

    auto tr_yyzz_yyy = pbuffer.data(idx_op_gf + 126);

    auto tr_yyzz_yyz = pbuffer.data(idx_op_gf + 127);

    auto tr_yyzz_yzz = pbuffer.data(idx_op_gf + 128);

    auto tr_yyzz_zzz = pbuffer.data(idx_op_gf + 129);

    auto tr_yzzz_xxx = pbuffer.data(idx_op_gf + 130);

    auto tr_yzzz_xxy = pbuffer.data(idx_op_gf + 131);

    auto tr_yzzz_xxz = pbuffer.data(idx_op_gf + 132);

    auto tr_yzzz_xyy = pbuffer.data(idx_op_gf + 133);

    auto tr_yzzz_xyz = pbuffer.data(idx_op_gf + 134);

    auto tr_yzzz_xzz = pbuffer.data(idx_op_gf + 135);

    auto tr_yzzz_yyy = pbuffer.data(idx_op_gf + 136);

    auto tr_yzzz_yyz = pbuffer.data(idx_op_gf + 137);

    auto tr_yzzz_yzz = pbuffer.data(idx_op_gf + 138);

    auto tr_yzzz_zzz = pbuffer.data(idx_op_gf + 139);

    auto tr_zzzz_xxx = pbuffer.data(idx_op_gf + 140);

    auto tr_zzzz_xxy = pbuffer.data(idx_op_gf + 141);

    auto tr_zzzz_xxz = pbuffer.data(idx_op_gf + 142);

    auto tr_zzzz_xyy = pbuffer.data(idx_op_gf + 143);

    auto tr_zzzz_xyz = pbuffer.data(idx_op_gf + 144);

    auto tr_zzzz_xzz = pbuffer.data(idx_op_gf + 145);

    auto tr_zzzz_yyy = pbuffer.data(idx_op_gf + 146);

    auto tr_zzzz_yyz = pbuffer.data(idx_op_gf + 147);

    auto tr_zzzz_yzz = pbuffer.data(idx_op_gf + 148);

    auto tr_zzzz_zzz = pbuffer.data(idx_op_gf + 149);

    // Set up components of auxiliary buffer : GH

    auto tr_xxxx_xxxxx = pbuffer.data(idx_op_gh);

    auto tr_xxxx_xxxxy = pbuffer.data(idx_op_gh + 1);

    auto tr_xxxx_xxxxz = pbuffer.data(idx_op_gh + 2);

    auto tr_xxxx_xxxyy = pbuffer.data(idx_op_gh + 3);

    auto tr_xxxx_xxxyz = pbuffer.data(idx_op_gh + 4);

    auto tr_xxxx_xxxzz = pbuffer.data(idx_op_gh + 5);

    auto tr_xxxx_xxyyy = pbuffer.data(idx_op_gh + 6);

    auto tr_xxxx_xxyyz = pbuffer.data(idx_op_gh + 7);

    auto tr_xxxx_xxyzz = pbuffer.data(idx_op_gh + 8);

    auto tr_xxxx_xxzzz = pbuffer.data(idx_op_gh + 9);

    auto tr_xxxx_xyyyy = pbuffer.data(idx_op_gh + 10);

    auto tr_xxxx_xyyyz = pbuffer.data(idx_op_gh + 11);

    auto tr_xxxx_xyyzz = pbuffer.data(idx_op_gh + 12);

    auto tr_xxxx_xyzzz = pbuffer.data(idx_op_gh + 13);

    auto tr_xxxx_xzzzz = pbuffer.data(idx_op_gh + 14);

    auto tr_xxxx_yyyyy = pbuffer.data(idx_op_gh + 15);

    auto tr_xxxx_yyyyz = pbuffer.data(idx_op_gh + 16);

    auto tr_xxxx_yyyzz = pbuffer.data(idx_op_gh + 17);

    auto tr_xxxx_yyzzz = pbuffer.data(idx_op_gh + 18);

    auto tr_xxxx_yzzzz = pbuffer.data(idx_op_gh + 19);

    auto tr_xxxx_zzzzz = pbuffer.data(idx_op_gh + 20);

    auto tr_xxxy_xxxxx = pbuffer.data(idx_op_gh + 21);

    auto tr_xxxy_xxxxy = pbuffer.data(idx_op_gh + 22);

    auto tr_xxxy_xxxxz = pbuffer.data(idx_op_gh + 23);

    auto tr_xxxy_xxxyy = pbuffer.data(idx_op_gh + 24);

    auto tr_xxxy_xxxyz = pbuffer.data(idx_op_gh + 25);

    auto tr_xxxy_xxxzz = pbuffer.data(idx_op_gh + 26);

    auto tr_xxxy_xxyyy = pbuffer.data(idx_op_gh + 27);

    auto tr_xxxy_xxyyz = pbuffer.data(idx_op_gh + 28);

    auto tr_xxxy_xxyzz = pbuffer.data(idx_op_gh + 29);

    auto tr_xxxy_xxzzz = pbuffer.data(idx_op_gh + 30);

    auto tr_xxxy_xyyyy = pbuffer.data(idx_op_gh + 31);

    auto tr_xxxy_xyyyz = pbuffer.data(idx_op_gh + 32);

    auto tr_xxxy_xyyzz = pbuffer.data(idx_op_gh + 33);

    auto tr_xxxy_xyzzz = pbuffer.data(idx_op_gh + 34);

    auto tr_xxxy_xzzzz = pbuffer.data(idx_op_gh + 35);

    auto tr_xxxy_yyyyy = pbuffer.data(idx_op_gh + 36);

    auto tr_xxxy_yyyyz = pbuffer.data(idx_op_gh + 37);

    auto tr_xxxy_yyyzz = pbuffer.data(idx_op_gh + 38);

    auto tr_xxxy_yyzzz = pbuffer.data(idx_op_gh + 39);

    auto tr_xxxy_yzzzz = pbuffer.data(idx_op_gh + 40);

    auto tr_xxxy_zzzzz = pbuffer.data(idx_op_gh + 41);

    auto tr_xxxz_xxxxx = pbuffer.data(idx_op_gh + 42);

    auto tr_xxxz_xxxxy = pbuffer.data(idx_op_gh + 43);

    auto tr_xxxz_xxxxz = pbuffer.data(idx_op_gh + 44);

    auto tr_xxxz_xxxyy = pbuffer.data(idx_op_gh + 45);

    auto tr_xxxz_xxxyz = pbuffer.data(idx_op_gh + 46);

    auto tr_xxxz_xxxzz = pbuffer.data(idx_op_gh + 47);

    auto tr_xxxz_xxyyy = pbuffer.data(idx_op_gh + 48);

    auto tr_xxxz_xxyyz = pbuffer.data(idx_op_gh + 49);

    auto tr_xxxz_xxyzz = pbuffer.data(idx_op_gh + 50);

    auto tr_xxxz_xxzzz = pbuffer.data(idx_op_gh + 51);

    auto tr_xxxz_xyyyy = pbuffer.data(idx_op_gh + 52);

    auto tr_xxxz_xyyyz = pbuffer.data(idx_op_gh + 53);

    auto tr_xxxz_xyyzz = pbuffer.data(idx_op_gh + 54);

    auto tr_xxxz_xyzzz = pbuffer.data(idx_op_gh + 55);

    auto tr_xxxz_xzzzz = pbuffer.data(idx_op_gh + 56);

    auto tr_xxxz_yyyyy = pbuffer.data(idx_op_gh + 57);

    auto tr_xxxz_yyyyz = pbuffer.data(idx_op_gh + 58);

    auto tr_xxxz_yyyzz = pbuffer.data(idx_op_gh + 59);

    auto tr_xxxz_yyzzz = pbuffer.data(idx_op_gh + 60);

    auto tr_xxxz_yzzzz = pbuffer.data(idx_op_gh + 61);

    auto tr_xxxz_zzzzz = pbuffer.data(idx_op_gh + 62);

    auto tr_xxyy_xxxxx = pbuffer.data(idx_op_gh + 63);

    auto tr_xxyy_xxxxy = pbuffer.data(idx_op_gh + 64);

    auto tr_xxyy_xxxxz = pbuffer.data(idx_op_gh + 65);

    auto tr_xxyy_xxxyy = pbuffer.data(idx_op_gh + 66);

    auto tr_xxyy_xxxyz = pbuffer.data(idx_op_gh + 67);

    auto tr_xxyy_xxxzz = pbuffer.data(idx_op_gh + 68);

    auto tr_xxyy_xxyyy = pbuffer.data(idx_op_gh + 69);

    auto tr_xxyy_xxyyz = pbuffer.data(idx_op_gh + 70);

    auto tr_xxyy_xxyzz = pbuffer.data(idx_op_gh + 71);

    auto tr_xxyy_xxzzz = pbuffer.data(idx_op_gh + 72);

    auto tr_xxyy_xyyyy = pbuffer.data(idx_op_gh + 73);

    auto tr_xxyy_xyyyz = pbuffer.data(idx_op_gh + 74);

    auto tr_xxyy_xyyzz = pbuffer.data(idx_op_gh + 75);

    auto tr_xxyy_xyzzz = pbuffer.data(idx_op_gh + 76);

    auto tr_xxyy_xzzzz = pbuffer.data(idx_op_gh + 77);

    auto tr_xxyy_yyyyy = pbuffer.data(idx_op_gh + 78);

    auto tr_xxyy_yyyyz = pbuffer.data(idx_op_gh + 79);

    auto tr_xxyy_yyyzz = pbuffer.data(idx_op_gh + 80);

    auto tr_xxyy_yyzzz = pbuffer.data(idx_op_gh + 81);

    auto tr_xxyy_yzzzz = pbuffer.data(idx_op_gh + 82);

    auto tr_xxyy_zzzzz = pbuffer.data(idx_op_gh + 83);

    auto tr_xxyz_xxxxx = pbuffer.data(idx_op_gh + 84);

    auto tr_xxyz_xxxxy = pbuffer.data(idx_op_gh + 85);

    auto tr_xxyz_xxxxz = pbuffer.data(idx_op_gh + 86);

    auto tr_xxyz_xxxyy = pbuffer.data(idx_op_gh + 87);

    auto tr_xxyz_xxxyz = pbuffer.data(idx_op_gh + 88);

    auto tr_xxyz_xxxzz = pbuffer.data(idx_op_gh + 89);

    auto tr_xxyz_xxyyy = pbuffer.data(idx_op_gh + 90);

    auto tr_xxyz_xxyyz = pbuffer.data(idx_op_gh + 91);

    auto tr_xxyz_xxyzz = pbuffer.data(idx_op_gh + 92);

    auto tr_xxyz_xxzzz = pbuffer.data(idx_op_gh + 93);

    auto tr_xxyz_xyyyy = pbuffer.data(idx_op_gh + 94);

    auto tr_xxyz_xyyyz = pbuffer.data(idx_op_gh + 95);

    auto tr_xxyz_xyyzz = pbuffer.data(idx_op_gh + 96);

    auto tr_xxyz_xyzzz = pbuffer.data(idx_op_gh + 97);

    auto tr_xxyz_xzzzz = pbuffer.data(idx_op_gh + 98);

    auto tr_xxyz_yyyyy = pbuffer.data(idx_op_gh + 99);

    auto tr_xxyz_yyyyz = pbuffer.data(idx_op_gh + 100);

    auto tr_xxyz_yyyzz = pbuffer.data(idx_op_gh + 101);

    auto tr_xxyz_yyzzz = pbuffer.data(idx_op_gh + 102);

    auto tr_xxyz_yzzzz = pbuffer.data(idx_op_gh + 103);

    auto tr_xxyz_zzzzz = pbuffer.data(idx_op_gh + 104);

    auto tr_xxzz_xxxxx = pbuffer.data(idx_op_gh + 105);

    auto tr_xxzz_xxxxy = pbuffer.data(idx_op_gh + 106);

    auto tr_xxzz_xxxxz = pbuffer.data(idx_op_gh + 107);

    auto tr_xxzz_xxxyy = pbuffer.data(idx_op_gh + 108);

    auto tr_xxzz_xxxyz = pbuffer.data(idx_op_gh + 109);

    auto tr_xxzz_xxxzz = pbuffer.data(idx_op_gh + 110);

    auto tr_xxzz_xxyyy = pbuffer.data(idx_op_gh + 111);

    auto tr_xxzz_xxyyz = pbuffer.data(idx_op_gh + 112);

    auto tr_xxzz_xxyzz = pbuffer.data(idx_op_gh + 113);

    auto tr_xxzz_xxzzz = pbuffer.data(idx_op_gh + 114);

    auto tr_xxzz_xyyyy = pbuffer.data(idx_op_gh + 115);

    auto tr_xxzz_xyyyz = pbuffer.data(idx_op_gh + 116);

    auto tr_xxzz_xyyzz = pbuffer.data(idx_op_gh + 117);

    auto tr_xxzz_xyzzz = pbuffer.data(idx_op_gh + 118);

    auto tr_xxzz_xzzzz = pbuffer.data(idx_op_gh + 119);

    auto tr_xxzz_yyyyy = pbuffer.data(idx_op_gh + 120);

    auto tr_xxzz_yyyyz = pbuffer.data(idx_op_gh + 121);

    auto tr_xxzz_yyyzz = pbuffer.data(idx_op_gh + 122);

    auto tr_xxzz_yyzzz = pbuffer.data(idx_op_gh + 123);

    auto tr_xxzz_yzzzz = pbuffer.data(idx_op_gh + 124);

    auto tr_xxzz_zzzzz = pbuffer.data(idx_op_gh + 125);

    auto tr_xyyy_xxxxx = pbuffer.data(idx_op_gh + 126);

    auto tr_xyyy_xxxxy = pbuffer.data(idx_op_gh + 127);

    auto tr_xyyy_xxxxz = pbuffer.data(idx_op_gh + 128);

    auto tr_xyyy_xxxyy = pbuffer.data(idx_op_gh + 129);

    auto tr_xyyy_xxxyz = pbuffer.data(idx_op_gh + 130);

    auto tr_xyyy_xxxzz = pbuffer.data(idx_op_gh + 131);

    auto tr_xyyy_xxyyy = pbuffer.data(idx_op_gh + 132);

    auto tr_xyyy_xxyyz = pbuffer.data(idx_op_gh + 133);

    auto tr_xyyy_xxyzz = pbuffer.data(idx_op_gh + 134);

    auto tr_xyyy_xxzzz = pbuffer.data(idx_op_gh + 135);

    auto tr_xyyy_xyyyy = pbuffer.data(idx_op_gh + 136);

    auto tr_xyyy_xyyyz = pbuffer.data(idx_op_gh + 137);

    auto tr_xyyy_xyyzz = pbuffer.data(idx_op_gh + 138);

    auto tr_xyyy_xyzzz = pbuffer.data(idx_op_gh + 139);

    auto tr_xyyy_xzzzz = pbuffer.data(idx_op_gh + 140);

    auto tr_xyyy_yyyyy = pbuffer.data(idx_op_gh + 141);

    auto tr_xyyy_yyyyz = pbuffer.data(idx_op_gh + 142);

    auto tr_xyyy_yyyzz = pbuffer.data(idx_op_gh + 143);

    auto tr_xyyy_yyzzz = pbuffer.data(idx_op_gh + 144);

    auto tr_xyyy_yzzzz = pbuffer.data(idx_op_gh + 145);

    auto tr_xyyy_zzzzz = pbuffer.data(idx_op_gh + 146);

    auto tr_xyyz_xxxxx = pbuffer.data(idx_op_gh + 147);

    auto tr_xyyz_xxxxy = pbuffer.data(idx_op_gh + 148);

    auto tr_xyyz_xxxxz = pbuffer.data(idx_op_gh + 149);

    auto tr_xyyz_xxxyy = pbuffer.data(idx_op_gh + 150);

    auto tr_xyyz_xxxyz = pbuffer.data(idx_op_gh + 151);

    auto tr_xyyz_xxxzz = pbuffer.data(idx_op_gh + 152);

    auto tr_xyyz_xxyyy = pbuffer.data(idx_op_gh + 153);

    auto tr_xyyz_xxyyz = pbuffer.data(idx_op_gh + 154);

    auto tr_xyyz_xxyzz = pbuffer.data(idx_op_gh + 155);

    auto tr_xyyz_xxzzz = pbuffer.data(idx_op_gh + 156);

    auto tr_xyyz_xyyyy = pbuffer.data(idx_op_gh + 157);

    auto tr_xyyz_xyyyz = pbuffer.data(idx_op_gh + 158);

    auto tr_xyyz_xyyzz = pbuffer.data(idx_op_gh + 159);

    auto tr_xyyz_xyzzz = pbuffer.data(idx_op_gh + 160);

    auto tr_xyyz_xzzzz = pbuffer.data(idx_op_gh + 161);

    auto tr_xyyz_yyyyy = pbuffer.data(idx_op_gh + 162);

    auto tr_xyyz_yyyyz = pbuffer.data(idx_op_gh + 163);

    auto tr_xyyz_yyyzz = pbuffer.data(idx_op_gh + 164);

    auto tr_xyyz_yyzzz = pbuffer.data(idx_op_gh + 165);

    auto tr_xyyz_yzzzz = pbuffer.data(idx_op_gh + 166);

    auto tr_xyyz_zzzzz = pbuffer.data(idx_op_gh + 167);

    auto tr_xyzz_xxxxx = pbuffer.data(idx_op_gh + 168);

    auto tr_xyzz_xxxxy = pbuffer.data(idx_op_gh + 169);

    auto tr_xyzz_xxxxz = pbuffer.data(idx_op_gh + 170);

    auto tr_xyzz_xxxyy = pbuffer.data(idx_op_gh + 171);

    auto tr_xyzz_xxxyz = pbuffer.data(idx_op_gh + 172);

    auto tr_xyzz_xxxzz = pbuffer.data(idx_op_gh + 173);

    auto tr_xyzz_xxyyy = pbuffer.data(idx_op_gh + 174);

    auto tr_xyzz_xxyyz = pbuffer.data(idx_op_gh + 175);

    auto tr_xyzz_xxyzz = pbuffer.data(idx_op_gh + 176);

    auto tr_xyzz_xxzzz = pbuffer.data(idx_op_gh + 177);

    auto tr_xyzz_xyyyy = pbuffer.data(idx_op_gh + 178);

    auto tr_xyzz_xyyyz = pbuffer.data(idx_op_gh + 179);

    auto tr_xyzz_xyyzz = pbuffer.data(idx_op_gh + 180);

    auto tr_xyzz_xyzzz = pbuffer.data(idx_op_gh + 181);

    auto tr_xyzz_xzzzz = pbuffer.data(idx_op_gh + 182);

    auto tr_xyzz_yyyyy = pbuffer.data(idx_op_gh + 183);

    auto tr_xyzz_yyyyz = pbuffer.data(idx_op_gh + 184);

    auto tr_xyzz_yyyzz = pbuffer.data(idx_op_gh + 185);

    auto tr_xyzz_yyzzz = pbuffer.data(idx_op_gh + 186);

    auto tr_xyzz_yzzzz = pbuffer.data(idx_op_gh + 187);

    auto tr_xyzz_zzzzz = pbuffer.data(idx_op_gh + 188);

    auto tr_xzzz_xxxxx = pbuffer.data(idx_op_gh + 189);

    auto tr_xzzz_xxxxy = pbuffer.data(idx_op_gh + 190);

    auto tr_xzzz_xxxxz = pbuffer.data(idx_op_gh + 191);

    auto tr_xzzz_xxxyy = pbuffer.data(idx_op_gh + 192);

    auto tr_xzzz_xxxyz = pbuffer.data(idx_op_gh + 193);

    auto tr_xzzz_xxxzz = pbuffer.data(idx_op_gh + 194);

    auto tr_xzzz_xxyyy = pbuffer.data(idx_op_gh + 195);

    auto tr_xzzz_xxyyz = pbuffer.data(idx_op_gh + 196);

    auto tr_xzzz_xxyzz = pbuffer.data(idx_op_gh + 197);

    auto tr_xzzz_xxzzz = pbuffer.data(idx_op_gh + 198);

    auto tr_xzzz_xyyyy = pbuffer.data(idx_op_gh + 199);

    auto tr_xzzz_xyyyz = pbuffer.data(idx_op_gh + 200);

    auto tr_xzzz_xyyzz = pbuffer.data(idx_op_gh + 201);

    auto tr_xzzz_xyzzz = pbuffer.data(idx_op_gh + 202);

    auto tr_xzzz_xzzzz = pbuffer.data(idx_op_gh + 203);

    auto tr_xzzz_yyyyy = pbuffer.data(idx_op_gh + 204);

    auto tr_xzzz_yyyyz = pbuffer.data(idx_op_gh + 205);

    auto tr_xzzz_yyyzz = pbuffer.data(idx_op_gh + 206);

    auto tr_xzzz_yyzzz = pbuffer.data(idx_op_gh + 207);

    auto tr_xzzz_yzzzz = pbuffer.data(idx_op_gh + 208);

    auto tr_xzzz_zzzzz = pbuffer.data(idx_op_gh + 209);

    auto tr_yyyy_xxxxx = pbuffer.data(idx_op_gh + 210);

    auto tr_yyyy_xxxxy = pbuffer.data(idx_op_gh + 211);

    auto tr_yyyy_xxxxz = pbuffer.data(idx_op_gh + 212);

    auto tr_yyyy_xxxyy = pbuffer.data(idx_op_gh + 213);

    auto tr_yyyy_xxxyz = pbuffer.data(idx_op_gh + 214);

    auto tr_yyyy_xxxzz = pbuffer.data(idx_op_gh + 215);

    auto tr_yyyy_xxyyy = pbuffer.data(idx_op_gh + 216);

    auto tr_yyyy_xxyyz = pbuffer.data(idx_op_gh + 217);

    auto tr_yyyy_xxyzz = pbuffer.data(idx_op_gh + 218);

    auto tr_yyyy_xxzzz = pbuffer.data(idx_op_gh + 219);

    auto tr_yyyy_xyyyy = pbuffer.data(idx_op_gh + 220);

    auto tr_yyyy_xyyyz = pbuffer.data(idx_op_gh + 221);

    auto tr_yyyy_xyyzz = pbuffer.data(idx_op_gh + 222);

    auto tr_yyyy_xyzzz = pbuffer.data(idx_op_gh + 223);

    auto tr_yyyy_xzzzz = pbuffer.data(idx_op_gh + 224);

    auto tr_yyyy_yyyyy = pbuffer.data(idx_op_gh + 225);

    auto tr_yyyy_yyyyz = pbuffer.data(idx_op_gh + 226);

    auto tr_yyyy_yyyzz = pbuffer.data(idx_op_gh + 227);

    auto tr_yyyy_yyzzz = pbuffer.data(idx_op_gh + 228);

    auto tr_yyyy_yzzzz = pbuffer.data(idx_op_gh + 229);

    auto tr_yyyy_zzzzz = pbuffer.data(idx_op_gh + 230);

    auto tr_yyyz_xxxxx = pbuffer.data(idx_op_gh + 231);

    auto tr_yyyz_xxxxy = pbuffer.data(idx_op_gh + 232);

    auto tr_yyyz_xxxxz = pbuffer.data(idx_op_gh + 233);

    auto tr_yyyz_xxxyy = pbuffer.data(idx_op_gh + 234);

    auto tr_yyyz_xxxyz = pbuffer.data(idx_op_gh + 235);

    auto tr_yyyz_xxxzz = pbuffer.data(idx_op_gh + 236);

    auto tr_yyyz_xxyyy = pbuffer.data(idx_op_gh + 237);

    auto tr_yyyz_xxyyz = pbuffer.data(idx_op_gh + 238);

    auto tr_yyyz_xxyzz = pbuffer.data(idx_op_gh + 239);

    auto tr_yyyz_xxzzz = pbuffer.data(idx_op_gh + 240);

    auto tr_yyyz_xyyyy = pbuffer.data(idx_op_gh + 241);

    auto tr_yyyz_xyyyz = pbuffer.data(idx_op_gh + 242);

    auto tr_yyyz_xyyzz = pbuffer.data(idx_op_gh + 243);

    auto tr_yyyz_xyzzz = pbuffer.data(idx_op_gh + 244);

    auto tr_yyyz_xzzzz = pbuffer.data(idx_op_gh + 245);

    auto tr_yyyz_yyyyy = pbuffer.data(idx_op_gh + 246);

    auto tr_yyyz_yyyyz = pbuffer.data(idx_op_gh + 247);

    auto tr_yyyz_yyyzz = pbuffer.data(idx_op_gh + 248);

    auto tr_yyyz_yyzzz = pbuffer.data(idx_op_gh + 249);

    auto tr_yyyz_yzzzz = pbuffer.data(idx_op_gh + 250);

    auto tr_yyyz_zzzzz = pbuffer.data(idx_op_gh + 251);

    auto tr_yyzz_xxxxx = pbuffer.data(idx_op_gh + 252);

    auto tr_yyzz_xxxxy = pbuffer.data(idx_op_gh + 253);

    auto tr_yyzz_xxxxz = pbuffer.data(idx_op_gh + 254);

    auto tr_yyzz_xxxyy = pbuffer.data(idx_op_gh + 255);

    auto tr_yyzz_xxxyz = pbuffer.data(idx_op_gh + 256);

    auto tr_yyzz_xxxzz = pbuffer.data(idx_op_gh + 257);

    auto tr_yyzz_xxyyy = pbuffer.data(idx_op_gh + 258);

    auto tr_yyzz_xxyyz = pbuffer.data(idx_op_gh + 259);

    auto tr_yyzz_xxyzz = pbuffer.data(idx_op_gh + 260);

    auto tr_yyzz_xxzzz = pbuffer.data(idx_op_gh + 261);

    auto tr_yyzz_xyyyy = pbuffer.data(idx_op_gh + 262);

    auto tr_yyzz_xyyyz = pbuffer.data(idx_op_gh + 263);

    auto tr_yyzz_xyyzz = pbuffer.data(idx_op_gh + 264);

    auto tr_yyzz_xyzzz = pbuffer.data(idx_op_gh + 265);

    auto tr_yyzz_xzzzz = pbuffer.data(idx_op_gh + 266);

    auto tr_yyzz_yyyyy = pbuffer.data(idx_op_gh + 267);

    auto tr_yyzz_yyyyz = pbuffer.data(idx_op_gh + 268);

    auto tr_yyzz_yyyzz = pbuffer.data(idx_op_gh + 269);

    auto tr_yyzz_yyzzz = pbuffer.data(idx_op_gh + 270);

    auto tr_yyzz_yzzzz = pbuffer.data(idx_op_gh + 271);

    auto tr_yyzz_zzzzz = pbuffer.data(idx_op_gh + 272);

    auto tr_yzzz_xxxxx = pbuffer.data(idx_op_gh + 273);

    auto tr_yzzz_xxxxy = pbuffer.data(idx_op_gh + 274);

    auto tr_yzzz_xxxxz = pbuffer.data(idx_op_gh + 275);

    auto tr_yzzz_xxxyy = pbuffer.data(idx_op_gh + 276);

    auto tr_yzzz_xxxyz = pbuffer.data(idx_op_gh + 277);

    auto tr_yzzz_xxxzz = pbuffer.data(idx_op_gh + 278);

    auto tr_yzzz_xxyyy = pbuffer.data(idx_op_gh + 279);

    auto tr_yzzz_xxyyz = pbuffer.data(idx_op_gh + 280);

    auto tr_yzzz_xxyzz = pbuffer.data(idx_op_gh + 281);

    auto tr_yzzz_xxzzz = pbuffer.data(idx_op_gh + 282);

    auto tr_yzzz_xyyyy = pbuffer.data(idx_op_gh + 283);

    auto tr_yzzz_xyyyz = pbuffer.data(idx_op_gh + 284);

    auto tr_yzzz_xyyzz = pbuffer.data(idx_op_gh + 285);

    auto tr_yzzz_xyzzz = pbuffer.data(idx_op_gh + 286);

    auto tr_yzzz_xzzzz = pbuffer.data(idx_op_gh + 287);

    auto tr_yzzz_yyyyy = pbuffer.data(idx_op_gh + 288);

    auto tr_yzzz_yyyyz = pbuffer.data(idx_op_gh + 289);

    auto tr_yzzz_yyyzz = pbuffer.data(idx_op_gh + 290);

    auto tr_yzzz_yyzzz = pbuffer.data(idx_op_gh + 291);

    auto tr_yzzz_yzzzz = pbuffer.data(idx_op_gh + 292);

    auto tr_yzzz_zzzzz = pbuffer.data(idx_op_gh + 293);

    auto tr_zzzz_xxxxx = pbuffer.data(idx_op_gh + 294);

    auto tr_zzzz_xxxxy = pbuffer.data(idx_op_gh + 295);

    auto tr_zzzz_xxxxz = pbuffer.data(idx_op_gh + 296);

    auto tr_zzzz_xxxyy = pbuffer.data(idx_op_gh + 297);

    auto tr_zzzz_xxxyz = pbuffer.data(idx_op_gh + 298);

    auto tr_zzzz_xxxzz = pbuffer.data(idx_op_gh + 299);

    auto tr_zzzz_xxyyy = pbuffer.data(idx_op_gh + 300);

    auto tr_zzzz_xxyyz = pbuffer.data(idx_op_gh + 301);

    auto tr_zzzz_xxyzz = pbuffer.data(idx_op_gh + 302);

    auto tr_zzzz_xxzzz = pbuffer.data(idx_op_gh + 303);

    auto tr_zzzz_xyyyy = pbuffer.data(idx_op_gh + 304);

    auto tr_zzzz_xyyyz = pbuffer.data(idx_op_gh + 305);

    auto tr_zzzz_xyyzz = pbuffer.data(idx_op_gh + 306);

    auto tr_zzzz_xyzzz = pbuffer.data(idx_op_gh + 307);

    auto tr_zzzz_xzzzz = pbuffer.data(idx_op_gh + 308);

    auto tr_zzzz_yyyyy = pbuffer.data(idx_op_gh + 309);

    auto tr_zzzz_yyyyz = pbuffer.data(idx_op_gh + 310);

    auto tr_zzzz_yyyzz = pbuffer.data(idx_op_gh + 311);

    auto tr_zzzz_yyzzz = pbuffer.data(idx_op_gh + 312);

    auto tr_zzzz_yzzzz = pbuffer.data(idx_op_gh + 313);

    auto tr_zzzz_zzzzz = pbuffer.data(idx_op_gh + 314);

    // Set up components of auxiliary buffer : HG

    auto tr_xxxxx_xxxx = pbuffer.data(idx_op_hg);

    auto tr_xxxxx_xxxy = pbuffer.data(idx_op_hg + 1);

    auto tr_xxxxx_xxxz = pbuffer.data(idx_op_hg + 2);

    auto tr_xxxxx_xxyy = pbuffer.data(idx_op_hg + 3);

    auto tr_xxxxx_xxyz = pbuffer.data(idx_op_hg + 4);

    auto tr_xxxxx_xxzz = pbuffer.data(idx_op_hg + 5);

    auto tr_xxxxx_xyyy = pbuffer.data(idx_op_hg + 6);

    auto tr_xxxxx_xyyz = pbuffer.data(idx_op_hg + 7);

    auto tr_xxxxx_xyzz = pbuffer.data(idx_op_hg + 8);

    auto tr_xxxxx_xzzz = pbuffer.data(idx_op_hg + 9);

    auto tr_xxxxx_yyyy = pbuffer.data(idx_op_hg + 10);

    auto tr_xxxxx_yyyz = pbuffer.data(idx_op_hg + 11);

    auto tr_xxxxx_yyzz = pbuffer.data(idx_op_hg + 12);

    auto tr_xxxxx_yzzz = pbuffer.data(idx_op_hg + 13);

    auto tr_xxxxx_zzzz = pbuffer.data(idx_op_hg + 14);

    auto tr_xxxxy_xxxx = pbuffer.data(idx_op_hg + 15);

    auto tr_xxxxy_xxxy = pbuffer.data(idx_op_hg + 16);

    auto tr_xxxxy_xxxz = pbuffer.data(idx_op_hg + 17);

    auto tr_xxxxy_xxyy = pbuffer.data(idx_op_hg + 18);

    auto tr_xxxxy_xxyz = pbuffer.data(idx_op_hg + 19);

    auto tr_xxxxy_xxzz = pbuffer.data(idx_op_hg + 20);

    auto tr_xxxxy_xyyy = pbuffer.data(idx_op_hg + 21);

    auto tr_xxxxy_xyyz = pbuffer.data(idx_op_hg + 22);

    auto tr_xxxxy_xyzz = pbuffer.data(idx_op_hg + 23);

    auto tr_xxxxy_xzzz = pbuffer.data(idx_op_hg + 24);

    auto tr_xxxxy_yyyy = pbuffer.data(idx_op_hg + 25);

    auto tr_xxxxy_yyyz = pbuffer.data(idx_op_hg + 26);

    auto tr_xxxxy_yyzz = pbuffer.data(idx_op_hg + 27);

    auto tr_xxxxy_yzzz = pbuffer.data(idx_op_hg + 28);

    auto tr_xxxxy_zzzz = pbuffer.data(idx_op_hg + 29);

    auto tr_xxxxz_xxxx = pbuffer.data(idx_op_hg + 30);

    auto tr_xxxxz_xxxy = pbuffer.data(idx_op_hg + 31);

    auto tr_xxxxz_xxxz = pbuffer.data(idx_op_hg + 32);

    auto tr_xxxxz_xxyy = pbuffer.data(idx_op_hg + 33);

    auto tr_xxxxz_xxyz = pbuffer.data(idx_op_hg + 34);

    auto tr_xxxxz_xxzz = pbuffer.data(idx_op_hg + 35);

    auto tr_xxxxz_xyyy = pbuffer.data(idx_op_hg + 36);

    auto tr_xxxxz_xyyz = pbuffer.data(idx_op_hg + 37);

    auto tr_xxxxz_xyzz = pbuffer.data(idx_op_hg + 38);

    auto tr_xxxxz_xzzz = pbuffer.data(idx_op_hg + 39);

    auto tr_xxxxz_yyyy = pbuffer.data(idx_op_hg + 40);

    auto tr_xxxxz_yyyz = pbuffer.data(idx_op_hg + 41);

    auto tr_xxxxz_yyzz = pbuffer.data(idx_op_hg + 42);

    auto tr_xxxxz_yzzz = pbuffer.data(idx_op_hg + 43);

    auto tr_xxxxz_zzzz = pbuffer.data(idx_op_hg + 44);

    auto tr_xxxyy_xxxx = pbuffer.data(idx_op_hg + 45);

    auto tr_xxxyy_xxxy = pbuffer.data(idx_op_hg + 46);

    auto tr_xxxyy_xxxz = pbuffer.data(idx_op_hg + 47);

    auto tr_xxxyy_xxyy = pbuffer.data(idx_op_hg + 48);

    auto tr_xxxyy_xxyz = pbuffer.data(idx_op_hg + 49);

    auto tr_xxxyy_xxzz = pbuffer.data(idx_op_hg + 50);

    auto tr_xxxyy_xyyy = pbuffer.data(idx_op_hg + 51);

    auto tr_xxxyy_xyyz = pbuffer.data(idx_op_hg + 52);

    auto tr_xxxyy_xyzz = pbuffer.data(idx_op_hg + 53);

    auto tr_xxxyy_xzzz = pbuffer.data(idx_op_hg + 54);

    auto tr_xxxyy_yyyy = pbuffer.data(idx_op_hg + 55);

    auto tr_xxxyy_yyyz = pbuffer.data(idx_op_hg + 56);

    auto tr_xxxyy_yyzz = pbuffer.data(idx_op_hg + 57);

    auto tr_xxxyy_yzzz = pbuffer.data(idx_op_hg + 58);

    auto tr_xxxyy_zzzz = pbuffer.data(idx_op_hg + 59);

    auto tr_xxxyz_xxxx = pbuffer.data(idx_op_hg + 60);

    auto tr_xxxyz_xxxy = pbuffer.data(idx_op_hg + 61);

    auto tr_xxxyz_xxxz = pbuffer.data(idx_op_hg + 62);

    auto tr_xxxyz_xxyy = pbuffer.data(idx_op_hg + 63);

    auto tr_xxxyz_xxyz = pbuffer.data(idx_op_hg + 64);

    auto tr_xxxyz_xxzz = pbuffer.data(idx_op_hg + 65);

    auto tr_xxxyz_xyyy = pbuffer.data(idx_op_hg + 66);

    auto tr_xxxyz_xyyz = pbuffer.data(idx_op_hg + 67);

    auto tr_xxxyz_xyzz = pbuffer.data(idx_op_hg + 68);

    auto tr_xxxyz_xzzz = pbuffer.data(idx_op_hg + 69);

    auto tr_xxxyz_yyyy = pbuffer.data(idx_op_hg + 70);

    auto tr_xxxyz_yyyz = pbuffer.data(idx_op_hg + 71);

    auto tr_xxxyz_yyzz = pbuffer.data(idx_op_hg + 72);

    auto tr_xxxyz_yzzz = pbuffer.data(idx_op_hg + 73);

    auto tr_xxxyz_zzzz = pbuffer.data(idx_op_hg + 74);

    auto tr_xxxzz_xxxx = pbuffer.data(idx_op_hg + 75);

    auto tr_xxxzz_xxxy = pbuffer.data(idx_op_hg + 76);

    auto tr_xxxzz_xxxz = pbuffer.data(idx_op_hg + 77);

    auto tr_xxxzz_xxyy = pbuffer.data(idx_op_hg + 78);

    auto tr_xxxzz_xxyz = pbuffer.data(idx_op_hg + 79);

    auto tr_xxxzz_xxzz = pbuffer.data(idx_op_hg + 80);

    auto tr_xxxzz_xyyy = pbuffer.data(idx_op_hg + 81);

    auto tr_xxxzz_xyyz = pbuffer.data(idx_op_hg + 82);

    auto tr_xxxzz_xyzz = pbuffer.data(idx_op_hg + 83);

    auto tr_xxxzz_xzzz = pbuffer.data(idx_op_hg + 84);

    auto tr_xxxzz_yyyy = pbuffer.data(idx_op_hg + 85);

    auto tr_xxxzz_yyyz = pbuffer.data(idx_op_hg + 86);

    auto tr_xxxzz_yyzz = pbuffer.data(idx_op_hg + 87);

    auto tr_xxxzz_yzzz = pbuffer.data(idx_op_hg + 88);

    auto tr_xxxzz_zzzz = pbuffer.data(idx_op_hg + 89);

    auto tr_xxyyy_xxxx = pbuffer.data(idx_op_hg + 90);

    auto tr_xxyyy_xxxy = pbuffer.data(idx_op_hg + 91);

    auto tr_xxyyy_xxxz = pbuffer.data(idx_op_hg + 92);

    auto tr_xxyyy_xxyy = pbuffer.data(idx_op_hg + 93);

    auto tr_xxyyy_xxyz = pbuffer.data(idx_op_hg + 94);

    auto tr_xxyyy_xxzz = pbuffer.data(idx_op_hg + 95);

    auto tr_xxyyy_xyyy = pbuffer.data(idx_op_hg + 96);

    auto tr_xxyyy_xyyz = pbuffer.data(idx_op_hg + 97);

    auto tr_xxyyy_xyzz = pbuffer.data(idx_op_hg + 98);

    auto tr_xxyyy_xzzz = pbuffer.data(idx_op_hg + 99);

    auto tr_xxyyy_yyyy = pbuffer.data(idx_op_hg + 100);

    auto tr_xxyyy_yyyz = pbuffer.data(idx_op_hg + 101);

    auto tr_xxyyy_yyzz = pbuffer.data(idx_op_hg + 102);

    auto tr_xxyyy_yzzz = pbuffer.data(idx_op_hg + 103);

    auto tr_xxyyy_zzzz = pbuffer.data(idx_op_hg + 104);

    auto tr_xxyyz_xxxx = pbuffer.data(idx_op_hg + 105);

    auto tr_xxyyz_xxxy = pbuffer.data(idx_op_hg + 106);

    auto tr_xxyyz_xxxz = pbuffer.data(idx_op_hg + 107);

    auto tr_xxyyz_xxyy = pbuffer.data(idx_op_hg + 108);

    auto tr_xxyyz_xxyz = pbuffer.data(idx_op_hg + 109);

    auto tr_xxyyz_xxzz = pbuffer.data(idx_op_hg + 110);

    auto tr_xxyyz_xyyy = pbuffer.data(idx_op_hg + 111);

    auto tr_xxyyz_xyyz = pbuffer.data(idx_op_hg + 112);

    auto tr_xxyyz_xyzz = pbuffer.data(idx_op_hg + 113);

    auto tr_xxyyz_xzzz = pbuffer.data(idx_op_hg + 114);

    auto tr_xxyyz_yyyy = pbuffer.data(idx_op_hg + 115);

    auto tr_xxyyz_yyyz = pbuffer.data(idx_op_hg + 116);

    auto tr_xxyyz_yyzz = pbuffer.data(idx_op_hg + 117);

    auto tr_xxyyz_yzzz = pbuffer.data(idx_op_hg + 118);

    auto tr_xxyyz_zzzz = pbuffer.data(idx_op_hg + 119);

    auto tr_xxyzz_xxxx = pbuffer.data(idx_op_hg + 120);

    auto tr_xxyzz_xxxy = pbuffer.data(idx_op_hg + 121);

    auto tr_xxyzz_xxxz = pbuffer.data(idx_op_hg + 122);

    auto tr_xxyzz_xxyy = pbuffer.data(idx_op_hg + 123);

    auto tr_xxyzz_xxyz = pbuffer.data(idx_op_hg + 124);

    auto tr_xxyzz_xxzz = pbuffer.data(idx_op_hg + 125);

    auto tr_xxyzz_xyyy = pbuffer.data(idx_op_hg + 126);

    auto tr_xxyzz_xyyz = pbuffer.data(idx_op_hg + 127);

    auto tr_xxyzz_xyzz = pbuffer.data(idx_op_hg + 128);

    auto tr_xxyzz_xzzz = pbuffer.data(idx_op_hg + 129);

    auto tr_xxyzz_yyyy = pbuffer.data(idx_op_hg + 130);

    auto tr_xxyzz_yyyz = pbuffer.data(idx_op_hg + 131);

    auto tr_xxyzz_yyzz = pbuffer.data(idx_op_hg + 132);

    auto tr_xxyzz_yzzz = pbuffer.data(idx_op_hg + 133);

    auto tr_xxyzz_zzzz = pbuffer.data(idx_op_hg + 134);

    auto tr_xxzzz_xxxx = pbuffer.data(idx_op_hg + 135);

    auto tr_xxzzz_xxxy = pbuffer.data(idx_op_hg + 136);

    auto tr_xxzzz_xxxz = pbuffer.data(idx_op_hg + 137);

    auto tr_xxzzz_xxyy = pbuffer.data(idx_op_hg + 138);

    auto tr_xxzzz_xxyz = pbuffer.data(idx_op_hg + 139);

    auto tr_xxzzz_xxzz = pbuffer.data(idx_op_hg + 140);

    auto tr_xxzzz_xyyy = pbuffer.data(idx_op_hg + 141);

    auto tr_xxzzz_xyyz = pbuffer.data(idx_op_hg + 142);

    auto tr_xxzzz_xyzz = pbuffer.data(idx_op_hg + 143);

    auto tr_xxzzz_xzzz = pbuffer.data(idx_op_hg + 144);

    auto tr_xxzzz_yyyy = pbuffer.data(idx_op_hg + 145);

    auto tr_xxzzz_yyyz = pbuffer.data(idx_op_hg + 146);

    auto tr_xxzzz_yyzz = pbuffer.data(idx_op_hg + 147);

    auto tr_xxzzz_yzzz = pbuffer.data(idx_op_hg + 148);

    auto tr_xxzzz_zzzz = pbuffer.data(idx_op_hg + 149);

    auto tr_xyyyy_xxxx = pbuffer.data(idx_op_hg + 150);

    auto tr_xyyyy_xxxy = pbuffer.data(idx_op_hg + 151);

    auto tr_xyyyy_xxxz = pbuffer.data(idx_op_hg + 152);

    auto tr_xyyyy_xxyy = pbuffer.data(idx_op_hg + 153);

    auto tr_xyyyy_xxyz = pbuffer.data(idx_op_hg + 154);

    auto tr_xyyyy_xxzz = pbuffer.data(idx_op_hg + 155);

    auto tr_xyyyy_xyyy = pbuffer.data(idx_op_hg + 156);

    auto tr_xyyyy_xyyz = pbuffer.data(idx_op_hg + 157);

    auto tr_xyyyy_xyzz = pbuffer.data(idx_op_hg + 158);

    auto tr_xyyyy_xzzz = pbuffer.data(idx_op_hg + 159);

    auto tr_xyyyy_yyyy = pbuffer.data(idx_op_hg + 160);

    auto tr_xyyyy_yyyz = pbuffer.data(idx_op_hg + 161);

    auto tr_xyyyy_yyzz = pbuffer.data(idx_op_hg + 162);

    auto tr_xyyyy_yzzz = pbuffer.data(idx_op_hg + 163);

    auto tr_xyyyy_zzzz = pbuffer.data(idx_op_hg + 164);

    auto tr_xyyyz_xxxx = pbuffer.data(idx_op_hg + 165);

    auto tr_xyyyz_xxxy = pbuffer.data(idx_op_hg + 166);

    auto tr_xyyyz_xxxz = pbuffer.data(idx_op_hg + 167);

    auto tr_xyyyz_xxyy = pbuffer.data(idx_op_hg + 168);

    auto tr_xyyyz_xxyz = pbuffer.data(idx_op_hg + 169);

    auto tr_xyyyz_xxzz = pbuffer.data(idx_op_hg + 170);

    auto tr_xyyyz_xyyy = pbuffer.data(idx_op_hg + 171);

    auto tr_xyyyz_xyyz = pbuffer.data(idx_op_hg + 172);

    auto tr_xyyyz_xyzz = pbuffer.data(idx_op_hg + 173);

    auto tr_xyyyz_xzzz = pbuffer.data(idx_op_hg + 174);

    auto tr_xyyyz_yyyy = pbuffer.data(idx_op_hg + 175);

    auto tr_xyyyz_yyyz = pbuffer.data(idx_op_hg + 176);

    auto tr_xyyyz_yyzz = pbuffer.data(idx_op_hg + 177);

    auto tr_xyyyz_yzzz = pbuffer.data(idx_op_hg + 178);

    auto tr_xyyyz_zzzz = pbuffer.data(idx_op_hg + 179);

    auto tr_xyyzz_xxxx = pbuffer.data(idx_op_hg + 180);

    auto tr_xyyzz_xxxy = pbuffer.data(idx_op_hg + 181);

    auto tr_xyyzz_xxxz = pbuffer.data(idx_op_hg + 182);

    auto tr_xyyzz_xxyy = pbuffer.data(idx_op_hg + 183);

    auto tr_xyyzz_xxyz = pbuffer.data(idx_op_hg + 184);

    auto tr_xyyzz_xxzz = pbuffer.data(idx_op_hg + 185);

    auto tr_xyyzz_xyyy = pbuffer.data(idx_op_hg + 186);

    auto tr_xyyzz_xyyz = pbuffer.data(idx_op_hg + 187);

    auto tr_xyyzz_xyzz = pbuffer.data(idx_op_hg + 188);

    auto tr_xyyzz_xzzz = pbuffer.data(idx_op_hg + 189);

    auto tr_xyyzz_yyyy = pbuffer.data(idx_op_hg + 190);

    auto tr_xyyzz_yyyz = pbuffer.data(idx_op_hg + 191);

    auto tr_xyyzz_yyzz = pbuffer.data(idx_op_hg + 192);

    auto tr_xyyzz_yzzz = pbuffer.data(idx_op_hg + 193);

    auto tr_xyyzz_zzzz = pbuffer.data(idx_op_hg + 194);

    auto tr_xyzzz_xxxx = pbuffer.data(idx_op_hg + 195);

    auto tr_xyzzz_xxxy = pbuffer.data(idx_op_hg + 196);

    auto tr_xyzzz_xxxz = pbuffer.data(idx_op_hg + 197);

    auto tr_xyzzz_xxyy = pbuffer.data(idx_op_hg + 198);

    auto tr_xyzzz_xxyz = pbuffer.data(idx_op_hg + 199);

    auto tr_xyzzz_xxzz = pbuffer.data(idx_op_hg + 200);

    auto tr_xyzzz_xyyy = pbuffer.data(idx_op_hg + 201);

    auto tr_xyzzz_xyyz = pbuffer.data(idx_op_hg + 202);

    auto tr_xyzzz_xyzz = pbuffer.data(idx_op_hg + 203);

    auto tr_xyzzz_xzzz = pbuffer.data(idx_op_hg + 204);

    auto tr_xyzzz_yyyy = pbuffer.data(idx_op_hg + 205);

    auto tr_xyzzz_yyyz = pbuffer.data(idx_op_hg + 206);

    auto tr_xyzzz_yyzz = pbuffer.data(idx_op_hg + 207);

    auto tr_xyzzz_yzzz = pbuffer.data(idx_op_hg + 208);

    auto tr_xyzzz_zzzz = pbuffer.data(idx_op_hg + 209);

    auto tr_xzzzz_xxxx = pbuffer.data(idx_op_hg + 210);

    auto tr_xzzzz_xxxy = pbuffer.data(idx_op_hg + 211);

    auto tr_xzzzz_xxxz = pbuffer.data(idx_op_hg + 212);

    auto tr_xzzzz_xxyy = pbuffer.data(idx_op_hg + 213);

    auto tr_xzzzz_xxyz = pbuffer.data(idx_op_hg + 214);

    auto tr_xzzzz_xxzz = pbuffer.data(idx_op_hg + 215);

    auto tr_xzzzz_xyyy = pbuffer.data(idx_op_hg + 216);

    auto tr_xzzzz_xyyz = pbuffer.data(idx_op_hg + 217);

    auto tr_xzzzz_xyzz = pbuffer.data(idx_op_hg + 218);

    auto tr_xzzzz_xzzz = pbuffer.data(idx_op_hg + 219);

    auto tr_xzzzz_yyyy = pbuffer.data(idx_op_hg + 220);

    auto tr_xzzzz_yyyz = pbuffer.data(idx_op_hg + 221);

    auto tr_xzzzz_yyzz = pbuffer.data(idx_op_hg + 222);

    auto tr_xzzzz_yzzz = pbuffer.data(idx_op_hg + 223);

    auto tr_xzzzz_zzzz = pbuffer.data(idx_op_hg + 224);

    auto tr_yyyyy_xxxx = pbuffer.data(idx_op_hg + 225);

    auto tr_yyyyy_xxxy = pbuffer.data(idx_op_hg + 226);

    auto tr_yyyyy_xxxz = pbuffer.data(idx_op_hg + 227);

    auto tr_yyyyy_xxyy = pbuffer.data(idx_op_hg + 228);

    auto tr_yyyyy_xxyz = pbuffer.data(idx_op_hg + 229);

    auto tr_yyyyy_xxzz = pbuffer.data(idx_op_hg + 230);

    auto tr_yyyyy_xyyy = pbuffer.data(idx_op_hg + 231);

    auto tr_yyyyy_xyyz = pbuffer.data(idx_op_hg + 232);

    auto tr_yyyyy_xyzz = pbuffer.data(idx_op_hg + 233);

    auto tr_yyyyy_xzzz = pbuffer.data(idx_op_hg + 234);

    auto tr_yyyyy_yyyy = pbuffer.data(idx_op_hg + 235);

    auto tr_yyyyy_yyyz = pbuffer.data(idx_op_hg + 236);

    auto tr_yyyyy_yyzz = pbuffer.data(idx_op_hg + 237);

    auto tr_yyyyy_yzzz = pbuffer.data(idx_op_hg + 238);

    auto tr_yyyyy_zzzz = pbuffer.data(idx_op_hg + 239);

    auto tr_yyyyz_xxxx = pbuffer.data(idx_op_hg + 240);

    auto tr_yyyyz_xxxy = pbuffer.data(idx_op_hg + 241);

    auto tr_yyyyz_xxxz = pbuffer.data(idx_op_hg + 242);

    auto tr_yyyyz_xxyy = pbuffer.data(idx_op_hg + 243);

    auto tr_yyyyz_xxyz = pbuffer.data(idx_op_hg + 244);

    auto tr_yyyyz_xxzz = pbuffer.data(idx_op_hg + 245);

    auto tr_yyyyz_xyyy = pbuffer.data(idx_op_hg + 246);

    auto tr_yyyyz_xyyz = pbuffer.data(idx_op_hg + 247);

    auto tr_yyyyz_xyzz = pbuffer.data(idx_op_hg + 248);

    auto tr_yyyyz_xzzz = pbuffer.data(idx_op_hg + 249);

    auto tr_yyyyz_yyyy = pbuffer.data(idx_op_hg + 250);

    auto tr_yyyyz_yyyz = pbuffer.data(idx_op_hg + 251);

    auto tr_yyyyz_yyzz = pbuffer.data(idx_op_hg + 252);

    auto tr_yyyyz_yzzz = pbuffer.data(idx_op_hg + 253);

    auto tr_yyyyz_zzzz = pbuffer.data(idx_op_hg + 254);

    auto tr_yyyzz_xxxx = pbuffer.data(idx_op_hg + 255);

    auto tr_yyyzz_xxxy = pbuffer.data(idx_op_hg + 256);

    auto tr_yyyzz_xxxz = pbuffer.data(idx_op_hg + 257);

    auto tr_yyyzz_xxyy = pbuffer.data(idx_op_hg + 258);

    auto tr_yyyzz_xxyz = pbuffer.data(idx_op_hg + 259);

    auto tr_yyyzz_xxzz = pbuffer.data(idx_op_hg + 260);

    auto tr_yyyzz_xyyy = pbuffer.data(idx_op_hg + 261);

    auto tr_yyyzz_xyyz = pbuffer.data(idx_op_hg + 262);

    auto tr_yyyzz_xyzz = pbuffer.data(idx_op_hg + 263);

    auto tr_yyyzz_xzzz = pbuffer.data(idx_op_hg + 264);

    auto tr_yyyzz_yyyy = pbuffer.data(idx_op_hg + 265);

    auto tr_yyyzz_yyyz = pbuffer.data(idx_op_hg + 266);

    auto tr_yyyzz_yyzz = pbuffer.data(idx_op_hg + 267);

    auto tr_yyyzz_yzzz = pbuffer.data(idx_op_hg + 268);

    auto tr_yyyzz_zzzz = pbuffer.data(idx_op_hg + 269);

    auto tr_yyzzz_xxxx = pbuffer.data(idx_op_hg + 270);

    auto tr_yyzzz_xxxy = pbuffer.data(idx_op_hg + 271);

    auto tr_yyzzz_xxxz = pbuffer.data(idx_op_hg + 272);

    auto tr_yyzzz_xxyy = pbuffer.data(idx_op_hg + 273);

    auto tr_yyzzz_xxyz = pbuffer.data(idx_op_hg + 274);

    auto tr_yyzzz_xxzz = pbuffer.data(idx_op_hg + 275);

    auto tr_yyzzz_xyyy = pbuffer.data(idx_op_hg + 276);

    auto tr_yyzzz_xyyz = pbuffer.data(idx_op_hg + 277);

    auto tr_yyzzz_xyzz = pbuffer.data(idx_op_hg + 278);

    auto tr_yyzzz_xzzz = pbuffer.data(idx_op_hg + 279);

    auto tr_yyzzz_yyyy = pbuffer.data(idx_op_hg + 280);

    auto tr_yyzzz_yyyz = pbuffer.data(idx_op_hg + 281);

    auto tr_yyzzz_yyzz = pbuffer.data(idx_op_hg + 282);

    auto tr_yyzzz_yzzz = pbuffer.data(idx_op_hg + 283);

    auto tr_yyzzz_zzzz = pbuffer.data(idx_op_hg + 284);

    auto tr_yzzzz_xxxx = pbuffer.data(idx_op_hg + 285);

    auto tr_yzzzz_xxxy = pbuffer.data(idx_op_hg + 286);

    auto tr_yzzzz_xxxz = pbuffer.data(idx_op_hg + 287);

    auto tr_yzzzz_xxyy = pbuffer.data(idx_op_hg + 288);

    auto tr_yzzzz_xxyz = pbuffer.data(idx_op_hg + 289);

    auto tr_yzzzz_xxzz = pbuffer.data(idx_op_hg + 290);

    auto tr_yzzzz_xyyy = pbuffer.data(idx_op_hg + 291);

    auto tr_yzzzz_xyyz = pbuffer.data(idx_op_hg + 292);

    auto tr_yzzzz_xyzz = pbuffer.data(idx_op_hg + 293);

    auto tr_yzzzz_xzzz = pbuffer.data(idx_op_hg + 294);

    auto tr_yzzzz_yyyy = pbuffer.data(idx_op_hg + 295);

    auto tr_yzzzz_yyyz = pbuffer.data(idx_op_hg + 296);

    auto tr_yzzzz_yyzz = pbuffer.data(idx_op_hg + 297);

    auto tr_yzzzz_yzzz = pbuffer.data(idx_op_hg + 298);

    auto tr_yzzzz_zzzz = pbuffer.data(idx_op_hg + 299);

    auto tr_zzzzz_xxxx = pbuffer.data(idx_op_hg + 300);

    auto tr_zzzzz_xxxy = pbuffer.data(idx_op_hg + 301);

    auto tr_zzzzz_xxxz = pbuffer.data(idx_op_hg + 302);

    auto tr_zzzzz_xxyy = pbuffer.data(idx_op_hg + 303);

    auto tr_zzzzz_xxyz = pbuffer.data(idx_op_hg + 304);

    auto tr_zzzzz_xxzz = pbuffer.data(idx_op_hg + 305);

    auto tr_zzzzz_xyyy = pbuffer.data(idx_op_hg + 306);

    auto tr_zzzzz_xyyz = pbuffer.data(idx_op_hg + 307);

    auto tr_zzzzz_xyzz = pbuffer.data(idx_op_hg + 308);

    auto tr_zzzzz_xzzz = pbuffer.data(idx_op_hg + 309);

    auto tr_zzzzz_yyyy = pbuffer.data(idx_op_hg + 310);

    auto tr_zzzzz_yyyz = pbuffer.data(idx_op_hg + 311);

    auto tr_zzzzz_yyzz = pbuffer.data(idx_op_hg + 312);

    auto tr_zzzzz_yzzz = pbuffer.data(idx_op_hg + 313);

    auto tr_zzzzz_zzzz = pbuffer.data(idx_op_hg + 314);

    // Set up 0-15 components of targeted buffer : FG

    auto tr_0_0_xx_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg);

    auto tr_0_0_xx_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 1);

    auto tr_0_0_xx_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 2);

    auto tr_0_0_xx_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 3);

    auto tr_0_0_xx_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 4);

    auto tr_0_0_xx_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 5);

    auto tr_0_0_xx_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 6);

    auto tr_0_0_xx_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 7);

    auto tr_0_0_xx_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 8);

    auto tr_0_0_xx_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 9);

    auto tr_0_0_xx_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 10);

    auto tr_0_0_xx_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 11);

    auto tr_0_0_xx_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 12);

    auto tr_0_0_xx_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 13);

    auto tr_0_0_xx_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 14);

    #pragma omp simd aligned(tr_0_0_xx_xxx_xxxx, tr_0_0_xx_xxx_xxxy, tr_0_0_xx_xxx_xxxz, tr_0_0_xx_xxx_xxyy, tr_0_0_xx_xxx_xxyz, tr_0_0_xx_xxx_xxzz, tr_0_0_xx_xxx_xyyy, tr_0_0_xx_xxx_xyyz, tr_0_0_xx_xxx_xyzz, tr_0_0_xx_xxx_xzzz, tr_0_0_xx_xxx_yyyy, tr_0_0_xx_xxx_yyyz, tr_0_0_xx_xxx_yyzz, tr_0_0_xx_xxx_yzzz, tr_0_0_xx_xxx_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xx_xxx, tr_xx_xxxxx, tr_xx_xxxxy, tr_xx_xxxxz, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyz, tr_xx_yzz, tr_xx_zzz, tr_xxx_xx, tr_xxx_xxxx, tr_xxx_xxxxxx, tr_xxx_xxxxxy, tr_xxx_xxxxxz, tr_xxx_xxxxyy, tr_xxx_xxxxyz, tr_xxx_xxxxzz, tr_xxx_xxxy, tr_xxx_xxxyyy, tr_xxx_xxxyyz, tr_xxx_xxxyzz, tr_xxx_xxxz, tr_xxx_xxxzzz, tr_xxx_xxyy, tr_xxx_xxyyyy, tr_xxx_xxyyyz, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxyzzz, tr_xxx_xxzz, tr_xxx_xxzzzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyz, tr_xxx_xyzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_yy, tr_xxx_yyyy, tr_xxx_yyyz, tr_xxx_yyzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_zz, tr_xxx_zzzz, tr_xxxx_xxx, tr_xxxx_xxxxx, tr_xxxx_xxxxy, tr_xxxx_xxxxz, tr_xxxx_xxxyy, tr_xxxx_xxxyz, tr_xxxx_xxxzz, tr_xxxx_xxy, tr_xxxx_xxyyy, tr_xxxx_xxyyz, tr_xxxx_xxyzz, tr_xxxx_xxz, tr_xxxx_xxzzz, tr_xxxx_xyy, tr_xxxx_xyyyy, tr_xxxx_xyyyz, tr_xxxx_xyyzz, tr_xxxx_xyz, tr_xxxx_xyzzz, tr_xxxx_xzz, tr_xxxx_xzzzz, tr_xxxx_yyy, tr_xxxx_yyz, tr_xxxx_yzz, tr_xxxx_zzz, tr_xxxxx_xxxx, tr_xxxxx_xxxy, tr_xxxxx_xxxz, tr_xxxxx_xxyy, tr_xxxxx_xxyz, tr_xxxxx_xxzz, tr_xxxxx_xyyy, tr_xxxxx_xyyz, tr_xxxxx_xyzz, tr_xxxxx_xzzz, tr_xxxxx_yyyy, tr_xxxxx_yyyz, tr_xxxxx_yyzz, tr_xxxxx_yzzz, tr_xxxxx_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xxx_xxxx[i] = 6.0 * tr_x_xxxx[i] + 24.0 * tr_xx_xxx[i] - 12.0 * tr_xx_xxxxx[i] * tke_0 + 12.0 * tr_xxx_xx[i] - 14.0 * tr_xxx_xxxx[i] * tbe_0 - 18.0 * tr_xxx_xxxx[i] * tke_0 + 4.0 * tr_xxx_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxxx_xxx[i] * tbe_0 + 8.0 * tr_xxxx_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xxxy[i] = 6.0 * tr_x_xxxy[i] + 18.0 * tr_xx_xxy[i] - 12.0 * tr_xx_xxxxy[i] * tke_0 + 6.0 * tr_xxx_xy[i] - 14.0 * tr_xxx_xxxy[i] * tbe_0 - 14.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxxx_xxy[i] * tbe_0 + 8.0 * tr_xxxx_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xxxz[i] = 6.0 * tr_x_xxxz[i] + 18.0 * tr_xx_xxz[i] - 12.0 * tr_xx_xxxxz[i] * tke_0 + 6.0 * tr_xxx_xz[i] - 14.0 * tr_xxx_xxxz[i] * tbe_0 - 14.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxxx_xxz[i] * tbe_0 + 8.0 * tr_xxxx_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xxyy[i] = 6.0 * tr_x_xxyy[i] + 12.0 * tr_xx_xyy[i] - 12.0 * tr_xx_xxxyy[i] * tke_0 + 2.0 * tr_xxx_yy[i] - 14.0 * tr_xxx_xxyy[i] * tbe_0 - 10.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxxx_xyy[i] * tbe_0 + 8.0 * tr_xxxx_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xxyz[i] = 6.0 * tr_x_xxyz[i] + 12.0 * tr_xx_xyz[i] - 12.0 * tr_xx_xxxyz[i] * tke_0 + 2.0 * tr_xxx_yz[i] - 14.0 * tr_xxx_xxyz[i] * tbe_0 - 10.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxxx_xyz[i] * tbe_0 + 8.0 * tr_xxxx_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xxzz[i] = 6.0 * tr_x_xxzz[i] + 12.0 * tr_xx_xzz[i] - 12.0 * tr_xx_xxxzz[i] * tke_0 + 2.0 * tr_xxx_zz[i] - 14.0 * tr_xxx_xxzz[i] * tbe_0 - 10.0 * tr_xxx_xxzz[i] * tke_0 + 4.0 * tr_xxx_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxx_xzz[i] * tbe_0 + 8.0 * tr_xxxx_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xyyy[i] = 6.0 * tr_x_xyyy[i] + 6.0 * tr_xx_yyy[i] - 12.0 * tr_xx_xxyyy[i] * tke_0 - 14.0 * tr_xxx_xyyy[i] * tbe_0 - 6.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxxx_yyy[i] * tbe_0 + 8.0 * tr_xxxx_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xyyz[i] = 6.0 * tr_x_xyyz[i] + 6.0 * tr_xx_yyz[i] - 12.0 * tr_xx_xxyyz[i] * tke_0 - 14.0 * tr_xxx_xyyz[i] * tbe_0 - 6.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxx_yyz[i] * tbe_0 + 8.0 * tr_xxxx_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xyzz[i] = 6.0 * tr_x_xyzz[i] + 6.0 * tr_xx_yzz[i] - 12.0 * tr_xx_xxyzz[i] * tke_0 - 14.0 * tr_xxx_xyzz[i] * tbe_0 - 6.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxx_yzz[i] * tbe_0 + 8.0 * tr_xxxx_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_xzzz[i] = 6.0 * tr_x_xzzz[i] + 6.0 * tr_xx_zzz[i] - 12.0 * tr_xx_xxzzz[i] * tke_0 - 14.0 * tr_xxx_xzzz[i] * tbe_0 - 6.0 * tr_xxx_xzzz[i] * tke_0 + 4.0 * tr_xxx_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxx_zzz[i] * tbe_0 + 8.0 * tr_xxxx_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_yyyy[i] = 6.0 * tr_x_yyyy[i] - 12.0 * tr_xx_xyyyy[i] * tke_0 - 14.0 * tr_xxx_yyyy[i] * tbe_0 - 2.0 * tr_xxx_yyyy[i] * tke_0 + 4.0 * tr_xxx_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxxx_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_yyyz[i] = 6.0 * tr_x_yyyz[i] - 12.0 * tr_xx_xyyyz[i] * tke_0 - 14.0 * tr_xxx_yyyz[i] * tbe_0 - 2.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxxx_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_yyzz[i] = 6.0 * tr_x_yyzz[i] - 12.0 * tr_xx_xyyzz[i] * tke_0 - 14.0 * tr_xxx_yyzz[i] * tbe_0 - 2.0 * tr_xxx_yyzz[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxx_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_yzzz[i] = 6.0 * tr_x_yzzz[i] - 12.0 * tr_xx_xyzzz[i] * tke_0 - 14.0 * tr_xxx_yzzz[i] * tbe_0 - 2.0 * tr_xxx_yzzz[i] * tke_0 + 4.0 * tr_xxx_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxx_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxx_zzzz[i] = 6.0 * tr_x_zzzz[i] - 12.0 * tr_xx_xzzzz[i] * tke_0 - 14.0 * tr_xxx_zzzz[i] * tbe_0 - 2.0 * tr_xxx_zzzz[i] * tke_0 + 4.0 * tr_xxx_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxx_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxx_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 15-30 components of targeted buffer : FG

    auto tr_0_0_xx_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 15);

    auto tr_0_0_xx_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 16);

    auto tr_0_0_xx_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 17);

    auto tr_0_0_xx_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 18);

    auto tr_0_0_xx_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 19);

    auto tr_0_0_xx_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 20);

    auto tr_0_0_xx_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 21);

    auto tr_0_0_xx_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 22);

    auto tr_0_0_xx_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 23);

    auto tr_0_0_xx_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 24);

    auto tr_0_0_xx_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 25);

    auto tr_0_0_xx_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 26);

    auto tr_0_0_xx_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 27);

    auto tr_0_0_xx_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 28);

    auto tr_0_0_xx_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 29);

    #pragma omp simd aligned(tr_0_0_xx_xxy_xxxx, tr_0_0_xx_xxy_xxxy, tr_0_0_xx_xxy_xxxz, tr_0_0_xx_xxy_xxyy, tr_0_0_xx_xxy_xxyz, tr_0_0_xx_xxy_xxzz, tr_0_0_xx_xxy_xyyy, tr_0_0_xx_xxy_xyyz, tr_0_0_xx_xxy_xyzz, tr_0_0_xx_xxy_xzzz, tr_0_0_xx_xxy_yyyy, tr_0_0_xx_xxy_yyyz, tr_0_0_xx_xxy_yyzz, tr_0_0_xx_xxy_yzzz, tr_0_0_xx_xxy_zzzz, tr_xxxxy_xxxx, tr_xxxxy_xxxy, tr_xxxxy_xxxz, tr_xxxxy_xxyy, tr_xxxxy_xxyz, tr_xxxxy_xxzz, tr_xxxxy_xyyy, tr_xxxxy_xyyz, tr_xxxxy_xyzz, tr_xxxxy_xzzz, tr_xxxxy_yyyy, tr_xxxxy_yyyz, tr_xxxxy_yyzz, tr_xxxxy_yzzz, tr_xxxxy_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxx, tr_xxxy_xxxxy, tr_xxxy_xxxxz, tr_xxxy_xxxyy, tr_xxxy_xxxyz, tr_xxxy_xxxzz, tr_xxxy_xxy, tr_xxxy_xxyyy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xxzzz, tr_xxxy_xyy, tr_xxxy_xyyyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_xzzzz, tr_xxxy_yyy, tr_xxxy_yyz, tr_xxxy_yzz, tr_xxxy_zzz, tr_xxy_xx, tr_xxy_xxxx, tr_xxy_xxxxxx, tr_xxy_xxxxxy, tr_xxy_xxxxxz, tr_xxy_xxxxyy, tr_xxy_xxxxyz, tr_xxy_xxxxzz, tr_xxy_xxxy, tr_xxy_xxxyyy, tr_xxy_xxxyyz, tr_xxy_xxxyzz, tr_xxy_xxxz, tr_xxy_xxxzzz, tr_xxy_xxyy, tr_xxy_xxyyyy, tr_xxy_xxyyyz, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxyzzz, tr_xxy_xxzz, tr_xxy_xxzzzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyz, tr_xxy_xyzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_yy, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_zz, tr_xxy_zzzz, tr_xy_xxx, tr_xy_xxxxx, tr_xy_xxxxy, tr_xy_xxxxz, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyz, tr_xy_yzz, tr_xy_zzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xxy_xxxx[i] = 2.0 * tr_y_xxxx[i] + 16.0 * tr_xy_xxx[i] - 8.0 * tr_xy_xxxxx[i] * tke_0 + 12.0 * tr_xxy_xx[i] - 10.0 * tr_xxy_xxxx[i] * tbe_0 - 18.0 * tr_xxy_xxxx[i] * tke_0 + 4.0 * tr_xxy_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxxy_xxx[i] * tbe_0 + 8.0 * tr_xxxy_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xxxy[i] = 2.0 * tr_y_xxxy[i] + 12.0 * tr_xy_xxy[i] - 8.0 * tr_xy_xxxxy[i] * tke_0 + 6.0 * tr_xxy_xy[i] - 10.0 * tr_xxy_xxxy[i] * tbe_0 - 14.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxxy_xxy[i] * tbe_0 + 8.0 * tr_xxxy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xxxz[i] = 2.0 * tr_y_xxxz[i] + 12.0 * tr_xy_xxz[i] - 8.0 * tr_xy_xxxxz[i] * tke_0 + 6.0 * tr_xxy_xz[i] - 10.0 * tr_xxy_xxxz[i] * tbe_0 - 14.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxxy_xxz[i] * tbe_0 + 8.0 * tr_xxxy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xxyy[i] = 2.0 * tr_y_xxyy[i] + 8.0 * tr_xy_xyy[i] - 8.0 * tr_xy_xxxyy[i] * tke_0 + 2.0 * tr_xxy_yy[i] - 10.0 * tr_xxy_xxyy[i] * tbe_0 - 10.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xyy[i] * tbe_0 + 8.0 * tr_xxxy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xxyz[i] = 2.0 * tr_y_xxyz[i] + 8.0 * tr_xy_xyz[i] - 8.0 * tr_xy_xxxyz[i] * tke_0 + 2.0 * tr_xxy_yz[i] - 10.0 * tr_xxy_xxyz[i] * tbe_0 - 10.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xyz[i] * tbe_0 + 8.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xxzz[i] = 2.0 * tr_y_xxzz[i] + 8.0 * tr_xy_xzz[i] - 8.0 * tr_xy_xxxzz[i] * tke_0 + 2.0 * tr_xxy_zz[i] - 10.0 * tr_xxy_xxzz[i] * tbe_0 - 10.0 * tr_xxy_xxzz[i] * tke_0 + 4.0 * tr_xxy_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xzz[i] * tbe_0 + 8.0 * tr_xxxy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xyyy[i] = 2.0 * tr_y_xyyy[i] + 4.0 * tr_xy_yyy[i] - 8.0 * tr_xy_xxyyy[i] * tke_0 - 10.0 * tr_xxy_xyyy[i] * tbe_0 - 6.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_yyy[i] * tbe_0 + 8.0 * tr_xxxy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xyyz[i] = 2.0 * tr_y_xyyz[i] + 4.0 * tr_xy_yyz[i] - 8.0 * tr_xy_xxyyz[i] * tke_0 - 10.0 * tr_xxy_xyyz[i] * tbe_0 - 6.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_yyz[i] * tbe_0 + 8.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xyzz[i] = 2.0 * tr_y_xyzz[i] + 4.0 * tr_xy_yzz[i] - 8.0 * tr_xy_xxyzz[i] * tke_0 - 10.0 * tr_xxy_xyzz[i] * tbe_0 - 6.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_yzz[i] * tbe_0 + 8.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_xzzz[i] = 2.0 * tr_y_xzzz[i] + 4.0 * tr_xy_zzz[i] - 8.0 * tr_xy_xxzzz[i] * tke_0 - 10.0 * tr_xxy_xzzz[i] * tbe_0 - 6.0 * tr_xxy_xzzz[i] * tke_0 + 4.0 * tr_xxy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_zzz[i] * tbe_0 + 8.0 * tr_xxxy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_yyyy[i] = 2.0 * tr_y_yyyy[i] - 8.0 * tr_xy_xyyyy[i] * tke_0 - 10.0 * tr_xxy_yyyy[i] * tbe_0 - 2.0 * tr_xxy_yyyy[i] * tke_0 + 4.0 * tr_xxy_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_yyyz[i] = 2.0 * tr_y_yyyz[i] - 8.0 * tr_xy_xyyyz[i] * tke_0 - 10.0 * tr_xxy_yyyz[i] * tbe_0 - 2.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_yyzz[i] = 2.0 * tr_y_yyzz[i] - 8.0 * tr_xy_xyyzz[i] * tke_0 - 10.0 * tr_xxy_yyzz[i] * tbe_0 - 2.0 * tr_xxy_yyzz[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_yzzz[i] = 2.0 * tr_y_yzzz[i] - 8.0 * tr_xy_xyzzz[i] * tke_0 - 10.0 * tr_xxy_yzzz[i] * tbe_0 - 2.0 * tr_xxy_yzzz[i] * tke_0 + 4.0 * tr_xxy_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxy_zzzz[i] = 2.0 * tr_y_zzzz[i] - 8.0 * tr_xy_xzzzz[i] * tke_0 - 10.0 * tr_xxy_zzzz[i] * tbe_0 - 2.0 * tr_xxy_zzzz[i] * tke_0 + 4.0 * tr_xxy_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 30-45 components of targeted buffer : FG

    auto tr_0_0_xx_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 30);

    auto tr_0_0_xx_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 31);

    auto tr_0_0_xx_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 32);

    auto tr_0_0_xx_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 33);

    auto tr_0_0_xx_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 34);

    auto tr_0_0_xx_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 35);

    auto tr_0_0_xx_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 36);

    auto tr_0_0_xx_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 37);

    auto tr_0_0_xx_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 38);

    auto tr_0_0_xx_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 39);

    auto tr_0_0_xx_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 40);

    auto tr_0_0_xx_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 41);

    auto tr_0_0_xx_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 42);

    auto tr_0_0_xx_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 43);

    auto tr_0_0_xx_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 44);

    #pragma omp simd aligned(tr_0_0_xx_xxz_xxxx, tr_0_0_xx_xxz_xxxy, tr_0_0_xx_xxz_xxxz, tr_0_0_xx_xxz_xxyy, tr_0_0_xx_xxz_xxyz, tr_0_0_xx_xxz_xxzz, tr_0_0_xx_xxz_xyyy, tr_0_0_xx_xxz_xyyz, tr_0_0_xx_xxz_xyzz, tr_0_0_xx_xxz_xzzz, tr_0_0_xx_xxz_yyyy, tr_0_0_xx_xxz_yyyz, tr_0_0_xx_xxz_yyzz, tr_0_0_xx_xxz_yzzz, tr_0_0_xx_xxz_zzzz, tr_xxxxz_xxxx, tr_xxxxz_xxxy, tr_xxxxz_xxxz, tr_xxxxz_xxyy, tr_xxxxz_xxyz, tr_xxxxz_xxzz, tr_xxxxz_xyyy, tr_xxxxz_xyyz, tr_xxxxz_xyzz, tr_xxxxz_xzzz, tr_xxxxz_yyyy, tr_xxxxz_yyyz, tr_xxxxz_yyzz, tr_xxxxz_yzzz, tr_xxxxz_zzzz, tr_xxxz_xxx, tr_xxxz_xxxxx, tr_xxxz_xxxxy, tr_xxxz_xxxxz, tr_xxxz_xxxyy, tr_xxxz_xxxyz, tr_xxxz_xxxzz, tr_xxxz_xxy, tr_xxxz_xxyyy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xxzzz, tr_xxxz_xyy, tr_xxxz_xyyyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_xzzzz, tr_xxxz_yyy, tr_xxxz_yyz, tr_xxxz_yzz, tr_xxxz_zzz, tr_xxz_xx, tr_xxz_xxxx, tr_xxz_xxxxxx, tr_xxz_xxxxxy, tr_xxz_xxxxxz, tr_xxz_xxxxyy, tr_xxz_xxxxyz, tr_xxz_xxxxzz, tr_xxz_xxxy, tr_xxz_xxxyyy, tr_xxz_xxxyyz, tr_xxz_xxxyzz, tr_xxz_xxxz, tr_xxz_xxxzzz, tr_xxz_xxyy, tr_xxz_xxyyyy, tr_xxz_xxyyyz, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxyzzz, tr_xxz_xxzz, tr_xxz_xxzzzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyz, tr_xxz_xyzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_yy, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_zz, tr_xxz_zzzz, tr_xz_xxx, tr_xz_xxxxx, tr_xz_xxxxy, tr_xz_xxxxz, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyz, tr_xz_yzz, tr_xz_zzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xxz_xxxx[i] = 2.0 * tr_z_xxxx[i] + 16.0 * tr_xz_xxx[i] - 8.0 * tr_xz_xxxxx[i] * tke_0 + 12.0 * tr_xxz_xx[i] - 10.0 * tr_xxz_xxxx[i] * tbe_0 - 18.0 * tr_xxz_xxxx[i] * tke_0 + 4.0 * tr_xxz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxxz_xxx[i] * tbe_0 + 8.0 * tr_xxxz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xxxy[i] = 2.0 * tr_z_xxxy[i] + 12.0 * tr_xz_xxy[i] - 8.0 * tr_xz_xxxxy[i] * tke_0 + 6.0 * tr_xxz_xy[i] - 10.0 * tr_xxz_xxxy[i] * tbe_0 - 14.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxxz_xxy[i] * tbe_0 + 8.0 * tr_xxxz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xxxz[i] = 2.0 * tr_z_xxxz[i] + 12.0 * tr_xz_xxz[i] - 8.0 * tr_xz_xxxxz[i] * tke_0 + 6.0 * tr_xxz_xz[i] - 10.0 * tr_xxz_xxxz[i] * tbe_0 - 14.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxxz_xxz[i] * tbe_0 + 8.0 * tr_xxxz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xxyy[i] = 2.0 * tr_z_xxyy[i] + 8.0 * tr_xz_xyy[i] - 8.0 * tr_xz_xxxyy[i] * tke_0 + 2.0 * tr_xxz_yy[i] - 10.0 * tr_xxz_xxyy[i] * tbe_0 - 10.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xyy[i] * tbe_0 + 8.0 * tr_xxxz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xxyz[i] = 2.0 * tr_z_xxyz[i] + 8.0 * tr_xz_xyz[i] - 8.0 * tr_xz_xxxyz[i] * tke_0 + 2.0 * tr_xxz_yz[i] - 10.0 * tr_xxz_xxyz[i] * tbe_0 - 10.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xyz[i] * tbe_0 + 8.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xxzz[i] = 2.0 * tr_z_xxzz[i] + 8.0 * tr_xz_xzz[i] - 8.0 * tr_xz_xxxzz[i] * tke_0 + 2.0 * tr_xxz_zz[i] - 10.0 * tr_xxz_xxzz[i] * tbe_0 - 10.0 * tr_xxz_xxzz[i] * tke_0 + 4.0 * tr_xxz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xzz[i] * tbe_0 + 8.0 * tr_xxxz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xyyy[i] = 2.0 * tr_z_xyyy[i] + 4.0 * tr_xz_yyy[i] - 8.0 * tr_xz_xxyyy[i] * tke_0 - 10.0 * tr_xxz_xyyy[i] * tbe_0 - 6.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_yyy[i] * tbe_0 + 8.0 * tr_xxxz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xyyz[i] = 2.0 * tr_z_xyyz[i] + 4.0 * tr_xz_yyz[i] - 8.0 * tr_xz_xxyyz[i] * tke_0 - 10.0 * tr_xxz_xyyz[i] * tbe_0 - 6.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_yyz[i] * tbe_0 + 8.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xyzz[i] = 2.0 * tr_z_xyzz[i] + 4.0 * tr_xz_yzz[i] - 8.0 * tr_xz_xxyzz[i] * tke_0 - 10.0 * tr_xxz_xyzz[i] * tbe_0 - 6.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_yzz[i] * tbe_0 + 8.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_xzzz[i] = 2.0 * tr_z_xzzz[i] + 4.0 * tr_xz_zzz[i] - 8.0 * tr_xz_xxzzz[i] * tke_0 - 10.0 * tr_xxz_xzzz[i] * tbe_0 - 6.0 * tr_xxz_xzzz[i] * tke_0 + 4.0 * tr_xxz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_zzz[i] * tbe_0 + 8.0 * tr_xxxz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_yyyy[i] = 2.0 * tr_z_yyyy[i] - 8.0 * tr_xz_xyyyy[i] * tke_0 - 10.0 * tr_xxz_yyyy[i] * tbe_0 - 2.0 * tr_xxz_yyyy[i] * tke_0 + 4.0 * tr_xxz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_yyyz[i] = 2.0 * tr_z_yyyz[i] - 8.0 * tr_xz_xyyyz[i] * tke_0 - 10.0 * tr_xxz_yyyz[i] * tbe_0 - 2.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_yyzz[i] = 2.0 * tr_z_yyzz[i] - 8.0 * tr_xz_xyyzz[i] * tke_0 - 10.0 * tr_xxz_yyzz[i] * tbe_0 - 2.0 * tr_xxz_yyzz[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_yzzz[i] = 2.0 * tr_z_yzzz[i] - 8.0 * tr_xz_xyzzz[i] * tke_0 - 10.0 * tr_xxz_yzzz[i] * tbe_0 - 2.0 * tr_xxz_yzzz[i] * tke_0 + 4.0 * tr_xxz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xxz_zzzz[i] = 2.0 * tr_z_zzzz[i] - 8.0 * tr_xz_xzzzz[i] * tke_0 - 10.0 * tr_xxz_zzzz[i] * tbe_0 - 2.0 * tr_xxz_zzzz[i] * tke_0 + 4.0 * tr_xxz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 45-60 components of targeted buffer : FG

    auto tr_0_0_xx_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 45);

    auto tr_0_0_xx_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 46);

    auto tr_0_0_xx_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 47);

    auto tr_0_0_xx_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 48);

    auto tr_0_0_xx_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 49);

    auto tr_0_0_xx_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 50);

    auto tr_0_0_xx_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 51);

    auto tr_0_0_xx_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 52);

    auto tr_0_0_xx_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 53);

    auto tr_0_0_xx_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 54);

    auto tr_0_0_xx_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 55);

    auto tr_0_0_xx_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 56);

    auto tr_0_0_xx_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 57);

    auto tr_0_0_xx_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 58);

    auto tr_0_0_xx_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 59);

    #pragma omp simd aligned(tr_0_0_xx_xyy_xxxx, tr_0_0_xx_xyy_xxxy, tr_0_0_xx_xyy_xxxz, tr_0_0_xx_xyy_xxyy, tr_0_0_xx_xyy_xxyz, tr_0_0_xx_xyy_xxzz, tr_0_0_xx_xyy_xyyy, tr_0_0_xx_xyy_xyyz, tr_0_0_xx_xyy_xyzz, tr_0_0_xx_xyy_xzzz, tr_0_0_xx_xyy_yyyy, tr_0_0_xx_xyy_yyyz, tr_0_0_xx_xyy_yyzz, tr_0_0_xx_xyy_yzzz, tr_0_0_xx_xyy_zzzz, tr_xxxyy_xxxx, tr_xxxyy_xxxy, tr_xxxyy_xxxz, tr_xxxyy_xxyy, tr_xxxyy_xxyz, tr_xxxyy_xxzz, tr_xxxyy_xyyy, tr_xxxyy_xyyz, tr_xxxyy_xyzz, tr_xxxyy_xzzz, tr_xxxyy_yyyy, tr_xxxyy_yyyz, tr_xxxyy_yyzz, tr_xxxyy_yzzz, tr_xxxyy_zzzz, tr_xxyy_xxx, tr_xxyy_xxxxx, tr_xxyy_xxxxy, tr_xxyy_xxxxz, tr_xxyy_xxxyy, tr_xxyy_xxxyz, tr_xxyy_xxxzz, tr_xxyy_xxy, tr_xxyy_xxyyy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xxzzz, tr_xxyy_xyy, tr_xxyy_xyyyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_xzzzz, tr_xxyy_yyy, tr_xxyy_yyz, tr_xxyy_yzz, tr_xxyy_zzz, tr_xyy_xx, tr_xyy_xxxx, tr_xyy_xxxxxx, tr_xyy_xxxxxy, tr_xyy_xxxxxz, tr_xyy_xxxxyy, tr_xyy_xxxxyz, tr_xyy_xxxxzz, tr_xyy_xxxy, tr_xyy_xxxyyy, tr_xyy_xxxyyz, tr_xyy_xxxyzz, tr_xyy_xxxz, tr_xyy_xxxzzz, tr_xyy_xxyy, tr_xyy_xxyyyy, tr_xyy_xxyyyz, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxyzzz, tr_xyy_xxzz, tr_xyy_xxzzzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyz, tr_xyy_xyzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_yy, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_zz, tr_xyy_zzzz, tr_yy_xxx, tr_yy_xxxxx, tr_yy_xxxxy, tr_yy_xxxxz, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyz, tr_yy_yzz, tr_yy_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xyy_xxxx[i] = 8.0 * tr_yy_xxx[i] - 4.0 * tr_yy_xxxxx[i] * tke_0 + 12.0 * tr_xyy_xx[i] - 6.0 * tr_xyy_xxxx[i] * tbe_0 - 18.0 * tr_xyy_xxxx[i] * tke_0 + 4.0 * tr_xyy_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxyy_xxx[i] * tbe_0 + 8.0 * tr_xxyy_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xxxy[i] = 6.0 * tr_yy_xxy[i] - 4.0 * tr_yy_xxxxy[i] * tke_0 + 6.0 * tr_xyy_xy[i] - 6.0 * tr_xyy_xxxy[i] * tbe_0 - 14.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxyy_xxy[i] * tbe_0 + 8.0 * tr_xxyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xxxz[i] = 6.0 * tr_yy_xxz[i] - 4.0 * tr_yy_xxxxz[i] * tke_0 + 6.0 * tr_xyy_xz[i] - 6.0 * tr_xyy_xxxz[i] * tbe_0 - 14.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxyy_xxz[i] * tbe_0 + 8.0 * tr_xxyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xxyy[i] = 4.0 * tr_yy_xyy[i] - 4.0 * tr_yy_xxxyy[i] * tke_0 + 2.0 * tr_xyy_yy[i] - 6.0 * tr_xyy_xxyy[i] * tbe_0 - 10.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xyy[i] * tbe_0 + 8.0 * tr_xxyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xxyz[i] = 4.0 * tr_yy_xyz[i] - 4.0 * tr_yy_xxxyz[i] * tke_0 + 2.0 * tr_xyy_yz[i] - 6.0 * tr_xyy_xxyz[i] * tbe_0 - 10.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xyz[i] * tbe_0 + 8.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xxzz[i] = 4.0 * tr_yy_xzz[i] - 4.0 * tr_yy_xxxzz[i] * tke_0 + 2.0 * tr_xyy_zz[i] - 6.0 * tr_xyy_xxzz[i] * tbe_0 - 10.0 * tr_xyy_xxzz[i] * tke_0 + 4.0 * tr_xyy_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xzz[i] * tbe_0 + 8.0 * tr_xxyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xyyy[i] = 2.0 * tr_yy_yyy[i] - 4.0 * tr_yy_xxyyy[i] * tke_0 - 6.0 * tr_xyy_xyyy[i] * tbe_0 - 6.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_yyy[i] * tbe_0 + 8.0 * tr_xxyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xyyz[i] = 2.0 * tr_yy_yyz[i] - 4.0 * tr_yy_xxyyz[i] * tke_0 - 6.0 * tr_xyy_xyyz[i] * tbe_0 - 6.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_yyz[i] * tbe_0 + 8.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xyzz[i] = 2.0 * tr_yy_yzz[i] - 4.0 * tr_yy_xxyzz[i] * tke_0 - 6.0 * tr_xyy_xyzz[i] * tbe_0 - 6.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_yzz[i] * tbe_0 + 8.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_xzzz[i] = 2.0 * tr_yy_zzz[i] - 4.0 * tr_yy_xxzzz[i] * tke_0 - 6.0 * tr_xyy_xzzz[i] * tbe_0 - 6.0 * tr_xyy_xzzz[i] * tke_0 + 4.0 * tr_xyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_zzz[i] * tbe_0 + 8.0 * tr_xxyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_yyyy[i] = -4.0 * tr_yy_xyyyy[i] * tke_0 - 6.0 * tr_xyy_yyyy[i] * tbe_0 - 2.0 * tr_xyy_yyyy[i] * tke_0 + 4.0 * tr_xyy_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_yyyz[i] = -4.0 * tr_yy_xyyyz[i] * tke_0 - 6.0 * tr_xyy_yyyz[i] * tbe_0 - 2.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_yyzz[i] = -4.0 * tr_yy_xyyzz[i] * tke_0 - 6.0 * tr_xyy_yyzz[i] * tbe_0 - 2.0 * tr_xyy_yyzz[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_yzzz[i] = -4.0 * tr_yy_xyzzz[i] * tke_0 - 6.0 * tr_xyy_yzzz[i] * tbe_0 - 2.0 * tr_xyy_yzzz[i] * tke_0 + 4.0 * tr_xyy_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyy_zzzz[i] = -4.0 * tr_yy_xzzzz[i] * tke_0 - 6.0 * tr_xyy_zzzz[i] * tbe_0 - 2.0 * tr_xyy_zzzz[i] * tke_0 + 4.0 * tr_xyy_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 60-75 components of targeted buffer : FG

    auto tr_0_0_xx_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 60);

    auto tr_0_0_xx_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 61);

    auto tr_0_0_xx_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 62);

    auto tr_0_0_xx_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 63);

    auto tr_0_0_xx_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 64);

    auto tr_0_0_xx_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 65);

    auto tr_0_0_xx_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 66);

    auto tr_0_0_xx_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 67);

    auto tr_0_0_xx_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 68);

    auto tr_0_0_xx_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 69);

    auto tr_0_0_xx_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 70);

    auto tr_0_0_xx_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 71);

    auto tr_0_0_xx_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 72);

    auto tr_0_0_xx_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 73);

    auto tr_0_0_xx_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 74);

    #pragma omp simd aligned(tr_0_0_xx_xyz_xxxx, tr_0_0_xx_xyz_xxxy, tr_0_0_xx_xyz_xxxz, tr_0_0_xx_xyz_xxyy, tr_0_0_xx_xyz_xxyz, tr_0_0_xx_xyz_xxzz, tr_0_0_xx_xyz_xyyy, tr_0_0_xx_xyz_xyyz, tr_0_0_xx_xyz_xyzz, tr_0_0_xx_xyz_xzzz, tr_0_0_xx_xyz_yyyy, tr_0_0_xx_xyz_yyyz, tr_0_0_xx_xyz_yyzz, tr_0_0_xx_xyz_yzzz, tr_0_0_xx_xyz_zzzz, tr_xxxyz_xxxx, tr_xxxyz_xxxy, tr_xxxyz_xxxz, tr_xxxyz_xxyy, tr_xxxyz_xxyz, tr_xxxyz_xxzz, tr_xxxyz_xyyy, tr_xxxyz_xyyz, tr_xxxyz_xyzz, tr_xxxyz_xzzz, tr_xxxyz_yyyy, tr_xxxyz_yyyz, tr_xxxyz_yyzz, tr_xxxyz_yzzz, tr_xxxyz_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxx, tr_xxyz_xxxxy, tr_xxyz_xxxxz, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyz, tr_xxyz_yzz, tr_xxyz_zzz, tr_xyz_xx, tr_xyz_xxxx, tr_xyz_xxxxxx, tr_xyz_xxxxxy, tr_xyz_xxxxxz, tr_xyz_xxxxyy, tr_xyz_xxxxyz, tr_xyz_xxxxzz, tr_xyz_xxxy, tr_xyz_xxxyyy, tr_xyz_xxxyyz, tr_xyz_xxxyzz, tr_xyz_xxxz, tr_xyz_xxxzzz, tr_xyz_xxyy, tr_xyz_xxyyyy, tr_xyz_xxyyyz, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxyzzz, tr_xyz_xxzz, tr_xyz_xxzzzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_yy, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_zz, tr_xyz_zzzz, tr_yz_xxx, tr_yz_xxxxx, tr_yz_xxxxy, tr_yz_xxxxz, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyz, tr_yz_yzz, tr_yz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xyz_xxxx[i] = 8.0 * tr_yz_xxx[i] - 4.0 * tr_yz_xxxxx[i] * tke_0 + 12.0 * tr_xyz_xx[i] - 6.0 * tr_xyz_xxxx[i] * tbe_0 - 18.0 * tr_xyz_xxxx[i] * tke_0 + 4.0 * tr_xyz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxyz_xxx[i] * tbe_0 + 8.0 * tr_xxyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xxxy[i] = 6.0 * tr_yz_xxy[i] - 4.0 * tr_yz_xxxxy[i] * tke_0 + 6.0 * tr_xyz_xy[i] - 6.0 * tr_xyz_xxxy[i] * tbe_0 - 14.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_xxy[i] * tbe_0 + 8.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xxxz[i] = 6.0 * tr_yz_xxz[i] - 4.0 * tr_yz_xxxxz[i] * tke_0 + 6.0 * tr_xyz_xz[i] - 6.0 * tr_xyz_xxxz[i] * tbe_0 - 14.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_xxz[i] * tbe_0 + 8.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xxyy[i] = 4.0 * tr_yz_xyy[i] - 4.0 * tr_yz_xxxyy[i] * tke_0 + 2.0 * tr_xyz_yy[i] - 6.0 * tr_xyz_xxyy[i] * tbe_0 - 10.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xyy[i] * tbe_0 + 8.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xxyz[i] = 4.0 * tr_yz_xyz[i] - 4.0 * tr_yz_xxxyz[i] * tke_0 + 2.0 * tr_xyz_yz[i] - 6.0 * tr_xyz_xxyz[i] * tbe_0 - 10.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xyz[i] * tbe_0 + 8.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xxzz[i] = 4.0 * tr_yz_xzz[i] - 4.0 * tr_yz_xxxzz[i] * tke_0 + 2.0 * tr_xyz_zz[i] - 6.0 * tr_xyz_xxzz[i] * tbe_0 - 10.0 * tr_xyz_xxzz[i] * tke_0 + 4.0 * tr_xyz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xzz[i] * tbe_0 + 8.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xyyy[i] = 2.0 * tr_yz_yyy[i] - 4.0 * tr_yz_xxyyy[i] * tke_0 - 6.0 * tr_xyz_xyyy[i] * tbe_0 - 6.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_yyy[i] * tbe_0 + 8.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xyyz[i] = 2.0 * tr_yz_yyz[i] - 4.0 * tr_yz_xxyyz[i] * tke_0 - 6.0 * tr_xyz_xyyz[i] * tbe_0 - 6.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_yyz[i] * tbe_0 + 8.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xyzz[i] = 2.0 * tr_yz_yzz[i] - 4.0 * tr_yz_xxyzz[i] * tke_0 - 6.0 * tr_xyz_xyzz[i] * tbe_0 - 6.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_yzz[i] * tbe_0 + 8.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_xzzz[i] = 2.0 * tr_yz_zzz[i] - 4.0 * tr_yz_xxzzz[i] * tke_0 - 6.0 * tr_xyz_xzzz[i] * tbe_0 - 6.0 * tr_xyz_xzzz[i] * tke_0 + 4.0 * tr_xyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_zzz[i] * tbe_0 + 8.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_yyyy[i] = -4.0 * tr_yz_xyyyy[i] * tke_0 - 6.0 * tr_xyz_yyyy[i] * tbe_0 - 2.0 * tr_xyz_yyyy[i] * tke_0 + 4.0 * tr_xyz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_yyyz[i] = -4.0 * tr_yz_xyyyz[i] * tke_0 - 6.0 * tr_xyz_yyyz[i] * tbe_0 - 2.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_yyzz[i] = -4.0 * tr_yz_xyyzz[i] * tke_0 - 6.0 * tr_xyz_yyzz[i] * tbe_0 - 2.0 * tr_xyz_yyzz[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_yzzz[i] = -4.0 * tr_yz_xyzzz[i] * tke_0 - 6.0 * tr_xyz_yzzz[i] * tbe_0 - 2.0 * tr_xyz_yzzz[i] * tke_0 + 4.0 * tr_xyz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xyz_zzzz[i] = -4.0 * tr_yz_xzzzz[i] * tke_0 - 6.0 * tr_xyz_zzzz[i] * tbe_0 - 2.0 * tr_xyz_zzzz[i] * tke_0 + 4.0 * tr_xyz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 75-90 components of targeted buffer : FG

    auto tr_0_0_xx_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 75);

    auto tr_0_0_xx_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 76);

    auto tr_0_0_xx_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 77);

    auto tr_0_0_xx_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 78);

    auto tr_0_0_xx_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 79);

    auto tr_0_0_xx_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 80);

    auto tr_0_0_xx_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 81);

    auto tr_0_0_xx_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 82);

    auto tr_0_0_xx_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 83);

    auto tr_0_0_xx_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 84);

    auto tr_0_0_xx_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 85);

    auto tr_0_0_xx_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 86);

    auto tr_0_0_xx_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 87);

    auto tr_0_0_xx_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 88);

    auto tr_0_0_xx_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 89);

    #pragma omp simd aligned(tr_0_0_xx_xzz_xxxx, tr_0_0_xx_xzz_xxxy, tr_0_0_xx_xzz_xxxz, tr_0_0_xx_xzz_xxyy, tr_0_0_xx_xzz_xxyz, tr_0_0_xx_xzz_xxzz, tr_0_0_xx_xzz_xyyy, tr_0_0_xx_xzz_xyyz, tr_0_0_xx_xzz_xyzz, tr_0_0_xx_xzz_xzzz, tr_0_0_xx_xzz_yyyy, tr_0_0_xx_xzz_yyyz, tr_0_0_xx_xzz_yyzz, tr_0_0_xx_xzz_yzzz, tr_0_0_xx_xzz_zzzz, tr_xxxzz_xxxx, tr_xxxzz_xxxy, tr_xxxzz_xxxz, tr_xxxzz_xxyy, tr_xxxzz_xxyz, tr_xxxzz_xxzz, tr_xxxzz_xyyy, tr_xxxzz_xyyz, tr_xxxzz_xyzz, tr_xxxzz_xzzz, tr_xxxzz_yyyy, tr_xxxzz_yyyz, tr_xxxzz_yyzz, tr_xxxzz_yzzz, tr_xxxzz_zzzz, tr_xxzz_xxx, tr_xxzz_xxxxx, tr_xxzz_xxxxy, tr_xxzz_xxxxz, tr_xxzz_xxxyy, tr_xxzz_xxxyz, tr_xxzz_xxxzz, tr_xxzz_xxy, tr_xxzz_xxyyy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xxzzz, tr_xxzz_xyy, tr_xxzz_xyyyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_xzzzz, tr_xxzz_yyy, tr_xxzz_yyz, tr_xxzz_yzz, tr_xxzz_zzz, tr_xzz_xx, tr_xzz_xxxx, tr_xzz_xxxxxx, tr_xzz_xxxxxy, tr_xzz_xxxxxz, tr_xzz_xxxxyy, tr_xzz_xxxxyz, tr_xzz_xxxxzz, tr_xzz_xxxy, tr_xzz_xxxyyy, tr_xzz_xxxyyz, tr_xzz_xxxyzz, tr_xzz_xxxz, tr_xzz_xxxzzz, tr_xzz_xxyy, tr_xzz_xxyyyy, tr_xzz_xxyyyz, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxyzzz, tr_xzz_xxzz, tr_xzz_xxzzzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyz, tr_xzz_xyzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_yy, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_zz, tr_xzz_zzzz, tr_zz_xxx, tr_zz_xxxxx, tr_zz_xxxxy, tr_zz_xxxxz, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyz, tr_zz_yzz, tr_zz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_xzz_xxxx[i] = 8.0 * tr_zz_xxx[i] - 4.0 * tr_zz_xxxxx[i] * tke_0 + 12.0 * tr_xzz_xx[i] - 6.0 * tr_xzz_xxxx[i] * tbe_0 - 18.0 * tr_xzz_xxxx[i] * tke_0 + 4.0 * tr_xzz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xxzz_xxx[i] * tbe_0 + 8.0 * tr_xxzz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xxxy[i] = 6.0 * tr_zz_xxy[i] - 4.0 * tr_zz_xxxxy[i] * tke_0 + 6.0 * tr_xzz_xy[i] - 6.0 * tr_xzz_xxxy[i] * tbe_0 - 14.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xxzz_xxy[i] * tbe_0 + 8.0 * tr_xxzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xxxz[i] = 6.0 * tr_zz_xxz[i] - 4.0 * tr_zz_xxxxz[i] * tke_0 + 6.0 * tr_xzz_xz[i] - 6.0 * tr_xzz_xxxz[i] * tbe_0 - 14.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xxzz_xxz[i] * tbe_0 + 8.0 * tr_xxzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xxyy[i] = 4.0 * tr_zz_xyy[i] - 4.0 * tr_zz_xxxyy[i] * tke_0 + 2.0 * tr_xzz_yy[i] - 6.0 * tr_xzz_xxyy[i] * tbe_0 - 10.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xyy[i] * tbe_0 + 8.0 * tr_xxzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xxyz[i] = 4.0 * tr_zz_xyz[i] - 4.0 * tr_zz_xxxyz[i] * tke_0 + 2.0 * tr_xzz_yz[i] - 6.0 * tr_xzz_xxyz[i] * tbe_0 - 10.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xyz[i] * tbe_0 + 8.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xxzz[i] = 4.0 * tr_zz_xzz[i] - 4.0 * tr_zz_xxxzz[i] * tke_0 + 2.0 * tr_xzz_zz[i] - 6.0 * tr_xzz_xxzz[i] * tbe_0 - 10.0 * tr_xzz_xxzz[i] * tke_0 + 4.0 * tr_xzz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xzz[i] * tbe_0 + 8.0 * tr_xxzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xyyy[i] = 2.0 * tr_zz_yyy[i] - 4.0 * tr_zz_xxyyy[i] * tke_0 - 6.0 * tr_xzz_xyyy[i] * tbe_0 - 6.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_yyy[i] * tbe_0 + 8.0 * tr_xxzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xyyz[i] = 2.0 * tr_zz_yyz[i] - 4.0 * tr_zz_xxyyz[i] * tke_0 - 6.0 * tr_xzz_xyyz[i] * tbe_0 - 6.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_yyz[i] * tbe_0 + 8.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xyzz[i] = 2.0 * tr_zz_yzz[i] - 4.0 * tr_zz_xxyzz[i] * tke_0 - 6.0 * tr_xzz_xyzz[i] * tbe_0 - 6.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_yzz[i] * tbe_0 + 8.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_xzzz[i] = 2.0 * tr_zz_zzz[i] - 4.0 * tr_zz_xxzzz[i] * tke_0 - 6.0 * tr_xzz_xzzz[i] * tbe_0 - 6.0 * tr_xzz_xzzz[i] * tke_0 + 4.0 * tr_xzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_zzz[i] * tbe_0 + 8.0 * tr_xxzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_yyyy[i] = -4.0 * tr_zz_xyyyy[i] * tke_0 - 6.0 * tr_xzz_yyyy[i] * tbe_0 - 2.0 * tr_xzz_yyyy[i] * tke_0 + 4.0 * tr_xzz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_yyyz[i] = -4.0 * tr_zz_xyyyz[i] * tke_0 - 6.0 * tr_xzz_yyyz[i] * tbe_0 - 2.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_yyzz[i] = -4.0 * tr_zz_xyyzz[i] * tke_0 - 6.0 * tr_xzz_yyzz[i] * tbe_0 - 2.0 * tr_xzz_yyzz[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_yzzz[i] = -4.0 * tr_zz_xyzzz[i] * tke_0 - 6.0 * tr_xzz_yzzz[i] * tbe_0 - 2.0 * tr_xzz_yzzz[i] * tke_0 + 4.0 * tr_xzz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_xzz_zzzz[i] = -4.0 * tr_zz_xzzzz[i] * tke_0 - 6.0 * tr_xzz_zzzz[i] * tbe_0 - 2.0 * tr_xzz_zzzz[i] * tke_0 + 4.0 * tr_xzz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 90-105 components of targeted buffer : FG

    auto tr_0_0_xx_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 90);

    auto tr_0_0_xx_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 91);

    auto tr_0_0_xx_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 92);

    auto tr_0_0_xx_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 93);

    auto tr_0_0_xx_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 94);

    auto tr_0_0_xx_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 95);

    auto tr_0_0_xx_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 96);

    auto tr_0_0_xx_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 97);

    auto tr_0_0_xx_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 98);

    auto tr_0_0_xx_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 99);

    auto tr_0_0_xx_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 100);

    auto tr_0_0_xx_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 101);

    auto tr_0_0_xx_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 102);

    auto tr_0_0_xx_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 103);

    auto tr_0_0_xx_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 104);

    #pragma omp simd aligned(tr_0_0_xx_yyy_xxxx, tr_0_0_xx_yyy_xxxy, tr_0_0_xx_yyy_xxxz, tr_0_0_xx_yyy_xxyy, tr_0_0_xx_yyy_xxyz, tr_0_0_xx_yyy_xxzz, tr_0_0_xx_yyy_xyyy, tr_0_0_xx_yyy_xyyz, tr_0_0_xx_yyy_xyzz, tr_0_0_xx_yyy_xzzz, tr_0_0_xx_yyy_yyyy, tr_0_0_xx_yyy_yyyz, tr_0_0_xx_yyy_yyzz, tr_0_0_xx_yyy_yzzz, tr_0_0_xx_yyy_zzzz, tr_xxyyy_xxxx, tr_xxyyy_xxxy, tr_xxyyy_xxxz, tr_xxyyy_xxyy, tr_xxyyy_xxyz, tr_xxyyy_xxzz, tr_xxyyy_xyyy, tr_xxyyy_xyyz, tr_xxyyy_xyzz, tr_xxyyy_xzzz, tr_xxyyy_yyyy, tr_xxyyy_yyyz, tr_xxyyy_yyzz, tr_xxyyy_yzzz, tr_xxyyy_zzzz, tr_xyyy_xxx, tr_xyyy_xxxxx, tr_xyyy_xxxxy, tr_xyyy_xxxxz, tr_xyyy_xxxyy, tr_xyyy_xxxyz, tr_xyyy_xxxzz, tr_xyyy_xxy, tr_xyyy_xxyyy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xxzzz, tr_xyyy_xyy, tr_xyyy_xyyyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_xzzzz, tr_xyyy_yyy, tr_xyyy_yyz, tr_xyyy_yzz, tr_xyyy_zzz, tr_yyy_xx, tr_yyy_xxxx, tr_yyy_xxxxxx, tr_yyy_xxxxxy, tr_yyy_xxxxxz, tr_yyy_xxxxyy, tr_yyy_xxxxyz, tr_yyy_xxxxzz, tr_yyy_xxxy, tr_yyy_xxxyyy, tr_yyy_xxxyyz, tr_yyy_xxxyzz, tr_yyy_xxxz, tr_yyy_xxxzzz, tr_yyy_xxyy, tr_yyy_xxyyyy, tr_yyy_xxyyyz, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxyzzz, tr_yyy_xxzz, tr_yyy_xxzzzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyz, tr_yyy_xyzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_yy, tr_yyy_yyyy, tr_yyy_yyyz, tr_yyy_yyzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_zz, tr_yyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_yyy_xxxx[i] = 12.0 * tr_yyy_xx[i] - 2.0 * tr_yyy_xxxx[i] * tbe_0 - 18.0 * tr_yyy_xxxx[i] * tke_0 + 4.0 * tr_yyy_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xyyy_xxx[i] * tbe_0 + 8.0 * tr_xyyy_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xxxy[i] = 6.0 * tr_yyy_xy[i] - 2.0 * tr_yyy_xxxy[i] * tbe_0 - 14.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xyyy_xxy[i] * tbe_0 + 8.0 * tr_xyyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xxxz[i] = 6.0 * tr_yyy_xz[i] - 2.0 * tr_yyy_xxxz[i] * tbe_0 - 14.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xyyy_xxz[i] * tbe_0 + 8.0 * tr_xyyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xxyy[i] = 2.0 * tr_yyy_yy[i] - 2.0 * tr_yyy_xxyy[i] * tbe_0 - 10.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xyy[i] * tbe_0 + 8.0 * tr_xyyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xxyz[i] = 2.0 * tr_yyy_yz[i] - 2.0 * tr_yyy_xxyz[i] * tbe_0 - 10.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xyz[i] * tbe_0 + 8.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xxzz[i] = 2.0 * tr_yyy_zz[i] - 2.0 * tr_yyy_xxzz[i] * tbe_0 - 10.0 * tr_yyy_xxzz[i] * tke_0 + 4.0 * tr_yyy_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xzz[i] * tbe_0 + 8.0 * tr_xyyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xyyy[i] = -2.0 * tr_yyy_xyyy[i] * tbe_0 - 6.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_yyy[i] * tbe_0 + 8.0 * tr_xyyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xyyz[i] = -2.0 * tr_yyy_xyyz[i] * tbe_0 - 6.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_yyz[i] * tbe_0 + 8.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xyzz[i] = -2.0 * tr_yyy_xyzz[i] * tbe_0 - 6.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_yzz[i] * tbe_0 + 8.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_xzzz[i] = -2.0 * tr_yyy_xzzz[i] * tbe_0 - 6.0 * tr_yyy_xzzz[i] * tke_0 + 4.0 * tr_yyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_zzz[i] * tbe_0 + 8.0 * tr_xyyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_yyyy[i] = -2.0 * tr_yyy_yyyy[i] * tbe_0 - 2.0 * tr_yyy_yyyy[i] * tke_0 + 4.0 * tr_yyy_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_yyyz[i] = -2.0 * tr_yyy_yyyz[i] * tbe_0 - 2.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_yyzz[i] = -2.0 * tr_yyy_yyzz[i] * tbe_0 - 2.0 * tr_yyy_yyzz[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_yzzz[i] = -2.0 * tr_yyy_yzzz[i] * tbe_0 - 2.0 * tr_yyy_yzzz[i] * tke_0 + 4.0 * tr_yyy_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyy_zzzz[i] = -2.0 * tr_yyy_zzzz[i] * tbe_0 - 2.0 * tr_yyy_zzzz[i] * tke_0 + 4.0 * tr_yyy_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 105-120 components of targeted buffer : FG

    auto tr_0_0_xx_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 105);

    auto tr_0_0_xx_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 106);

    auto tr_0_0_xx_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 107);

    auto tr_0_0_xx_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 108);

    auto tr_0_0_xx_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 109);

    auto tr_0_0_xx_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 110);

    auto tr_0_0_xx_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 111);

    auto tr_0_0_xx_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 112);

    auto tr_0_0_xx_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 113);

    auto tr_0_0_xx_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 114);

    auto tr_0_0_xx_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 115);

    auto tr_0_0_xx_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 116);

    auto tr_0_0_xx_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 117);

    auto tr_0_0_xx_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 118);

    auto tr_0_0_xx_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 119);

    #pragma omp simd aligned(tr_0_0_xx_yyz_xxxx, tr_0_0_xx_yyz_xxxy, tr_0_0_xx_yyz_xxxz, tr_0_0_xx_yyz_xxyy, tr_0_0_xx_yyz_xxyz, tr_0_0_xx_yyz_xxzz, tr_0_0_xx_yyz_xyyy, tr_0_0_xx_yyz_xyyz, tr_0_0_xx_yyz_xyzz, tr_0_0_xx_yyz_xzzz, tr_0_0_xx_yyz_yyyy, tr_0_0_xx_yyz_yyyz, tr_0_0_xx_yyz_yyzz, tr_0_0_xx_yyz_yzzz, tr_0_0_xx_yyz_zzzz, tr_xxyyz_xxxx, tr_xxyyz_xxxy, tr_xxyyz_xxxz, tr_xxyyz_xxyy, tr_xxyyz_xxyz, tr_xxyyz_xxzz, tr_xxyyz_xyyy, tr_xxyyz_xyyz, tr_xxyyz_xyzz, tr_xxyyz_xzzz, tr_xxyyz_yyyy, tr_xxyyz_yyyz, tr_xxyyz_yyzz, tr_xxyyz_yzzz, tr_xxyyz_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxx, tr_xyyz_xxxxy, tr_xyyz_xxxxz, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyz, tr_xyyz_yzz, tr_xyyz_zzz, tr_yyz_xx, tr_yyz_xxxx, tr_yyz_xxxxxx, tr_yyz_xxxxxy, tr_yyz_xxxxxz, tr_yyz_xxxxyy, tr_yyz_xxxxyz, tr_yyz_xxxxzz, tr_yyz_xxxy, tr_yyz_xxxyyy, tr_yyz_xxxyyz, tr_yyz_xxxyzz, tr_yyz_xxxz, tr_yyz_xxxzzz, tr_yyz_xxyy, tr_yyz_xxyyyy, tr_yyz_xxyyyz, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxyzzz, tr_yyz_xxzz, tr_yyz_xxzzzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyz, tr_yyz_xyzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_yy, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_zz, tr_yyz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_yyz_xxxx[i] = 12.0 * tr_yyz_xx[i] - 2.0 * tr_yyz_xxxx[i] * tbe_0 - 18.0 * tr_yyz_xxxx[i] * tke_0 + 4.0 * tr_yyz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xyyz_xxx[i] * tbe_0 + 8.0 * tr_xyyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xxxy[i] = 6.0 * tr_yyz_xy[i] - 2.0 * tr_yyz_xxxy[i] * tbe_0 - 14.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_xxy[i] * tbe_0 + 8.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xxxz[i] = 6.0 * tr_yyz_xz[i] - 2.0 * tr_yyz_xxxz[i] * tbe_0 - 14.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_xxz[i] * tbe_0 + 8.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xxyy[i] = 2.0 * tr_yyz_yy[i] - 2.0 * tr_yyz_xxyy[i] * tbe_0 - 10.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xyy[i] * tbe_0 + 8.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xxyz[i] = 2.0 * tr_yyz_yz[i] - 2.0 * tr_yyz_xxyz[i] * tbe_0 - 10.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xyz[i] * tbe_0 + 8.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xxzz[i] = 2.0 * tr_yyz_zz[i] - 2.0 * tr_yyz_xxzz[i] * tbe_0 - 10.0 * tr_yyz_xxzz[i] * tke_0 + 4.0 * tr_yyz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xzz[i] * tbe_0 + 8.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xyyy[i] = -2.0 * tr_yyz_xyyy[i] * tbe_0 - 6.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_yyy[i] * tbe_0 + 8.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xyyz[i] = -2.0 * tr_yyz_xyyz[i] * tbe_0 - 6.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_yyz[i] * tbe_0 + 8.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xyzz[i] = -2.0 * tr_yyz_xyzz[i] * tbe_0 - 6.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_yzz[i] * tbe_0 + 8.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_xzzz[i] = -2.0 * tr_yyz_xzzz[i] * tbe_0 - 6.0 * tr_yyz_xzzz[i] * tke_0 + 4.0 * tr_yyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_zzz[i] * tbe_0 + 8.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_yyyy[i] = -2.0 * tr_yyz_yyyy[i] * tbe_0 - 2.0 * tr_yyz_yyyy[i] * tke_0 + 4.0 * tr_yyz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_yyyz[i] = -2.0 * tr_yyz_yyyz[i] * tbe_0 - 2.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_yyzz[i] = -2.0 * tr_yyz_yyzz[i] * tbe_0 - 2.0 * tr_yyz_yyzz[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_yzzz[i] = -2.0 * tr_yyz_yzzz[i] * tbe_0 - 2.0 * tr_yyz_yzzz[i] * tke_0 + 4.0 * tr_yyz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yyz_zzzz[i] = -2.0 * tr_yyz_zzzz[i] * tbe_0 - 2.0 * tr_yyz_zzzz[i] * tke_0 + 4.0 * tr_yyz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 120-135 components of targeted buffer : FG

    auto tr_0_0_xx_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 120);

    auto tr_0_0_xx_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 121);

    auto tr_0_0_xx_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 122);

    auto tr_0_0_xx_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 123);

    auto tr_0_0_xx_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 124);

    auto tr_0_0_xx_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 125);

    auto tr_0_0_xx_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 126);

    auto tr_0_0_xx_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 127);

    auto tr_0_0_xx_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 128);

    auto tr_0_0_xx_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 129);

    auto tr_0_0_xx_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 130);

    auto tr_0_0_xx_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 131);

    auto tr_0_0_xx_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 132);

    auto tr_0_0_xx_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 133);

    auto tr_0_0_xx_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 134);

    #pragma omp simd aligned(tr_0_0_xx_yzz_xxxx, tr_0_0_xx_yzz_xxxy, tr_0_0_xx_yzz_xxxz, tr_0_0_xx_yzz_xxyy, tr_0_0_xx_yzz_xxyz, tr_0_0_xx_yzz_xxzz, tr_0_0_xx_yzz_xyyy, tr_0_0_xx_yzz_xyyz, tr_0_0_xx_yzz_xyzz, tr_0_0_xx_yzz_xzzz, tr_0_0_xx_yzz_yyyy, tr_0_0_xx_yzz_yyyz, tr_0_0_xx_yzz_yyzz, tr_0_0_xx_yzz_yzzz, tr_0_0_xx_yzz_zzzz, tr_xxyzz_xxxx, tr_xxyzz_xxxy, tr_xxyzz_xxxz, tr_xxyzz_xxyy, tr_xxyzz_xxyz, tr_xxyzz_xxzz, tr_xxyzz_xyyy, tr_xxyzz_xyyz, tr_xxyzz_xyzz, tr_xxyzz_xzzz, tr_xxyzz_yyyy, tr_xxyzz_yyyz, tr_xxyzz_yyzz, tr_xxyzz_yzzz, tr_xxyzz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxx, tr_xyzz_xxxxy, tr_xyzz_xxxxz, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyz, tr_xyzz_yzz, tr_xyzz_zzz, tr_yzz_xx, tr_yzz_xxxx, tr_yzz_xxxxxx, tr_yzz_xxxxxy, tr_yzz_xxxxxz, tr_yzz_xxxxyy, tr_yzz_xxxxyz, tr_yzz_xxxxzz, tr_yzz_xxxy, tr_yzz_xxxyyy, tr_yzz_xxxyyz, tr_yzz_xxxyzz, tr_yzz_xxxz, tr_yzz_xxxzzz, tr_yzz_xxyy, tr_yzz_xxyyyy, tr_yzz_xxyyyz, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxyzzz, tr_yzz_xxzz, tr_yzz_xxzzzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyz, tr_yzz_xyzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_yy, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_zz, tr_yzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_yzz_xxxx[i] = 12.0 * tr_yzz_xx[i] - 2.0 * tr_yzz_xxxx[i] * tbe_0 - 18.0 * tr_yzz_xxxx[i] * tke_0 + 4.0 * tr_yzz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xyzz_xxx[i] * tbe_0 + 8.0 * tr_xyzz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xxxy[i] = 6.0 * tr_yzz_xy[i] - 2.0 * tr_yzz_xxxy[i] * tbe_0 - 14.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_xxy[i] * tbe_0 + 8.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xxxz[i] = 6.0 * tr_yzz_xz[i] - 2.0 * tr_yzz_xxxz[i] * tbe_0 - 14.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_xxz[i] * tbe_0 + 8.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xxyy[i] = 2.0 * tr_yzz_yy[i] - 2.0 * tr_yzz_xxyy[i] * tbe_0 - 10.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xyy[i] * tbe_0 + 8.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xxyz[i] = 2.0 * tr_yzz_yz[i] - 2.0 * tr_yzz_xxyz[i] * tbe_0 - 10.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xyz[i] * tbe_0 + 8.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xxzz[i] = 2.0 * tr_yzz_zz[i] - 2.0 * tr_yzz_xxzz[i] * tbe_0 - 10.0 * tr_yzz_xxzz[i] * tke_0 + 4.0 * tr_yzz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xzz[i] * tbe_0 + 8.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xyyy[i] = -2.0 * tr_yzz_xyyy[i] * tbe_0 - 6.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_yyy[i] * tbe_0 + 8.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xyyz[i] = -2.0 * tr_yzz_xyyz[i] * tbe_0 - 6.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_yyz[i] * tbe_0 + 8.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xyzz[i] = -2.0 * tr_yzz_xyzz[i] * tbe_0 - 6.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_yzz[i] * tbe_0 + 8.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_xzzz[i] = -2.0 * tr_yzz_xzzz[i] * tbe_0 - 6.0 * tr_yzz_xzzz[i] * tke_0 + 4.0 * tr_yzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_zzz[i] * tbe_0 + 8.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_yyyy[i] = -2.0 * tr_yzz_yyyy[i] * tbe_0 - 2.0 * tr_yzz_yyyy[i] * tke_0 + 4.0 * tr_yzz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_yyyz[i] = -2.0 * tr_yzz_yyyz[i] * tbe_0 - 2.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_yyzz[i] = -2.0 * tr_yzz_yyzz[i] * tbe_0 - 2.0 * tr_yzz_yyzz[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_yzzz[i] = -2.0 * tr_yzz_yzzz[i] * tbe_0 - 2.0 * tr_yzz_yzzz[i] * tke_0 + 4.0 * tr_yzz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_yzz_zzzz[i] = -2.0 * tr_yzz_zzzz[i] * tbe_0 - 2.0 * tr_yzz_zzzz[i] * tke_0 + 4.0 * tr_yzz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 135-150 components of targeted buffer : FG

    auto tr_0_0_xx_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 135);

    auto tr_0_0_xx_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 136);

    auto tr_0_0_xx_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 137);

    auto tr_0_0_xx_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 138);

    auto tr_0_0_xx_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 139);

    auto tr_0_0_xx_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 140);

    auto tr_0_0_xx_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 141);

    auto tr_0_0_xx_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 142);

    auto tr_0_0_xx_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 143);

    auto tr_0_0_xx_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 144);

    auto tr_0_0_xx_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 145);

    auto tr_0_0_xx_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 146);

    auto tr_0_0_xx_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 147);

    auto tr_0_0_xx_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 148);

    auto tr_0_0_xx_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 149);

    #pragma omp simd aligned(tr_0_0_xx_zzz_xxxx, tr_0_0_xx_zzz_xxxy, tr_0_0_xx_zzz_xxxz, tr_0_0_xx_zzz_xxyy, tr_0_0_xx_zzz_xxyz, tr_0_0_xx_zzz_xxzz, tr_0_0_xx_zzz_xyyy, tr_0_0_xx_zzz_xyyz, tr_0_0_xx_zzz_xyzz, tr_0_0_xx_zzz_xzzz, tr_0_0_xx_zzz_yyyy, tr_0_0_xx_zzz_yyyz, tr_0_0_xx_zzz_yyzz, tr_0_0_xx_zzz_yzzz, tr_0_0_xx_zzz_zzzz, tr_xxzzz_xxxx, tr_xxzzz_xxxy, tr_xxzzz_xxxz, tr_xxzzz_xxyy, tr_xxzzz_xxyz, tr_xxzzz_xxzz, tr_xxzzz_xyyy, tr_xxzzz_xyyz, tr_xxzzz_xyzz, tr_xxzzz_xzzz, tr_xxzzz_yyyy, tr_xxzzz_yyyz, tr_xxzzz_yyzz, tr_xxzzz_yzzz, tr_xxzzz_zzzz, tr_xzzz_xxx, tr_xzzz_xxxxx, tr_xzzz_xxxxy, tr_xzzz_xxxxz, tr_xzzz_xxxyy, tr_xzzz_xxxyz, tr_xzzz_xxxzz, tr_xzzz_xxy, tr_xzzz_xxyyy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xxzzz, tr_xzzz_xyy, tr_xzzz_xyyyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_xzzzz, tr_xzzz_yyy, tr_xzzz_yyz, tr_xzzz_yzz, tr_xzzz_zzz, tr_zzz_xx, tr_zzz_xxxx, tr_zzz_xxxxxx, tr_zzz_xxxxxy, tr_zzz_xxxxxz, tr_zzz_xxxxyy, tr_zzz_xxxxyz, tr_zzz_xxxxzz, tr_zzz_xxxy, tr_zzz_xxxyyy, tr_zzz_xxxyyz, tr_zzz_xxxyzz, tr_zzz_xxxz, tr_zzz_xxxzzz, tr_zzz_xxyy, tr_zzz_xxyyyy, tr_zzz_xxyyyz, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxyzzz, tr_zzz_xxzz, tr_zzz_xxzzzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyz, tr_zzz_xyzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_yy, tr_zzz_yyyy, tr_zzz_yyyz, tr_zzz_yyzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_zz, tr_zzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xx_zzz_xxxx[i] = 12.0 * tr_zzz_xx[i] - 2.0 * tr_zzz_xxxx[i] * tbe_0 - 18.0 * tr_zzz_xxxx[i] * tke_0 + 4.0 * tr_zzz_xxxxxx[i] * tke_0 * tke_0 - 16.0 * tr_xzzz_xxx[i] * tbe_0 + 8.0 * tr_xzzz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xxxy[i] = 6.0 * tr_zzz_xy[i] - 2.0 * tr_zzz_xxxy[i] * tbe_0 - 14.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxxxy[i] * tke_0 * tke_0 - 12.0 * tr_xzzz_xxy[i] * tbe_0 + 8.0 * tr_xzzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xxxz[i] = 6.0 * tr_zzz_xz[i] - 2.0 * tr_zzz_xxxz[i] * tbe_0 - 14.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxxxz[i] * tke_0 * tke_0 - 12.0 * tr_xzzz_xxz[i] * tbe_0 + 8.0 * tr_xzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xxyy[i] = 2.0 * tr_zzz_yy[i] - 2.0 * tr_zzz_xxyy[i] * tbe_0 - 10.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxxxyy[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xyy[i] * tbe_0 + 8.0 * tr_xzzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xxyz[i] = 2.0 * tr_zzz_yz[i] - 2.0 * tr_zzz_xxyz[i] * tbe_0 - 10.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxxxyz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xyz[i] * tbe_0 + 8.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xxzz[i] = 2.0 * tr_zzz_zz[i] - 2.0 * tr_zzz_xxzz[i] * tbe_0 - 10.0 * tr_zzz_xxzz[i] * tke_0 + 4.0 * tr_zzz_xxxxzz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xzz[i] * tbe_0 + 8.0 * tr_xzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xyyy[i] = -2.0 * tr_zzz_xyyy[i] * tbe_0 - 6.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_yyy[i] * tbe_0 + 8.0 * tr_xzzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xyyz[i] = -2.0 * tr_zzz_xyyz[i] * tbe_0 - 6.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_yyz[i] * tbe_0 + 8.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xyzz[i] = -2.0 * tr_zzz_xyzz[i] * tbe_0 - 6.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_yzz[i] * tbe_0 + 8.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_xzzz[i] = -2.0 * tr_zzz_xzzz[i] * tbe_0 - 6.0 * tr_zzz_xzzz[i] * tke_0 + 4.0 * tr_zzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_zzz[i] * tbe_0 + 8.0 * tr_xzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_yyyy[i] = -2.0 * tr_zzz_yyyy[i] * tbe_0 - 2.0 * tr_zzz_yyyy[i] * tke_0 + 4.0 * tr_zzz_xxyyyy[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_yyyz[i] = -2.0 * tr_zzz_yyyz[i] * tbe_0 - 2.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_xxyyyz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_yyzz[i] = -2.0 * tr_zzz_yyzz[i] * tbe_0 - 2.0 * tr_zzz_yyzz[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_yzzz[i] = -2.0 * tr_zzz_yzzz[i] * tbe_0 - 2.0 * tr_zzz_yzzz[i] * tke_0 + 4.0 * tr_zzz_xxyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xx_zzz_zzzz[i] = -2.0 * tr_zzz_zzzz[i] * tbe_0 - 2.0 * tr_zzz_zzzz[i] * tke_0 + 4.0 * tr_zzz_xxzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 150-165 components of targeted buffer : FG

    auto tr_0_0_xy_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg + 150);

    auto tr_0_0_xy_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 151);

    auto tr_0_0_xy_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 152);

    auto tr_0_0_xy_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 153);

    auto tr_0_0_xy_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 154);

    auto tr_0_0_xy_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 155);

    auto tr_0_0_xy_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 156);

    auto tr_0_0_xy_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 157);

    auto tr_0_0_xy_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 158);

    auto tr_0_0_xy_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 159);

    auto tr_0_0_xy_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 160);

    auto tr_0_0_xy_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 161);

    auto tr_0_0_xy_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 162);

    auto tr_0_0_xy_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 163);

    auto tr_0_0_xy_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 164);

    #pragma omp simd aligned(tr_0_0_xy_xxx_xxxx, tr_0_0_xy_xxx_xxxy, tr_0_0_xy_xxx_xxxz, tr_0_0_xy_xxx_xxyy, tr_0_0_xy_xxx_xxyz, tr_0_0_xy_xxx_xxzz, tr_0_0_xy_xxx_xyyy, tr_0_0_xy_xxx_xyyz, tr_0_0_xy_xxx_xyzz, tr_0_0_xy_xxx_xzzz, tr_0_0_xy_xxx_yyyy, tr_0_0_xy_xxx_yyyz, tr_0_0_xy_xxx_yyzz, tr_0_0_xy_xxx_yzzz, tr_0_0_xy_xxx_zzzz, tr_xx_xxx, tr_xx_xxxxy, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_yyy, tr_xx_yyyyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xxx_xx, tr_xxx_xxxx, tr_xxx_xxxxxy, tr_xxx_xxxxyy, tr_xxx_xxxxyz, tr_xxx_xxxy, tr_xxx_xxxyyy, tr_xxx_xxxyyz, tr_xxx_xxxyzz, tr_xxx_xxxz, tr_xxx_xxyy, tr_xxx_xxyyyy, tr_xxx_xxyyyz, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxyzzz, tr_xxx_xxzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyyyy, tr_xxx_xyyyyz, tr_xxx_xyyyzz, tr_xxx_xyyz, tr_xxx_xyyzzz, tr_xxx_xyzz, tr_xxx_xyzzzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_yy, tr_xxx_yyyy, tr_xxx_yyyz, tr_xxx_yyzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_zz, tr_xxxx_xxx, tr_xxxx_xxxxy, tr_xxxx_xxxyy, tr_xxxx_xxxyz, tr_xxxx_xxy, tr_xxxx_xxyyy, tr_xxxx_xxyyz, tr_xxxx_xxyzz, tr_xxxx_xxz, tr_xxxx_xyy, tr_xxxx_xyyyy, tr_xxxx_xyyyz, tr_xxxx_xyyzz, tr_xxxx_xyz, tr_xxxx_xyzzz, tr_xxxx_xzz, tr_xxxx_yyy, tr_xxxx_yyyyy, tr_xxxx_yyyyz, tr_xxxx_yyyzz, tr_xxxx_yyz, tr_xxxx_yyzzz, tr_xxxx_yzz, tr_xxxx_yzzzz, tr_xxxx_zzz, tr_xxxxy_xxxx, tr_xxxxy_xxxy, tr_xxxxy_xxxz, tr_xxxxy_xxyy, tr_xxxxy_xxyz, tr_xxxxy_xxzz, tr_xxxxy_xyyy, tr_xxxxy_xyyz, tr_xxxxy_xyzz, tr_xxxxy_xzzz, tr_xxxxy_yyyy, tr_xxxxy_yyyz, tr_xxxxy_yyzz, tr_xxxxy_yzzz, tr_xxxxy_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxx, tr_xxxy_xxxxy, tr_xxxy_xxxxz, tr_xxxy_xxxyy, tr_xxxy_xxxyz, tr_xxxy_xxxzz, tr_xxxy_xxy, tr_xxxy_xxyyy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xxzzz, tr_xxxy_xyy, tr_xxxy_xyyyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_xzzzz, tr_xxxy_yyy, tr_xxxy_yyz, tr_xxxy_yzz, tr_xxxy_zzz, tr_xxy_xxxx, tr_xxy_xxxy, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyz, tr_xxy_xxzz, tr_xxy_xyyy, tr_xxy_xyyz, tr_xxy_xyzz, tr_xxy_xzzz, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yzzz, tr_xxy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xxx_xxxx[i] = -6.0 * tr_xx_xxxxy[i] * tke_0 - 6.0 * tr_xxy_xxxx[i] * tbe_0 - 8.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xxx[i] * tbe_0 + 4.0 * tr_xxxy_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xxxy[i] = 3.0 * tr_xx_xxx[i] - 6.0 * tr_xx_xxxyy[i] * tke_0 - 6.0 * tr_xxy_xxxy[i] * tbe_0 + 3.0 * tr_xxx_xx[i] - 6.0 * tr_xxx_xxyy[i] * tke_0 - 2.0 * tr_xxx_xxxx[i] * tke_0 + 4.0 * tr_xxx_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xxxy_xxy[i] * tbe_0 + 4.0 * tr_xxxy_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xxx[i] * tbe_0 + 4.0 * tr_xxxx_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xxxz[i] = -6.0 * tr_xx_xxxyz[i] * tke_0 - 6.0 * tr_xxy_xxxz[i] * tbe_0 - 6.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxxy_xxz[i] * tbe_0 + 4.0 * tr_xxxy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xxyy[i] = 6.0 * tr_xx_xxy[i] - 6.0 * tr_xx_xxyyy[i] * tke_0 - 6.0 * tr_xxy_xxyy[i] * tbe_0 + 4.0 * tr_xxx_xy[i] - 4.0 * tr_xxx_xyyy[i] * tke_0 - 4.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xyy[i] * tbe_0 + 4.0 * tr_xxxy_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_xxy[i] * tbe_0 + 4.0 * tr_xxxx_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xxyz[i] = 3.0 * tr_xx_xxz[i] - 6.0 * tr_xx_xxyyz[i] * tke_0 - 6.0 * tr_xxy_xxyz[i] * tbe_0 + 2.0 * tr_xxx_xz[i] - 4.0 * tr_xxx_xyyz[i] * tke_0 - 2.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xyz[i] * tbe_0 + 4.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xxz[i] * tbe_0 + 4.0 * tr_xxxx_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xxzz[i] = -6.0 * tr_xx_xxyzz[i] * tke_0 - 6.0 * tr_xxy_xxzz[i] * tbe_0 - 4.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xzz[i] * tbe_0 + 4.0 * tr_xxxy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xyyy[i] = 9.0 * tr_xx_xyy[i] - 6.0 * tr_xx_xyyyy[i] * tke_0 - 6.0 * tr_xxy_xyyy[i] * tbe_0 + 3.0 * tr_xxx_yy[i] - 2.0 * tr_xxx_yyyy[i] * tke_0 - 6.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xxxy_yyy[i] * tbe_0 + 4.0 * tr_xxxy_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xxxx_xyy[i] * tbe_0 + 4.0 * tr_xxxx_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xyyz[i] = 6.0 * tr_xx_xyz[i] - 6.0 * tr_xx_xyyyz[i] * tke_0 - 6.0 * tr_xxy_xyyz[i] * tbe_0 + 2.0 * tr_xxx_yz[i] - 2.0 * tr_xxx_yyyz[i] * tke_0 - 4.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxxy_yyz[i] * tbe_0 + 4.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_xyz[i] * tbe_0 + 4.0 * tr_xxxx_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xyzz[i] = 3.0 * tr_xx_xzz[i] - 6.0 * tr_xx_xyyzz[i] * tke_0 - 6.0 * tr_xxy_xyzz[i] * tbe_0 + tr_xxx_zz[i] - 2.0 * tr_xxx_yyzz[i] * tke_0 - 2.0 * tr_xxx_xxzz[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxy_yzz[i] * tbe_0 + 4.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xzz[i] * tbe_0 + 4.0 * tr_xxxx_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_xzzz[i] = -6.0 * tr_xx_xyzzz[i] * tke_0 - 6.0 * tr_xxy_xzzz[i] * tbe_0 - 2.0 * tr_xxx_yzzz[i] * tke_0 + 4.0 * tr_xxx_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxy_zzz[i] * tbe_0 + 4.0 * tr_xxxy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_yyyy[i] = 12.0 * tr_xx_yyy[i] - 6.0 * tr_xx_yyyyy[i] * tke_0 - 6.0 * tr_xxy_yyyy[i] * tbe_0 - 8.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xxxy_xyyyy[i] * tbe_0 * tke_0 - 8.0 * tr_xxxx_yyy[i] * tbe_0 + 4.0 * tr_xxxx_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_yyyz[i] = 9.0 * tr_xx_yyz[i] - 6.0 * tr_xx_yyyyz[i] * tke_0 - 6.0 * tr_xxy_yyyz[i] * tbe_0 - 6.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxx_yyz[i] * tbe_0 + 4.0 * tr_xxxx_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_yyzz[i] = 6.0 * tr_xx_yzz[i] - 6.0 * tr_xx_yyyzz[i] * tke_0 - 6.0 * tr_xxy_yyzz[i] * tbe_0 - 4.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_yzz[i] * tbe_0 + 4.0 * tr_xxxx_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_yzzz[i] = 3.0 * tr_xx_zzz[i] - 6.0 * tr_xx_yyzzz[i] * tke_0 - 6.0 * tr_xxy_yzzz[i] * tbe_0 - 2.0 * tr_xxx_xzzz[i] * tke_0 + 4.0 * tr_xxx_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_zzz[i] * tbe_0 + 4.0 * tr_xxxx_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxx_zzzz[i] = -6.0 * tr_xx_yzzzz[i] * tke_0 - 6.0 * tr_xxy_zzzz[i] * tbe_0 + 4.0 * tr_xxx_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 165-180 components of targeted buffer : FG

    auto tr_0_0_xy_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 165);

    auto tr_0_0_xy_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 166);

    auto tr_0_0_xy_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 167);

    auto tr_0_0_xy_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 168);

    auto tr_0_0_xy_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 169);

    auto tr_0_0_xy_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 170);

    auto tr_0_0_xy_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 171);

    auto tr_0_0_xy_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 172);

    auto tr_0_0_xy_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 173);

    auto tr_0_0_xy_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 174);

    auto tr_0_0_xy_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 175);

    auto tr_0_0_xy_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 176);

    auto tr_0_0_xy_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 177);

    auto tr_0_0_xy_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 178);

    auto tr_0_0_xy_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 179);

    #pragma omp simd aligned(tr_0_0_xy_xxy_xxxx, tr_0_0_xy_xxy_xxxy, tr_0_0_xy_xxy_xxxz, tr_0_0_xy_xxy_xxyy, tr_0_0_xy_xxy_xxyz, tr_0_0_xy_xxy_xxzz, tr_0_0_xy_xxy_xyyy, tr_0_0_xy_xxy_xyyz, tr_0_0_xy_xxy_xyzz, tr_0_0_xy_xxy_xzzz, tr_0_0_xy_xxy_yyyy, tr_0_0_xy_xxy_yyyz, tr_0_0_xy_xxy_yyzz, tr_0_0_xy_xxy_yzzz, tr_0_0_xy_xxy_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xx_xxx, tr_xx_xxxxx, tr_xx_xxxxy, tr_xx_xxxxz, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyz, tr_xx_yzz, tr_xx_zzz, tr_xxx_xxxx, tr_xxx_xxxy, tr_xxx_xxxz, tr_xxx_xxyy, tr_xxx_xxyz, tr_xxx_xxzz, tr_xxx_xyyy, tr_xxx_xyyz, tr_xxx_xyzz, tr_xxx_xzzz, tr_xxx_yyyy, tr_xxx_yyyz, tr_xxx_yyzz, tr_xxx_yzzz, tr_xxx_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxy, tr_xxxy_xxxyy, tr_xxxy_xxxyz, tr_xxxy_xxy, tr_xxxy_xxyyy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xyy, tr_xxxy_xyyyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_yyy, tr_xxxy_yyyyy, tr_xxxy_yyyyz, tr_xxxy_yyyzz, tr_xxxy_yyz, tr_xxxy_yyzzz, tr_xxxy_yzz, tr_xxxy_yzzzz, tr_xxxy_zzz, tr_xxxyy_xxxx, tr_xxxyy_xxxy, tr_xxxyy_xxxz, tr_xxxyy_xxyy, tr_xxxyy_xxyz, tr_xxxyy_xxzz, tr_xxxyy_xyyy, tr_xxxyy_xyyz, tr_xxxyy_xyzz, tr_xxxyy_xzzz, tr_xxxyy_yyyy, tr_xxxyy_yyyz, tr_xxxyy_yyzz, tr_xxxyy_yzzz, tr_xxxyy_zzzz, tr_xxy_xx, tr_xxy_xxxx, tr_xxy_xxxxxy, tr_xxy_xxxxyy, tr_xxy_xxxxyz, tr_xxy_xxxy, tr_xxy_xxxyyy, tr_xxy_xxxyyz, tr_xxy_xxxyzz, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyyyy, tr_xxy_xxyyyz, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxyzzz, tr_xxy_xxzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyyyy, tr_xxy_xyyyyz, tr_xxy_xyyyzz, tr_xxy_xyyz, tr_xxy_xyyzzz, tr_xxy_xyzz, tr_xxy_xyzzzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_yy, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_zz, tr_xxyy_xxx, tr_xxyy_xxxxx, tr_xxyy_xxxxy, tr_xxyy_xxxxz, tr_xxyy_xxxyy, tr_xxyy_xxxyz, tr_xxyy_xxxzz, tr_xxyy_xxy, tr_xxyy_xxyyy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xxzzz, tr_xxyy_xyy, tr_xxyy_xyyyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_xzzzz, tr_xxyy_yyy, tr_xxyy_yyz, tr_xxyy_yzz, tr_xxyy_zzz, tr_xy_xxx, tr_xy_xxxxy, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_yyy, tr_xy_yyyyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xyy_xxxx, tr_xyy_xxxy, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyz, tr_xyy_xxzz, tr_xyy_xyyy, tr_xyy_xyyz, tr_xyy_xyzz, tr_xyy_xzzz, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yzzz, tr_xyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xxy_xxxx[i] = 2.0 * tr_x_xxxx[i] - 4.0 * tr_xy_xxxxy[i] * tke_0 - 4.0 * tr_xyy_xxxx[i] * tbe_0 + 4.0 * tr_xx_xxx[i] - 2.0 * tr_xx_xxxxx[i] * tke_0 - 8.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xxx[i] * tbe_0 + 4.0 * tr_xxyy_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxx[i] * tbe_0 + 4.0 * tr_xxxy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xxxy[i] = 2.0 * tr_x_xxxy[i] + 2.0 * tr_xy_xxx[i] - 4.0 * tr_xy_xxxyy[i] * tke_0 - 4.0 * tr_xyy_xxxy[i] * tbe_0 + 3.0 * tr_xx_xxy[i] - 2.0 * tr_xx_xxxxy[i] * tke_0 + 3.0 * tr_xxy_xx[i] - 6.0 * tr_xxy_xxyy[i] * tke_0 - 2.0 * tr_xxy_xxxx[i] * tke_0 + 4.0 * tr_xxy_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xxyy_xxy[i] * tbe_0 + 4.0 * tr_xxyy_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxy[i] * tbe_0 - 2.0 * tr_xxxy_xxx[i] * tbe_0 + 4.0 * tr_xxxy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xxxz[i] = 2.0 * tr_x_xxxz[i] - 4.0 * tr_xy_xxxyz[i] * tke_0 - 4.0 * tr_xyy_xxxz[i] * tbe_0 + 3.0 * tr_xx_xxz[i] - 2.0 * tr_xx_xxxxz[i] * tke_0 - 6.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxyy_xxz[i] * tbe_0 + 4.0 * tr_xxyy_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxz[i] * tbe_0 + 4.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xxyy[i] = 2.0 * tr_x_xxyy[i] + 4.0 * tr_xy_xxy[i] - 4.0 * tr_xy_xxyyy[i] * tke_0 - 4.0 * tr_xyy_xxyy[i] * tbe_0 + 2.0 * tr_xx_xyy[i] - 2.0 * tr_xx_xxxyy[i] * tke_0 + 4.0 * tr_xxy_xy[i] - 4.0 * tr_xxy_xyyy[i] * tke_0 - 4.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xyy[i] * tbe_0 + 4.0 * tr_xxyy_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxyy[i] * tbe_0 - 4.0 * tr_xxxy_xxy[i] * tbe_0 + 4.0 * tr_xxxy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xxyz[i] = 2.0 * tr_x_xxyz[i] + 2.0 * tr_xy_xxz[i] - 4.0 * tr_xy_xxyyz[i] * tke_0 - 4.0 * tr_xyy_xxyz[i] * tbe_0 + 2.0 * tr_xx_xyz[i] - 2.0 * tr_xx_xxxyz[i] * tke_0 + 2.0 * tr_xxy_xz[i] - 4.0 * tr_xxy_xyyz[i] * tke_0 - 2.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xyz[i] * tbe_0 + 4.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxyz[i] * tbe_0 - 2.0 * tr_xxxy_xxz[i] * tbe_0 + 4.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xxzz[i] = 2.0 * tr_x_xxzz[i] - 4.0 * tr_xy_xxyzz[i] * tke_0 - 4.0 * tr_xyy_xxzz[i] * tbe_0 + 2.0 * tr_xx_xzz[i] - 2.0 * tr_xx_xxxzz[i] * tke_0 - 4.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xzz[i] * tbe_0 + 4.0 * tr_xxyy_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxzz[i] * tbe_0 + 4.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xyyy[i] = 2.0 * tr_x_xyyy[i] + 6.0 * tr_xy_xyy[i] - 4.0 * tr_xy_xyyyy[i] * tke_0 - 4.0 * tr_xyy_xyyy[i] * tbe_0 + tr_xx_yyy[i] - 2.0 * tr_xx_xxyyy[i] * tke_0 + 3.0 * tr_xxy_yy[i] - 2.0 * tr_xxy_yyyy[i] * tke_0 - 6.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xxyy_yyy[i] * tbe_0 + 4.0 * tr_xxyy_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyyy[i] * tbe_0 - 6.0 * tr_xxxy_xyy[i] * tbe_0 + 4.0 * tr_xxxy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xyyz[i] = 2.0 * tr_x_xyyz[i] + 4.0 * tr_xy_xyz[i] - 4.0 * tr_xy_xyyyz[i] * tke_0 - 4.0 * tr_xyy_xyyz[i] * tbe_0 + tr_xx_yyz[i] - 2.0 * tr_xx_xxyyz[i] * tke_0 + 2.0 * tr_xxy_yz[i] - 2.0 * tr_xxy_yyyz[i] * tke_0 - 4.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxyy_yyz[i] * tbe_0 + 4.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyyz[i] * tbe_0 - 4.0 * tr_xxxy_xyz[i] * tbe_0 + 4.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xyzz[i] = 2.0 * tr_x_xyzz[i] + 2.0 * tr_xy_xzz[i] - 4.0 * tr_xy_xyyzz[i] * tke_0 - 4.0 * tr_xyy_xyzz[i] * tbe_0 + tr_xx_yzz[i] - 2.0 * tr_xx_xxyzz[i] * tke_0 + tr_xxy_zz[i] - 2.0 * tr_xxy_yyzz[i] * tke_0 - 2.0 * tr_xxy_xxzz[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyy_yzz[i] * tbe_0 + 4.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyzz[i] * tbe_0 - 2.0 * tr_xxxy_xzz[i] * tbe_0 + 4.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_xzzz[i] = 2.0 * tr_x_xzzz[i] - 4.0 * tr_xy_xyzzz[i] * tke_0 - 4.0 * tr_xyy_xzzz[i] * tbe_0 + tr_xx_zzz[i] - 2.0 * tr_xx_xxzzz[i] * tke_0 - 2.0 * tr_xxy_yzzz[i] * tke_0 + 4.0 * tr_xxy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyy_zzz[i] * tbe_0 + 4.0 * tr_xxyy_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xzzz[i] * tbe_0 + 4.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_yyyy[i] = 2.0 * tr_x_yyyy[i] + 8.0 * tr_xy_yyy[i] - 4.0 * tr_xy_yyyyy[i] * tke_0 - 4.0 * tr_xyy_yyyy[i] * tbe_0 - 2.0 * tr_xx_xyyyy[i] * tke_0 - 8.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xxyy_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyyy[i] * tbe_0 - 8.0 * tr_xxxy_yyy[i] * tbe_0 + 4.0 * tr_xxxy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_yyyz[i] = 2.0 * tr_x_yyyz[i] + 6.0 * tr_xy_yyz[i] - 4.0 * tr_xy_yyyyz[i] * tke_0 - 4.0 * tr_xyy_yyyz[i] * tbe_0 - 2.0 * tr_xx_xyyyz[i] * tke_0 - 6.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyyz[i] * tbe_0 - 6.0 * tr_xxxy_yyz[i] * tbe_0 + 4.0 * tr_xxxy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_yyzz[i] = 2.0 * tr_x_yyzz[i] + 4.0 * tr_xy_yzz[i] - 4.0 * tr_xy_yyyzz[i] * tke_0 - 4.0 * tr_xyy_yyzz[i] * tbe_0 - 2.0 * tr_xx_xyyzz[i] * tke_0 - 4.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyzz[i] * tbe_0 - 4.0 * tr_xxxy_yzz[i] * tbe_0 + 4.0 * tr_xxxy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_yzzz[i] = 2.0 * tr_x_yzzz[i] + 2.0 * tr_xy_zzz[i] - 4.0 * tr_xy_yyzzz[i] * tke_0 - 4.0 * tr_xyy_yzzz[i] * tbe_0 - 2.0 * tr_xx_xyzzz[i] * tke_0 - 2.0 * tr_xxy_xzzz[i] * tke_0 + 4.0 * tr_xxy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yzzz[i] * tbe_0 - 2.0 * tr_xxxy_zzz[i] * tbe_0 + 4.0 * tr_xxxy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxy_zzzz[i] = 2.0 * tr_x_zzzz[i] - 4.0 * tr_xy_yzzzz[i] * tke_0 - 4.0 * tr_xyy_zzzz[i] * tbe_0 - 2.0 * tr_xx_xzzzz[i] * tke_0 + 4.0 * tr_xxy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyy_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_zzzz[i] * tbe_0 + 4.0 * tr_xxxy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 180-195 components of targeted buffer : FG

    auto tr_0_0_xy_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 180);

    auto tr_0_0_xy_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 181);

    auto tr_0_0_xy_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 182);

    auto tr_0_0_xy_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 183);

    auto tr_0_0_xy_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 184);

    auto tr_0_0_xy_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 185);

    auto tr_0_0_xy_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 186);

    auto tr_0_0_xy_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 187);

    auto tr_0_0_xy_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 188);

    auto tr_0_0_xy_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 189);

    auto tr_0_0_xy_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 190);

    auto tr_0_0_xy_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 191);

    auto tr_0_0_xy_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 192);

    auto tr_0_0_xy_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 193);

    auto tr_0_0_xy_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 194);

    #pragma omp simd aligned(tr_0_0_xy_xxz_xxxx, tr_0_0_xy_xxz_xxxy, tr_0_0_xy_xxz_xxxz, tr_0_0_xy_xxz_xxyy, tr_0_0_xy_xxz_xxyz, tr_0_0_xy_xxz_xxzz, tr_0_0_xy_xxz_xyyy, tr_0_0_xy_xxz_xyyz, tr_0_0_xy_xxz_xyzz, tr_0_0_xy_xxz_xzzz, tr_0_0_xy_xxz_yyyy, tr_0_0_xy_xxz_yyyz, tr_0_0_xy_xxz_yyzz, tr_0_0_xy_xxz_yzzz, tr_0_0_xy_xxz_zzzz, tr_xxxyz_xxxx, tr_xxxyz_xxxy, tr_xxxyz_xxxz, tr_xxxyz_xxyy, tr_xxxyz_xxyz, tr_xxxyz_xxzz, tr_xxxyz_xyyy, tr_xxxyz_xyyz, tr_xxxyz_xyzz, tr_xxxyz_xzzz, tr_xxxyz_yyyy, tr_xxxyz_yyyz, tr_xxxyz_yyzz, tr_xxxyz_yzzz, tr_xxxyz_zzzz, tr_xxxz_xxx, tr_xxxz_xxxxy, tr_xxxz_xxxyy, tr_xxxz_xxxyz, tr_xxxz_xxy, tr_xxxz_xxyyy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xyy, tr_xxxz_xyyyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_yyy, tr_xxxz_yyyyy, tr_xxxz_yyyyz, tr_xxxz_yyyzz, tr_xxxz_yyz, tr_xxxz_yyzzz, tr_xxxz_yzz, tr_xxxz_yzzzz, tr_xxxz_zzz, tr_xxyz_xxx, tr_xxyz_xxxxx, tr_xxyz_xxxxy, tr_xxyz_xxxxz, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyz, tr_xxyz_yzz, tr_xxyz_zzz, tr_xxz_xx, tr_xxz_xxxx, tr_xxz_xxxxxy, tr_xxz_xxxxyy, tr_xxz_xxxxyz, tr_xxz_xxxy, tr_xxz_xxxyyy, tr_xxz_xxxyyz, tr_xxz_xxxyzz, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyyyy, tr_xxz_xxyyyz, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxyzzz, tr_xxz_xxzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyyyy, tr_xxz_xyyyyz, tr_xxz_xyyyzz, tr_xxz_xyyz, tr_xxz_xyyzzz, tr_xxz_xyzz, tr_xxz_xyzzzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_yy, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_zz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, tr_xz_xxx, tr_xz_xxxxy, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_yyy, tr_xz_yyyyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xxz_xxxx[i] = -4.0 * tr_xz_xxxxy[i] * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 - 8.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xxxy[i] = 2.0 * tr_xz_xxx[i] - 4.0 * tr_xz_xxxyy[i] * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 + 3.0 * tr_xxz_xx[i] - 6.0 * tr_xxz_xxyy[i] * tke_0 - 2.0 * tr_xxz_xxxx[i] * tke_0 + 4.0 * tr_xxz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxxz_xxx[i] * tbe_0 + 4.0 * tr_xxxz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xxxz[i] = -4.0 * tr_xz_xxxyz[i] * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 - 6.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xxyy[i] = 4.0 * tr_xz_xxy[i] - 4.0 * tr_xz_xxyyy[i] * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 + 4.0 * tr_xxz_xy[i] - 4.0 * tr_xxz_xyyy[i] * tke_0 - 4.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxxz_xxy[i] * tbe_0 + 4.0 * tr_xxxz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xxyz[i] = 2.0 * tr_xz_xxz[i] - 4.0 * tr_xz_xxyyz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 + 2.0 * tr_xxz_xz[i] - 4.0 * tr_xxz_xyyz[i] * tke_0 - 2.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxz_xxz[i] * tbe_0 + 4.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xxzz[i] = -4.0 * tr_xz_xxyzz[i] * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 - 4.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xyyy[i] = 6.0 * tr_xz_xyy[i] - 4.0 * tr_xz_xyyyy[i] * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 + 3.0 * tr_xxz_yy[i] - 2.0 * tr_xxz_yyyy[i] * tke_0 - 6.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xxxz_xyy[i] * tbe_0 + 4.0 * tr_xxxz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xyyz[i] = 4.0 * tr_xz_xyz[i] - 4.0 * tr_xz_xyyyz[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 + 2.0 * tr_xxz_yz[i] - 2.0 * tr_xxz_yyyz[i] * tke_0 - 4.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxz_xyz[i] * tbe_0 + 4.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xyzz[i] = 2.0 * tr_xz_xzz[i] - 4.0 * tr_xz_xyyzz[i] * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 + tr_xxz_zz[i] - 2.0 * tr_xxz_yyzz[i] * tke_0 - 2.0 * tr_xxz_xxzz[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxz_xzz[i] * tbe_0 + 4.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_xzzz[i] = -4.0 * tr_xz_xyzzz[i] * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 - 2.0 * tr_xxz_yzzz[i] * tke_0 + 4.0 * tr_xxz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_yyyy[i] = 8.0 * tr_xz_yyy[i] - 4.0 * tr_xz_yyyyy[i] * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 - 8.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 - 8.0 * tr_xxxz_yyy[i] * tbe_0 + 4.0 * tr_xxxz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_yyyz[i] = 6.0 * tr_xz_yyz[i] - 4.0 * tr_xz_yyyyz[i] * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 - 6.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxz_yyz[i] * tbe_0 + 4.0 * tr_xxxz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_yyzz[i] = 4.0 * tr_xz_yzz[i] - 4.0 * tr_xz_yyyzz[i] * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 - 4.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxz_yzz[i] * tbe_0 + 4.0 * tr_xxxz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_yzzz[i] = 2.0 * tr_xz_zzz[i] - 4.0 * tr_xz_yyzzz[i] * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 - 2.0 * tr_xxz_xzzz[i] * tke_0 + 4.0 * tr_xxz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxz_zzz[i] * tbe_0 + 4.0 * tr_xxxz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xxz_zzzz[i] = -4.0 * tr_xz_yzzzz[i] * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 + 4.0 * tr_xxz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 195-210 components of targeted buffer : FG

    auto tr_0_0_xy_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 195);

    auto tr_0_0_xy_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 196);

    auto tr_0_0_xy_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 197);

    auto tr_0_0_xy_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 198);

    auto tr_0_0_xy_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 199);

    auto tr_0_0_xy_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 200);

    auto tr_0_0_xy_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 201);

    auto tr_0_0_xy_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 202);

    auto tr_0_0_xy_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 203);

    auto tr_0_0_xy_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 204);

    auto tr_0_0_xy_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 205);

    auto tr_0_0_xy_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 206);

    auto tr_0_0_xy_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 207);

    auto tr_0_0_xy_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 208);

    auto tr_0_0_xy_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 209);

    #pragma omp simd aligned(tr_0_0_xy_xyy_xxxx, tr_0_0_xy_xyy_xxxy, tr_0_0_xy_xyy_xxxz, tr_0_0_xy_xyy_xxyy, tr_0_0_xy_xyy_xxyz, tr_0_0_xy_xyy_xxzz, tr_0_0_xy_xyy_xyyy, tr_0_0_xy_xyy_xyyz, tr_0_0_xy_xyy_xyzz, tr_0_0_xy_xyy_xzzz, tr_0_0_xy_xyy_yyyy, tr_0_0_xy_xyy_yyyz, tr_0_0_xy_xyy_yyzz, tr_0_0_xy_xyy_yzzz, tr_0_0_xy_xyy_zzzz, tr_xxy_xxxx, tr_xxy_xxxy, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyz, tr_xxy_xxzz, tr_xxy_xyyy, tr_xxy_xyyz, tr_xxy_xyzz, tr_xxy_xzzz, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yzzz, tr_xxy_zzzz, tr_xxyy_xxx, tr_xxyy_xxxxy, tr_xxyy_xxxyy, tr_xxyy_xxxyz, tr_xxyy_xxy, tr_xxyy_xxyyy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xyy, tr_xxyy_xyyyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_yyy, tr_xxyy_yyyyy, tr_xxyy_yyyyz, tr_xxyy_yyyzz, tr_xxyy_yyz, tr_xxyy_yyzzz, tr_xxyy_yzz, tr_xxyy_yzzzz, tr_xxyy_zzz, tr_xxyyy_xxxx, tr_xxyyy_xxxy, tr_xxyyy_xxxz, tr_xxyyy_xxyy, tr_xxyyy_xxyz, tr_xxyyy_xxzz, tr_xxyyy_xyyy, tr_xxyyy_xyyz, tr_xxyyy_xyzz, tr_xxyyy_xzzz, tr_xxyyy_yyyy, tr_xxyyy_yyyz, tr_xxyyy_yyzz, tr_xxyyy_yzzz, tr_xxyyy_zzzz, tr_xy_xxx, tr_xy_xxxxx, tr_xy_xxxxy, tr_xy_xxxxz, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyz, tr_xy_yzz, tr_xy_zzz, tr_xyy_xx, tr_xyy_xxxx, tr_xyy_xxxxxy, tr_xyy_xxxxyy, tr_xyy_xxxxyz, tr_xyy_xxxy, tr_xyy_xxxyyy, tr_xyy_xxxyyz, tr_xyy_xxxyzz, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyyyy, tr_xyy_xxyyyz, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxyzzz, tr_xyy_xxzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyyyy, tr_xyy_xyyyyz, tr_xyy_xyyyzz, tr_xyy_xyyz, tr_xyy_xyyzzz, tr_xyy_xyzz, tr_xyy_xyzzzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_yy, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_zz, tr_xyyy_xxx, tr_xyyy_xxxxx, tr_xyyy_xxxxy, tr_xyyy_xxxxz, tr_xyyy_xxxyy, tr_xyyy_xxxyz, tr_xyyy_xxxzz, tr_xyyy_xxy, tr_xyyy_xxyyy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xxzzz, tr_xyyy_xyy, tr_xyyy_xyyyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_xzzzz, tr_xyyy_yyy, tr_xyyy_yyz, tr_xyyy_yzz, tr_xyyy_zzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, tr_yy_xxx, tr_yy_xxxxy, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_yyy, tr_yy_yyyyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yyy_xxxx, tr_yyy_xxxy, tr_yyy_xxxz, tr_yyy_xxyy, tr_yyy_xxyz, tr_yyy_xxzz, tr_yyy_xyyy, tr_yyy_xyyz, tr_yyy_xyzz, tr_yyy_xzzz, tr_yyy_yyyy, tr_yyy_yyyz, tr_yyy_yyzz, tr_yyy_yzzz, tr_yyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xyy_xxxx[i] = 2.0 * tr_y_xxxx[i] - 2.0 * tr_yy_xxxxy[i] * tke_0 - 2.0 * tr_yyy_xxxx[i] * tbe_0 + 8.0 * tr_xy_xxx[i] - 4.0 * tr_xy_xxxxx[i] * tke_0 - 8.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xxx[i] * tbe_0 + 4.0 * tr_xyyy_xxxxx[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxxx[i] * tbe_0 + 4.0 * tr_xxyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xxxy[i] = 2.0 * tr_y_xxxy[i] + tr_yy_xxx[i] - 2.0 * tr_yy_xxxyy[i] * tke_0 - 2.0 * tr_yyy_xxxy[i] * tbe_0 + 6.0 * tr_xy_xxy[i] - 4.0 * tr_xy_xxxxy[i] * tke_0 + 3.0 * tr_xyy_xx[i] - 6.0 * tr_xyy_xxyy[i] * tke_0 - 2.0 * tr_xyy_xxxx[i] * tke_0 + 4.0 * tr_xyy_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xyyy_xxy[i] * tbe_0 + 4.0 * tr_xyyy_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxxy[i] * tbe_0 - 2.0 * tr_xxyy_xxx[i] * tbe_0 + 4.0 * tr_xxyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xxxz[i] = 2.0 * tr_y_xxxz[i] - 2.0 * tr_yy_xxxyz[i] * tke_0 - 2.0 * tr_yyy_xxxz[i] * tbe_0 + 6.0 * tr_xy_xxz[i] - 4.0 * tr_xy_xxxxz[i] * tke_0 - 6.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xyyy_xxz[i] * tbe_0 + 4.0 * tr_xyyy_xxxxz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxxz[i] * tbe_0 + 4.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xxyy[i] = 2.0 * tr_y_xxyy[i] + 2.0 * tr_yy_xxy[i] - 2.0 * tr_yy_xxyyy[i] * tke_0 - 2.0 * tr_yyy_xxyy[i] * tbe_0 + 4.0 * tr_xy_xyy[i] - 4.0 * tr_xy_xxxyy[i] * tke_0 + 4.0 * tr_xyy_xy[i] - 4.0 * tr_xyy_xyyy[i] * tke_0 - 4.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xyy[i] * tbe_0 + 4.0 * tr_xyyy_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxyy[i] * tbe_0 - 4.0 * tr_xxyy_xxy[i] * tbe_0 + 4.0 * tr_xxyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xxyz[i] = 2.0 * tr_y_xxyz[i] + tr_yy_xxz[i] - 2.0 * tr_yy_xxyyz[i] * tke_0 - 2.0 * tr_yyy_xxyz[i] * tbe_0 + 4.0 * tr_xy_xyz[i] - 4.0 * tr_xy_xxxyz[i] * tke_0 + 2.0 * tr_xyy_xz[i] - 4.0 * tr_xyy_xyyz[i] * tke_0 - 2.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xyz[i] * tbe_0 + 4.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxyz[i] * tbe_0 - 2.0 * tr_xxyy_xxz[i] * tbe_0 + 4.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xxzz[i] = 2.0 * tr_y_xxzz[i] - 2.0 * tr_yy_xxyzz[i] * tke_0 - 2.0 * tr_yyy_xxzz[i] * tbe_0 + 4.0 * tr_xy_xzz[i] - 4.0 * tr_xy_xxxzz[i] * tke_0 - 4.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xzz[i] * tbe_0 + 4.0 * tr_xyyy_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xxzz[i] * tbe_0 + 4.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xyyy[i] = 2.0 * tr_y_xyyy[i] + 3.0 * tr_yy_xyy[i] - 2.0 * tr_yy_xyyyy[i] * tke_0 - 2.0 * tr_yyy_xyyy[i] * tbe_0 + 2.0 * tr_xy_yyy[i] - 4.0 * tr_xy_xxyyy[i] * tke_0 + 3.0 * tr_xyy_yy[i] - 2.0 * tr_xyy_yyyy[i] * tke_0 - 6.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xyyy_yyy[i] * tbe_0 + 4.0 * tr_xyyy_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xyyy[i] * tbe_0 - 6.0 * tr_xxyy_xyy[i] * tbe_0 + 4.0 * tr_xxyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xyyz[i] = 2.0 * tr_y_xyyz[i] + 2.0 * tr_yy_xyz[i] - 2.0 * tr_yy_xyyyz[i] * tke_0 - 2.0 * tr_yyy_xyyz[i] * tbe_0 + 2.0 * tr_xy_yyz[i] - 4.0 * tr_xy_xxyyz[i] * tke_0 + 2.0 * tr_xyy_yz[i] - 2.0 * tr_xyy_yyyz[i] * tke_0 - 4.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyyy_yyz[i] * tbe_0 + 4.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xyyz[i] * tbe_0 - 4.0 * tr_xxyy_xyz[i] * tbe_0 + 4.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xyzz[i] = 2.0 * tr_y_xyzz[i] + tr_yy_xzz[i] - 2.0 * tr_yy_xyyzz[i] * tke_0 - 2.0 * tr_yyy_xyzz[i] * tbe_0 + 2.0 * tr_xy_yzz[i] - 4.0 * tr_xy_xxyzz[i] * tke_0 + tr_xyy_zz[i] - 2.0 * tr_xyy_yyzz[i] * tke_0 - 2.0 * tr_xyy_xxzz[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyy_yzz[i] * tbe_0 + 4.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xyzz[i] * tbe_0 - 2.0 * tr_xxyy_xzz[i] * tbe_0 + 4.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_xzzz[i] = 2.0 * tr_y_xzzz[i] - 2.0 * tr_yy_xyzzz[i] * tke_0 - 2.0 * tr_yyy_xzzz[i] * tbe_0 + 2.0 * tr_xy_zzz[i] - 4.0 * tr_xy_xxzzz[i] * tke_0 - 2.0 * tr_xyy_yzzz[i] * tke_0 + 4.0 * tr_xyy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyy_zzz[i] * tbe_0 + 4.0 * tr_xyyy_xxzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_xzzz[i] * tbe_0 + 4.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_yyyy[i] = 2.0 * tr_y_yyyy[i] + 4.0 * tr_yy_yyy[i] - 2.0 * tr_yy_yyyyy[i] * tke_0 - 2.0 * tr_yyy_yyyy[i] * tbe_0 - 4.0 * tr_xy_xyyyy[i] * tke_0 - 8.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xyyy_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_yyyy[i] * tbe_0 - 8.0 * tr_xxyy_yyy[i] * tbe_0 + 4.0 * tr_xxyy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_yyyz[i] = 2.0 * tr_y_yyyz[i] + 3.0 * tr_yy_yyz[i] - 2.0 * tr_yy_yyyyz[i] * tke_0 - 2.0 * tr_yyy_yyyz[i] * tbe_0 - 4.0 * tr_xy_xyyyz[i] * tke_0 - 6.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_yyyz[i] * tbe_0 - 6.0 * tr_xxyy_yyz[i] * tbe_0 + 4.0 * tr_xxyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_yyzz[i] = 2.0 * tr_y_yyzz[i] + 2.0 * tr_yy_yzz[i] - 2.0 * tr_yy_yyyzz[i] * tke_0 - 2.0 * tr_yyy_yyzz[i] * tbe_0 - 4.0 * tr_xy_xyyzz[i] * tke_0 - 4.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_yyzz[i] * tbe_0 - 4.0 * tr_xxyy_yzz[i] * tbe_0 + 4.0 * tr_xxyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_yzzz[i] = 2.0 * tr_y_yzzz[i] + tr_yy_zzz[i] - 2.0 * tr_yy_yyzzz[i] * tke_0 - 2.0 * tr_yyy_yzzz[i] * tbe_0 - 4.0 * tr_xy_xyzzz[i] * tke_0 - 2.0 * tr_xyy_xzzz[i] * tke_0 + 4.0 * tr_xyy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_yzzz[i] * tbe_0 - 2.0 * tr_xxyy_zzz[i] * tbe_0 + 4.0 * tr_xxyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyy_zzzz[i] = 2.0 * tr_y_zzzz[i] - 2.0 * tr_yy_yzzzz[i] * tke_0 - 2.0 * tr_yyy_zzzz[i] * tbe_0 - 4.0 * tr_xy_xzzzz[i] * tke_0 + 4.0 * tr_xyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyy_xzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxy_zzzz[i] * tbe_0 + 4.0 * tr_xxyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 210-225 components of targeted buffer : FG

    auto tr_0_0_xy_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 210);

    auto tr_0_0_xy_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 211);

    auto tr_0_0_xy_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 212);

    auto tr_0_0_xy_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 213);

    auto tr_0_0_xy_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 214);

    auto tr_0_0_xy_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 215);

    auto tr_0_0_xy_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 216);

    auto tr_0_0_xy_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 217);

    auto tr_0_0_xy_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 218);

    auto tr_0_0_xy_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 219);

    auto tr_0_0_xy_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 220);

    auto tr_0_0_xy_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 221);

    auto tr_0_0_xy_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 222);

    auto tr_0_0_xy_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 223);

    auto tr_0_0_xy_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 224);

    #pragma omp simd aligned(tr_0_0_xy_xyz_xxxx, tr_0_0_xy_xyz_xxxy, tr_0_0_xy_xyz_xxxz, tr_0_0_xy_xyz_xxyy, tr_0_0_xy_xyz_xxyz, tr_0_0_xy_xyz_xxzz, tr_0_0_xy_xyz_xyyy, tr_0_0_xy_xyz_xyyz, tr_0_0_xy_xyz_xyzz, tr_0_0_xy_xyz_xzzz, tr_0_0_xy_xyz_yyyy, tr_0_0_xy_xyz_yyyz, tr_0_0_xy_xyz_yyzz, tr_0_0_xy_xyz_yzzz, tr_0_0_xy_xyz_zzzz, tr_xxyyz_xxxx, tr_xxyyz_xxxy, tr_xxyyz_xxxz, tr_xxyyz_xxyy, tr_xxyyz_xxyz, tr_xxyyz_xxzz, tr_xxyyz_xyyy, tr_xxyyz_xyyz, tr_xxyyz_xyzz, tr_xxyyz_xzzz, tr_xxyyz_yyyy, tr_xxyyz_yyyz, tr_xxyyz_yyzz, tr_xxyyz_yzzz, tr_xxyyz_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxy, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_yyy, tr_xxyz_yyyyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxz_xxxx, tr_xxz_xxxy, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyz, tr_xxz_xxzz, tr_xxz_xyyy, tr_xxz_xyyz, tr_xxz_xyzz, tr_xxz_xzzz, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yzzz, tr_xxz_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxx, tr_xyyz_xxxxy, tr_xyyz_xxxxz, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyz, tr_xyyz_yzz, tr_xyyz_zzz, tr_xyz_xx, tr_xyz_xxxx, tr_xyz_xxxxxy, tr_xyz_xxxxyy, tr_xyz_xxxxyz, tr_xyz_xxxy, tr_xyz_xxxyyy, tr_xyz_xxxyyz, tr_xyz_xxxyzz, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyyyy, tr_xyz_xxyyyz, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxyzzz, tr_xyz_xxzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyyyy, tr_xyz_xyyyyz, tr_xyz_xyyyzz, tr_xyz_xyyz, tr_xyz_xyyzzz, tr_xyz_xyzz, tr_xyz_xyzzzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_yy, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_zz, tr_xz_xxx, tr_xz_xxxxx, tr_xz_xxxxy, tr_xz_xxxxz, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyz, tr_xz_yzz, tr_xz_zzz, tr_yyz_xxxx, tr_yyz_xxxy, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyz, tr_yyz_xxzz, tr_yyz_xyyy, tr_yyz_xyyz, tr_yyz_xyzz, tr_yyz_xzzz, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yzzz, tr_yyz_zzzz, tr_yz_xxx, tr_yz_xxxxy, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_yyy, tr_yz_yyyyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xyz_xxxx[i] = tr_z_xxxx[i] - 2.0 * tr_yz_xxxxy[i] * tke_0 - 2.0 * tr_yyz_xxxx[i] * tbe_0 + 4.0 * tr_xz_xxx[i] - 2.0 * tr_xz_xxxxx[i] * tke_0 - 8.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xxxy[i] = tr_z_xxxy[i] + tr_yz_xxx[i] - 2.0 * tr_yz_xxxyy[i] * tke_0 - 2.0 * tr_yyz_xxxy[i] * tbe_0 + 3.0 * tr_xz_xxy[i] - 2.0 * tr_xz_xxxxy[i] * tke_0 + 3.0 * tr_xyz_xx[i] - 6.0 * tr_xyz_xxyy[i] * tke_0 - 2.0 * tr_xyz_xxxx[i] * tke_0 + 4.0 * tr_xyz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxxy[i] * tbe_0 - 2.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xxxz[i] = tr_z_xxxz[i] - 2.0 * tr_yz_xxxyz[i] * tke_0 - 2.0 * tr_yyz_xxxz[i] * tbe_0 + 3.0 * tr_xz_xxz[i] - 2.0 * tr_xz_xxxxz[i] * tke_0 - 6.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxxz[i] * tbe_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xxyy[i] = tr_z_xxyy[i] + 2.0 * tr_yz_xxy[i] - 2.0 * tr_yz_xxyyy[i] * tke_0 - 2.0 * tr_yyz_xxyy[i] * tbe_0 + 2.0 * tr_xz_xyy[i] - 2.0 * tr_xz_xxxyy[i] * tke_0 + 4.0 * tr_xyz_xy[i] - 4.0 * tr_xyz_xyyy[i] * tke_0 - 4.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxyy[i] * tbe_0 - 4.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xxyz[i] = tr_z_xxyz[i] + tr_yz_xxz[i] - 2.0 * tr_yz_xxyyz[i] * tke_0 - 2.0 * tr_yyz_xxyz[i] * tbe_0 + 2.0 * tr_xz_xyz[i] - 2.0 * tr_xz_xxxyz[i] * tke_0 + 2.0 * tr_xyz_xz[i] - 4.0 * tr_xyz_xyyz[i] * tke_0 - 2.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxyz[i] * tbe_0 - 2.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xxzz[i] = tr_z_xxzz[i] - 2.0 * tr_yz_xxyzz[i] * tke_0 - 2.0 * tr_yyz_xxzz[i] * tbe_0 + 2.0 * tr_xz_xzz[i] - 2.0 * tr_xz_xxxzz[i] * tke_0 - 4.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xxzz[i] * tbe_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xyyy[i] = tr_z_xyyy[i] + 3.0 * tr_yz_xyy[i] - 2.0 * tr_yz_xyyyy[i] * tke_0 - 2.0 * tr_yyz_xyyy[i] * tbe_0 + tr_xz_yyy[i] - 2.0 * tr_xz_xxyyy[i] * tke_0 + 3.0 * tr_xyz_yy[i] - 2.0 * tr_xyz_yyyy[i] * tke_0 - 6.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xyyy[i] * tbe_0 - 6.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xyyz[i] = tr_z_xyyz[i] + 2.0 * tr_yz_xyz[i] - 2.0 * tr_yz_xyyyz[i] * tke_0 - 2.0 * tr_yyz_xyyz[i] * tbe_0 + tr_xz_yyz[i] - 2.0 * tr_xz_xxyyz[i] * tke_0 + 2.0 * tr_xyz_yz[i] - 2.0 * tr_xyz_yyyz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xyyz[i] * tbe_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xyzz[i] = tr_z_xyzz[i] + tr_yz_xzz[i] - 2.0 * tr_yz_xyyzz[i] * tke_0 - 2.0 * tr_yyz_xyzz[i] * tbe_0 + tr_xz_yzz[i] - 2.0 * tr_xz_xxyzz[i] * tke_0 + tr_xyz_zz[i] - 2.0 * tr_xyz_yyzz[i] * tke_0 - 2.0 * tr_xyz_xxzz[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xyzz[i] * tbe_0 - 2.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_xzzz[i] = tr_z_xzzz[i] - 2.0 * tr_yz_xyzzz[i] * tke_0 - 2.0 * tr_yyz_xzzz[i] * tbe_0 + tr_xz_zzz[i] - 2.0 * tr_xz_xxzzz[i] * tke_0 - 2.0 * tr_xyz_yzzz[i] * tke_0 + 4.0 * tr_xyz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_xzzz[i] * tbe_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_yyyy[i] = tr_z_yyyy[i] + 4.0 * tr_yz_yyy[i] - 2.0 * tr_yz_yyyyy[i] * tke_0 - 2.0 * tr_yyz_yyyy[i] * tbe_0 - 2.0 * tr_xz_xyyyy[i] * tke_0 - 8.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_yyyy[i] * tbe_0 - 8.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_yyyz[i] = tr_z_yyyz[i] + 3.0 * tr_yz_yyz[i] - 2.0 * tr_yz_yyyyz[i] * tke_0 - 2.0 * tr_yyz_yyyz[i] * tbe_0 - 2.0 * tr_xz_xyyyz[i] * tke_0 - 6.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_yyyz[i] * tbe_0 - 6.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_yyzz[i] = tr_z_yyzz[i] + 2.0 * tr_yz_yzz[i] - 2.0 * tr_yz_yyyzz[i] * tke_0 - 2.0 * tr_yyz_yyzz[i] * tbe_0 - 2.0 * tr_xz_xyyzz[i] * tke_0 - 4.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_yyzz[i] * tbe_0 - 4.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_yzzz[i] = tr_z_yzzz[i] + tr_yz_zzz[i] - 2.0 * tr_yz_yyzzz[i] * tke_0 - 2.0 * tr_yyz_yzzz[i] * tbe_0 - 2.0 * tr_xz_xyzzz[i] * tke_0 - 2.0 * tr_xyz_xzzz[i] * tke_0 + 4.0 * tr_xyz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_yzzz[i] * tbe_0 - 2.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xyz_zzzz[i] = tr_z_zzzz[i] - 2.0 * tr_yz_yzzzz[i] * tke_0 - 2.0 * tr_yyz_zzzz[i] * tbe_0 - 2.0 * tr_xz_xzzzz[i] * tke_0 + 4.0 * tr_xyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxz_zzzz[i] * tbe_0 + 4.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 225-240 components of targeted buffer : FG

    auto tr_0_0_xy_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 225);

    auto tr_0_0_xy_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 226);

    auto tr_0_0_xy_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 227);

    auto tr_0_0_xy_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 228);

    auto tr_0_0_xy_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 229);

    auto tr_0_0_xy_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 230);

    auto tr_0_0_xy_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 231);

    auto tr_0_0_xy_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 232);

    auto tr_0_0_xy_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 233);

    auto tr_0_0_xy_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 234);

    auto tr_0_0_xy_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 235);

    auto tr_0_0_xy_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 236);

    auto tr_0_0_xy_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 237);

    auto tr_0_0_xy_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 238);

    auto tr_0_0_xy_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 239);

    #pragma omp simd aligned(tr_0_0_xy_xzz_xxxx, tr_0_0_xy_xzz_xxxy, tr_0_0_xy_xzz_xxxz, tr_0_0_xy_xzz_xxyy, tr_0_0_xy_xzz_xxyz, tr_0_0_xy_xzz_xxzz, tr_0_0_xy_xzz_xyyy, tr_0_0_xy_xzz_xyyz, tr_0_0_xy_xzz_xyzz, tr_0_0_xy_xzz_xzzz, tr_0_0_xy_xzz_yyyy, tr_0_0_xy_xzz_yyyz, tr_0_0_xy_xzz_yyzz, tr_0_0_xy_xzz_yzzz, tr_0_0_xy_xzz_zzzz, tr_xxyzz_xxxx, tr_xxyzz_xxxy, tr_xxyzz_xxxz, tr_xxyzz_xxyy, tr_xxyzz_xxyz, tr_xxyzz_xxzz, tr_xxyzz_xyyy, tr_xxyzz_xyyz, tr_xxyzz_xyzz, tr_xxyzz_xzzz, tr_xxyzz_yyyy, tr_xxyzz_yyyz, tr_xxyzz_yyzz, tr_xxyzz_yzzz, tr_xxyzz_zzzz, tr_xxzz_xxx, tr_xxzz_xxxxy, tr_xxzz_xxxyy, tr_xxzz_xxxyz, tr_xxzz_xxy, tr_xxzz_xxyyy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xyy, tr_xxzz_xyyyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_yyy, tr_xxzz_yyyyy, tr_xxzz_yyyyz, tr_xxzz_yyyzz, tr_xxzz_yyz, tr_xxzz_yyzzz, tr_xxzz_yzz, tr_xxzz_yzzzz, tr_xxzz_zzz, tr_xyzz_xxx, tr_xyzz_xxxxx, tr_xyzz_xxxxy, tr_xyzz_xxxxz, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyz, tr_xyzz_yzz, tr_xyzz_zzz, tr_xzz_xx, tr_xzz_xxxx, tr_xzz_xxxxxy, tr_xzz_xxxxyy, tr_xzz_xxxxyz, tr_xzz_xxxy, tr_xzz_xxxyyy, tr_xzz_xxxyyz, tr_xzz_xxxyzz, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyyyy, tr_xzz_xxyyyz, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxyzzz, tr_xzz_xxzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyyyy, tr_xzz_xyyyyz, tr_xzz_xyyyzz, tr_xzz_xyyz, tr_xzz_xyyzzz, tr_xzz_xyzz, tr_xzz_xyzzzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_yy, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_zz, tr_yzz_xxxx, tr_yzz_xxxy, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyz, tr_yzz_xxzz, tr_yzz_xyyy, tr_yzz_xyyz, tr_yzz_xyzz, tr_yzz_xzzz, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yzzz, tr_yzz_zzzz, tr_zz_xxx, tr_zz_xxxxy, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_yyy, tr_zz_yyyyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_xzz_xxxx[i] = -2.0 * tr_zz_xxxxy[i] * tke_0 - 2.0 * tr_yzz_xxxx[i] * tbe_0 - 8.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xxxy[i] = tr_zz_xxx[i] - 2.0 * tr_zz_xxxyy[i] * tke_0 - 2.0 * tr_yzz_xxxy[i] * tbe_0 + 3.0 * tr_xzz_xx[i] - 6.0 * tr_xzz_xxyy[i] * tke_0 - 2.0 * tr_xzz_xxxx[i] * tke_0 + 4.0 * tr_xzz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxzz_xxx[i] * tbe_0 + 4.0 * tr_xxzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xxxz[i] = -2.0 * tr_zz_xxxyz[i] * tke_0 - 2.0 * tr_yzz_xxxz[i] * tbe_0 - 6.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xxyy[i] = 2.0 * tr_zz_xxy[i] - 2.0 * tr_zz_xxyyy[i] * tke_0 - 2.0 * tr_yzz_xxyy[i] * tbe_0 + 4.0 * tr_xzz_xy[i] - 4.0 * tr_xzz_xyyy[i] * tke_0 - 4.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxzz_xxy[i] * tbe_0 + 4.0 * tr_xxzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xxyz[i] = tr_zz_xxz[i] - 2.0 * tr_zz_xxyyz[i] * tke_0 - 2.0 * tr_yzz_xxyz[i] * tbe_0 + 2.0 * tr_xzz_xz[i] - 4.0 * tr_xzz_xyyz[i] * tke_0 - 2.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxzz_xxz[i] * tbe_0 + 4.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xxzz[i] = -2.0 * tr_zz_xxyzz[i] * tke_0 - 2.0 * tr_yzz_xxzz[i] * tbe_0 - 4.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xyyy[i] = 3.0 * tr_zz_xyy[i] - 2.0 * tr_zz_xyyyy[i] * tke_0 - 2.0 * tr_yzz_xyyy[i] * tbe_0 + 3.0 * tr_xzz_yy[i] - 2.0 * tr_xzz_yyyy[i] * tke_0 - 6.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xxzz_xyy[i] * tbe_0 + 4.0 * tr_xxzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xyyz[i] = 2.0 * tr_zz_xyz[i] - 2.0 * tr_zz_xyyyz[i] * tke_0 - 2.0 * tr_yzz_xyyz[i] * tbe_0 + 2.0 * tr_xzz_yz[i] - 2.0 * tr_xzz_yyyz[i] * tke_0 - 4.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxzz_xyz[i] * tbe_0 + 4.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xyzz[i] = tr_zz_xzz[i] - 2.0 * tr_zz_xyyzz[i] * tke_0 - 2.0 * tr_yzz_xyzz[i] * tbe_0 + tr_xzz_zz[i] - 2.0 * tr_xzz_yyzz[i] * tke_0 - 2.0 * tr_xzz_xxzz[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxzz_xzz[i] * tbe_0 + 4.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_xzzz[i] = -2.0 * tr_zz_xyzzz[i] * tke_0 - 2.0 * tr_yzz_xzzz[i] * tbe_0 - 2.0 * tr_xzz_yzzz[i] * tke_0 + 4.0 * tr_xzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_yyyy[i] = 4.0 * tr_zz_yyy[i] - 2.0 * tr_zz_yyyyy[i] * tke_0 - 2.0 * tr_yzz_yyyy[i] * tbe_0 - 8.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 - 8.0 * tr_xxzz_yyy[i] * tbe_0 + 4.0 * tr_xxzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_yyyz[i] = 3.0 * tr_zz_yyz[i] - 2.0 * tr_zz_yyyyz[i] * tke_0 - 2.0 * tr_yzz_yyyz[i] * tbe_0 - 6.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xxzz_yyz[i] * tbe_0 + 4.0 * tr_xxzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_yyzz[i] = 2.0 * tr_zz_yzz[i] - 2.0 * tr_zz_yyyzz[i] * tke_0 - 2.0 * tr_yzz_yyzz[i] * tbe_0 - 4.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxzz_yzz[i] * tbe_0 + 4.0 * tr_xxzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_yzzz[i] = tr_zz_zzz[i] - 2.0 * tr_zz_yyzzz[i] * tke_0 - 2.0 * tr_yzz_yzzz[i] * tbe_0 - 2.0 * tr_xzz_xzzz[i] * tke_0 + 4.0 * tr_xzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxzz_zzz[i] * tbe_0 + 4.0 * tr_xxzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_xzz_zzzz[i] = -2.0 * tr_zz_yzzzz[i] * tke_0 - 2.0 * tr_yzz_zzzz[i] * tbe_0 + 4.0 * tr_xzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 240-255 components of targeted buffer : FG

    auto tr_0_0_xy_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 240);

    auto tr_0_0_xy_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 241);

    auto tr_0_0_xy_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 242);

    auto tr_0_0_xy_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 243);

    auto tr_0_0_xy_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 244);

    auto tr_0_0_xy_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 245);

    auto tr_0_0_xy_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 246);

    auto tr_0_0_xy_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 247);

    auto tr_0_0_xy_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 248);

    auto tr_0_0_xy_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 249);

    auto tr_0_0_xy_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 250);

    auto tr_0_0_xy_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 251);

    auto tr_0_0_xy_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 252);

    auto tr_0_0_xy_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 253);

    auto tr_0_0_xy_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 254);

    #pragma omp simd aligned(tr_0_0_xy_yyy_xxxx, tr_0_0_xy_yyy_xxxy, tr_0_0_xy_yyy_xxxz, tr_0_0_xy_yyy_xxyy, tr_0_0_xy_yyy_xxyz, tr_0_0_xy_yyy_xxzz, tr_0_0_xy_yyy_xyyy, tr_0_0_xy_yyy_xyyz, tr_0_0_xy_yyy_xyzz, tr_0_0_xy_yyy_xzzz, tr_0_0_xy_yyy_yyyy, tr_0_0_xy_yyy_yyyz, tr_0_0_xy_yyy_yyzz, tr_0_0_xy_yyy_yzzz, tr_0_0_xy_yyy_zzzz, tr_xyy_xxxx, tr_xyy_xxxy, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyz, tr_xyy_xxzz, tr_xyy_xyyy, tr_xyy_xyyz, tr_xyy_xyzz, tr_xyy_xzzz, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yzzz, tr_xyy_zzzz, tr_xyyy_xxx, tr_xyyy_xxxxy, tr_xyyy_xxxyy, tr_xyyy_xxxyz, tr_xyyy_xxy, tr_xyyy_xxyyy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xyy, tr_xyyy_xyyyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_yyy, tr_xyyy_yyyyy, tr_xyyy_yyyyz, tr_xyyy_yyyzz, tr_xyyy_yyz, tr_xyyy_yyzzz, tr_xyyy_yzz, tr_xyyy_yzzzz, tr_xyyy_zzz, tr_xyyyy_xxxx, tr_xyyyy_xxxy, tr_xyyyy_xxxz, tr_xyyyy_xxyy, tr_xyyyy_xxyz, tr_xyyyy_xxzz, tr_xyyyy_xyyy, tr_xyyyy_xyyz, tr_xyyyy_xyzz, tr_xyyyy_xzzz, tr_xyyyy_yyyy, tr_xyyyy_yyyz, tr_xyyyy_yyzz, tr_xyyyy_yzzz, tr_xyyyy_zzzz, tr_yy_xxx, tr_yy_xxxxx, tr_yy_xxxxy, tr_yy_xxxxz, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyz, tr_yy_yzz, tr_yy_zzz, tr_yyy_xx, tr_yyy_xxxx, tr_yyy_xxxxxy, tr_yyy_xxxxyy, tr_yyy_xxxxyz, tr_yyy_xxxy, tr_yyy_xxxyyy, tr_yyy_xxxyyz, tr_yyy_xxxyzz, tr_yyy_xxxz, tr_yyy_xxyy, tr_yyy_xxyyyy, tr_yyy_xxyyyz, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxyzzz, tr_yyy_xxzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyyyy, tr_yyy_xyyyyz, tr_yyy_xyyyzz, tr_yyy_xyyz, tr_yyy_xyyzzz, tr_yyy_xyzz, tr_yyy_xyzzzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_yy, tr_yyy_yyyy, tr_yyy_yyyz, tr_yyy_yyzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_zz, tr_yyyy_xxx, tr_yyyy_xxxxx, tr_yyyy_xxxxy, tr_yyyy_xxxxz, tr_yyyy_xxxyy, tr_yyyy_xxxyz, tr_yyyy_xxxzz, tr_yyyy_xxy, tr_yyyy_xxyyy, tr_yyyy_xxyyz, tr_yyyy_xxyzz, tr_yyyy_xxz, tr_yyyy_xxzzz, tr_yyyy_xyy, tr_yyyy_xyyyy, tr_yyyy_xyyyz, tr_yyyy_xyyzz, tr_yyyy_xyz, tr_yyyy_xyzzz, tr_yyyy_xzz, tr_yyyy_xzzzz, tr_yyyy_yyy, tr_yyyy_yyz, tr_yyyy_yzz, tr_yyyy_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_yyy_xxxx[i] = 12.0 * tr_yy_xxx[i] - 6.0 * tr_yy_xxxxx[i] * tke_0 - 8.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_yyyy_xxx[i] * tbe_0 + 4.0 * tr_yyyy_xxxxx[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxxx[i] * tbe_0 + 4.0 * tr_xyyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xxxy[i] = 9.0 * tr_yy_xxy[i] - 6.0 * tr_yy_xxxxy[i] * tke_0 + 3.0 * tr_yyy_xx[i] - 6.0 * tr_yyy_xxyy[i] * tke_0 - 2.0 * tr_yyy_xxxx[i] * tke_0 + 4.0 * tr_yyy_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_yyyy_xxy[i] * tbe_0 + 4.0 * tr_yyyy_xxxxy[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxxy[i] * tbe_0 - 2.0 * tr_xyyy_xxx[i] * tbe_0 + 4.0 * tr_xyyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xxxz[i] = 9.0 * tr_yy_xxz[i] - 6.0 * tr_yy_xxxxz[i] * tke_0 - 6.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yyyy_xxz[i] * tbe_0 + 4.0 * tr_yyyy_xxxxz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxxz[i] * tbe_0 + 4.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xxyy[i] = 6.0 * tr_yy_xyy[i] - 6.0 * tr_yy_xxxyy[i] * tke_0 + 4.0 * tr_yyy_xy[i] - 4.0 * tr_yyy_xyyy[i] * tke_0 - 4.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xyy[i] * tbe_0 + 4.0 * tr_yyyy_xxxyy[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxyy[i] * tbe_0 - 4.0 * tr_xyyy_xxy[i] * tbe_0 + 4.0 * tr_xyyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xxyz[i] = 6.0 * tr_yy_xyz[i] - 6.0 * tr_yy_xxxyz[i] * tke_0 + 2.0 * tr_yyy_xz[i] - 4.0 * tr_yyy_xyyz[i] * tke_0 - 2.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xyz[i] * tbe_0 + 4.0 * tr_yyyy_xxxyz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxyz[i] * tbe_0 - 2.0 * tr_xyyy_xxz[i] * tbe_0 + 4.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xxzz[i] = 6.0 * tr_yy_xzz[i] - 6.0 * tr_yy_xxxzz[i] * tke_0 - 4.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xzz[i] * tbe_0 + 4.0 * tr_yyyy_xxxzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xxzz[i] * tbe_0 + 4.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xyyy[i] = 3.0 * tr_yy_yyy[i] - 6.0 * tr_yy_xxyyy[i] * tke_0 + 3.0 * tr_yyy_yy[i] - 2.0 * tr_yyy_yyyy[i] * tke_0 - 6.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_yyyy_yyy[i] * tbe_0 + 4.0 * tr_yyyy_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xyyy[i] * tbe_0 - 6.0 * tr_xyyy_xyy[i] * tbe_0 + 4.0 * tr_xyyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xyyz[i] = 3.0 * tr_yy_yyz[i] - 6.0 * tr_yy_xxyyz[i] * tke_0 + 2.0 * tr_yyy_yz[i] - 2.0 * tr_yyy_yyyz[i] * tke_0 - 4.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyyy_yyz[i] * tbe_0 + 4.0 * tr_yyyy_xxyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xyyz[i] * tbe_0 - 4.0 * tr_xyyy_xyz[i] * tbe_0 + 4.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xyzz[i] = 3.0 * tr_yy_yzz[i] - 6.0 * tr_yy_xxyzz[i] * tke_0 + tr_yyy_zz[i] - 2.0 * tr_yyy_yyzz[i] * tke_0 - 2.0 * tr_yyy_xxzz[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyy_yzz[i] * tbe_0 + 4.0 * tr_yyyy_xxyzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xyzz[i] * tbe_0 - 2.0 * tr_xyyy_xzz[i] * tbe_0 + 4.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_xzzz[i] = 3.0 * tr_yy_zzz[i] - 6.0 * tr_yy_xxzzz[i] * tke_0 - 2.0 * tr_yyy_yzzz[i] * tke_0 + 4.0 * tr_yyy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyy_zzz[i] * tbe_0 + 4.0 * tr_yyyy_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_xzzz[i] * tbe_0 + 4.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_yyyy[i] = -6.0 * tr_yy_xyyyy[i] * tke_0 - 8.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_yyyy_xyyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_yyyy[i] * tbe_0 - 8.0 * tr_xyyy_yyy[i] * tbe_0 + 4.0 * tr_xyyy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_yyyz[i] = -6.0 * tr_yy_xyyyz[i] * tke_0 - 6.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yyyy_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_yyyz[i] * tbe_0 - 6.0 * tr_xyyy_yyz[i] * tbe_0 + 4.0 * tr_xyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_yyzz[i] = -6.0 * tr_yy_xyyzz[i] * tke_0 - 4.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyy_xyyzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_yyzz[i] * tbe_0 - 4.0 * tr_xyyy_yzz[i] * tbe_0 + 4.0 * tr_xyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_yzzz[i] = -6.0 * tr_yy_xyzzz[i] * tke_0 - 2.0 * tr_yyy_xzzz[i] * tke_0 + 4.0 * tr_yyy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyy_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_yzzz[i] * tbe_0 - 2.0 * tr_xyyy_zzz[i] * tbe_0 + 4.0 * tr_xyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyy_zzzz[i] = -6.0 * tr_yy_xzzzz[i] * tke_0 + 4.0 * tr_yyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyy_xzzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyy_zzzz[i] * tbe_0 + 4.0 * tr_xyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 255-270 components of targeted buffer : FG

    auto tr_0_0_xy_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 255);

    auto tr_0_0_xy_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 256);

    auto tr_0_0_xy_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 257);

    auto tr_0_0_xy_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 258);

    auto tr_0_0_xy_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 259);

    auto tr_0_0_xy_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 260);

    auto tr_0_0_xy_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 261);

    auto tr_0_0_xy_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 262);

    auto tr_0_0_xy_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 263);

    auto tr_0_0_xy_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 264);

    auto tr_0_0_xy_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 265);

    auto tr_0_0_xy_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 266);

    auto tr_0_0_xy_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 267);

    auto tr_0_0_xy_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 268);

    auto tr_0_0_xy_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 269);

    #pragma omp simd aligned(tr_0_0_xy_yyz_xxxx, tr_0_0_xy_yyz_xxxy, tr_0_0_xy_yyz_xxxz, tr_0_0_xy_yyz_xxyy, tr_0_0_xy_yyz_xxyz, tr_0_0_xy_yyz_xxzz, tr_0_0_xy_yyz_xyyy, tr_0_0_xy_yyz_xyyz, tr_0_0_xy_yyz_xyzz, tr_0_0_xy_yyz_xzzz, tr_0_0_xy_yyz_yyyy, tr_0_0_xy_yyz_yyyz, tr_0_0_xy_yyz_yyzz, tr_0_0_xy_yyz_yzzz, tr_0_0_xy_yyz_zzzz, tr_xyyyz_xxxx, tr_xyyyz_xxxy, tr_xyyyz_xxxz, tr_xyyyz_xxyy, tr_xyyyz_xxyz, tr_xyyyz_xxzz, tr_xyyyz_xyyy, tr_xyyyz_xyyz, tr_xyyyz_xyzz, tr_xyyyz_xzzz, tr_xyyyz_yyyy, tr_xyyyz_yyyz, tr_xyyyz_yyzz, tr_xyyyz_yzzz, tr_xyyyz_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxy, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_yyy, tr_xyyz_yyyyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, tr_yyyz_xxx, tr_yyyz_xxxxx, tr_yyyz_xxxxy, tr_yyyz_xxxxz, tr_yyyz_xxxyy, tr_yyyz_xxxyz, tr_yyyz_xxxzz, tr_yyyz_xxy, tr_yyyz_xxyyy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xxzzz, tr_yyyz_xyy, tr_yyyz_xyyyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_xzzzz, tr_yyyz_yyy, tr_yyyz_yyz, tr_yyyz_yzz, tr_yyyz_zzz, tr_yyz_xx, tr_yyz_xxxx, tr_yyz_xxxxxy, tr_yyz_xxxxyy, tr_yyz_xxxxyz, tr_yyz_xxxy, tr_yyz_xxxyyy, tr_yyz_xxxyyz, tr_yyz_xxxyzz, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyyyy, tr_yyz_xxyyyz, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxyzzz, tr_yyz_xxzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyyyy, tr_yyz_xyyyyz, tr_yyz_xyyyzz, tr_yyz_xyyz, tr_yyz_xyyzzz, tr_yyz_xyzz, tr_yyz_xyzzzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_yy, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_zz, tr_yz_xxx, tr_yz_xxxxx, tr_yz_xxxxy, tr_yz_xxxxz, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyz, tr_yz_yzz, tr_yz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_yyz_xxxx[i] = 8.0 * tr_yz_xxx[i] - 4.0 * tr_yz_xxxxx[i] * tke_0 - 8.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xxx[i] * tbe_0 + 4.0 * tr_yyyz_xxxxx[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xxxy[i] = 6.0 * tr_yz_xxy[i] - 4.0 * tr_yz_xxxxy[i] * tke_0 + 3.0 * tr_yyz_xx[i] - 6.0 * tr_yyz_xxyy[i] * tke_0 - 2.0 * tr_yyz_xxxx[i] * tke_0 + 4.0 * tr_yyz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_xxy[i] * tbe_0 + 4.0 * tr_yyyz_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 - 2.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xxxz[i] = 6.0 * tr_yz_xxz[i] - 4.0 * tr_yz_xxxxz[i] * tke_0 - 6.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_xxz[i] * tbe_0 + 4.0 * tr_yyyz_xxxxz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xxyy[i] = 4.0 * tr_yz_xyy[i] - 4.0 * tr_yz_xxxyy[i] * tke_0 + 4.0 * tr_yyz_xy[i] - 4.0 * tr_yyz_xyyy[i] * tke_0 - 4.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyy[i] * tbe_0 + 4.0 * tr_yyyz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 - 4.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xxyz[i] = 4.0 * tr_yz_xyz[i] - 4.0 * tr_yz_xxxyz[i] * tke_0 + 2.0 * tr_yyz_xz[i] - 4.0 * tr_yyz_xyyz[i] * tke_0 - 2.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyz[i] * tbe_0 + 4.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 - 2.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xxzz[i] = 4.0 * tr_yz_xzz[i] - 4.0 * tr_yz_xxxzz[i] * tke_0 - 4.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xzz[i] * tbe_0 + 4.0 * tr_yyyz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xyyy[i] = 2.0 * tr_yz_yyy[i] - 4.0 * tr_yz_xxyyy[i] * tke_0 + 3.0 * tr_yyz_yy[i] - 2.0 * tr_yyz_yyyy[i] * tke_0 - 6.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yyy[i] * tbe_0 + 4.0 * tr_yyyz_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 - 6.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xyyz[i] = 2.0 * tr_yz_yyz[i] - 4.0 * tr_yz_xxyyz[i] * tke_0 + 2.0 * tr_yyz_yz[i] - 2.0 * tr_yyz_yyyz[i] * tke_0 - 4.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yyz[i] * tbe_0 + 4.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xyzz[i] = 2.0 * tr_yz_yzz[i] - 4.0 * tr_yz_xxyzz[i] * tke_0 + tr_yyz_zz[i] - 2.0 * tr_yyz_yyzz[i] * tke_0 - 2.0 * tr_yyz_xxzz[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yzz[i] * tbe_0 + 4.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 - 2.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_xzzz[i] = 2.0 * tr_yz_zzz[i] - 4.0 * tr_yz_xxzzz[i] * tke_0 - 2.0 * tr_yyz_yzzz[i] * tke_0 + 4.0 * tr_yyz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_zzz[i] * tbe_0 + 4.0 * tr_yyyz_xxzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_yyyy[i] = -4.0 * tr_yz_xyyyy[i] * tke_0 - 8.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 - 8.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_yyyz[i] = -4.0 * tr_yz_xyyyz[i] * tke_0 - 6.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 - 6.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_yyzz[i] = -4.0 * tr_yz_xyyzz[i] * tke_0 - 4.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 - 4.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_yzzz[i] = -4.0 * tr_yz_xyzzz[i] * tke_0 - 2.0 * tr_yyz_xzzz[i] * tke_0 + 4.0 * tr_yyz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 - 2.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yyz_zzzz[i] = -4.0 * tr_yz_xzzzz[i] * tke_0 + 4.0 * tr_yyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 + 4.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 270-285 components of targeted buffer : FG

    auto tr_0_0_xy_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 270);

    auto tr_0_0_xy_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 271);

    auto tr_0_0_xy_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 272);

    auto tr_0_0_xy_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 273);

    auto tr_0_0_xy_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 274);

    auto tr_0_0_xy_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 275);

    auto tr_0_0_xy_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 276);

    auto tr_0_0_xy_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 277);

    auto tr_0_0_xy_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 278);

    auto tr_0_0_xy_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 279);

    auto tr_0_0_xy_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 280);

    auto tr_0_0_xy_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 281);

    auto tr_0_0_xy_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 282);

    auto tr_0_0_xy_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 283);

    auto tr_0_0_xy_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 284);

    #pragma omp simd aligned(tr_0_0_xy_yzz_xxxx, tr_0_0_xy_yzz_xxxy, tr_0_0_xy_yzz_xxxz, tr_0_0_xy_yzz_xxyy, tr_0_0_xy_yzz_xxyz, tr_0_0_xy_yzz_xxzz, tr_0_0_xy_yzz_xyyy, tr_0_0_xy_yzz_xyyz, tr_0_0_xy_yzz_xyzz, tr_0_0_xy_yzz_xzzz, tr_0_0_xy_yzz_yyyy, tr_0_0_xy_yzz_yyyz, tr_0_0_xy_yzz_yyzz, tr_0_0_xy_yzz_yzzz, tr_0_0_xy_yzz_zzzz, tr_xyyzz_xxxx, tr_xyyzz_xxxy, tr_xyyzz_xxxz, tr_xyyzz_xxyy, tr_xyyzz_xxyz, tr_xyyzz_xxzz, tr_xyyzz_xyyy, tr_xyyzz_xyyz, tr_xyyzz_xyzz, tr_xyyzz_xzzz, tr_xyyzz_yyyy, tr_xyyzz_yyyz, tr_xyyzz_yyzz, tr_xyyzz_yzzz, tr_xyyzz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxy, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_yyy, tr_xyzz_yyyyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xzz_xxxx, tr_xzz_xxxy, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyz, tr_xzz_xxzz, tr_xzz_xyyy, tr_xzz_xyyz, tr_xzz_xyzz, tr_xzz_xzzz, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yzzz, tr_xzz_zzzz, tr_yyzz_xxx, tr_yyzz_xxxxx, tr_yyzz_xxxxy, tr_yyzz_xxxxz, tr_yyzz_xxxyy, tr_yyzz_xxxyz, tr_yyzz_xxxzz, tr_yyzz_xxy, tr_yyzz_xxyyy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xxzzz, tr_yyzz_xyy, tr_yyzz_xyyyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_xzzzz, tr_yyzz_yyy, tr_yyzz_yyz, tr_yyzz_yzz, tr_yyzz_zzz, tr_yzz_xx, tr_yzz_xxxx, tr_yzz_xxxxxy, tr_yzz_xxxxyy, tr_yzz_xxxxyz, tr_yzz_xxxy, tr_yzz_xxxyyy, tr_yzz_xxxyyz, tr_yzz_xxxyzz, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyyyy, tr_yzz_xxyyyz, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxyzzz, tr_yzz_xxzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyyyy, tr_yzz_xyyyyz, tr_yzz_xyyyzz, tr_yzz_xyyz, tr_yzz_xyyzzz, tr_yzz_xyzz, tr_yzz_xyzzzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_yy, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_zz, tr_zz_xxx, tr_zz_xxxxx, tr_zz_xxxxy, tr_zz_xxxxz, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyz, tr_zz_yzz, tr_zz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_yzz_xxxx[i] = 4.0 * tr_zz_xxx[i] - 2.0 * tr_zz_xxxxx[i] * tke_0 - 8.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xxx[i] * tbe_0 + 4.0 * tr_yyzz_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xxxy[i] = 3.0 * tr_zz_xxy[i] - 2.0 * tr_zz_xxxxy[i] * tke_0 + 3.0 * tr_yzz_xx[i] - 6.0 * tr_yzz_xxyy[i] * tke_0 - 2.0 * tr_yzz_xxxx[i] * tke_0 + 4.0 * tr_yzz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_xxy[i] * tbe_0 + 4.0 * tr_yyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxxy[i] * tbe_0 - 2.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xxxz[i] = 3.0 * tr_zz_xxz[i] - 2.0 * tr_zz_xxxxz[i] * tke_0 - 6.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_xxz[i] * tbe_0 + 4.0 * tr_yyzz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxxz[i] * tbe_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xxyy[i] = 2.0 * tr_zz_xyy[i] - 2.0 * tr_zz_xxxyy[i] * tke_0 + 4.0 * tr_yzz_xy[i] - 4.0 * tr_yzz_xyyy[i] * tke_0 - 4.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyy[i] * tbe_0 + 4.0 * tr_yyzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxyy[i] * tbe_0 - 4.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xxyz[i] = 2.0 * tr_zz_xyz[i] - 2.0 * tr_zz_xxxyz[i] * tke_0 + 2.0 * tr_yzz_xz[i] - 4.0 * tr_yzz_xyyz[i] * tke_0 - 2.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyz[i] * tbe_0 + 4.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxyz[i] * tbe_0 - 2.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xxzz[i] = 2.0 * tr_zz_xzz[i] - 2.0 * tr_zz_xxxzz[i] * tke_0 - 4.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xzz[i] * tbe_0 + 4.0 * tr_yyzz_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xxzz[i] * tbe_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xyyy[i] = tr_zz_yyy[i] - 2.0 * tr_zz_xxyyy[i] * tke_0 + 3.0 * tr_yzz_yy[i] - 2.0 * tr_yzz_yyyy[i] * tke_0 - 6.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yyy[i] * tbe_0 + 4.0 * tr_yyzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xyyy[i] * tbe_0 - 6.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xyyz[i] = tr_zz_yyz[i] - 2.0 * tr_zz_xxyyz[i] * tke_0 + 2.0 * tr_yzz_yz[i] - 2.0 * tr_yzz_yyyz[i] * tke_0 - 4.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yyz[i] * tbe_0 + 4.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xyyz[i] * tbe_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xyzz[i] = tr_zz_yzz[i] - 2.0 * tr_zz_xxyzz[i] * tke_0 + tr_yzz_zz[i] - 2.0 * tr_yzz_yyzz[i] * tke_0 - 2.0 * tr_yzz_xxzz[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yzz[i] * tbe_0 + 4.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xyzz[i] * tbe_0 - 2.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_xzzz[i] = tr_zz_zzz[i] - 2.0 * tr_zz_xxzzz[i] * tke_0 - 2.0 * tr_yzz_yzzz[i] * tke_0 + 4.0 * tr_yzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_zzz[i] * tbe_0 + 4.0 * tr_yyzz_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_xzzz[i] * tbe_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_yyyy[i] = -2.0 * tr_zz_xyyyy[i] * tke_0 - 8.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_yyyy[i] * tbe_0 - 8.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_yyyz[i] = -2.0 * tr_zz_xyyyz[i] * tke_0 - 6.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_yyyz[i] * tbe_0 - 6.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_yyzz[i] = -2.0 * tr_zz_xyyzz[i] * tke_0 - 4.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_yyzz[i] * tbe_0 - 4.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_yzzz[i] = -2.0 * tr_zz_xyzzz[i] * tke_0 - 2.0 * tr_yzz_xzzz[i] * tke_0 + 4.0 * tr_yzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_yzzz[i] * tbe_0 - 2.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_yzz_zzzz[i] = -2.0 * tr_zz_xzzzz[i] * tke_0 + 4.0 * tr_yzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzz_zzzz[i] * tbe_0 + 4.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 285-300 components of targeted buffer : FG

    auto tr_0_0_xy_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 285);

    auto tr_0_0_xy_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 286);

    auto tr_0_0_xy_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 287);

    auto tr_0_0_xy_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 288);

    auto tr_0_0_xy_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 289);

    auto tr_0_0_xy_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 290);

    auto tr_0_0_xy_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 291);

    auto tr_0_0_xy_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 292);

    auto tr_0_0_xy_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 293);

    auto tr_0_0_xy_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 294);

    auto tr_0_0_xy_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 295);

    auto tr_0_0_xy_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 296);

    auto tr_0_0_xy_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 297);

    auto tr_0_0_xy_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 298);

    auto tr_0_0_xy_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 299);

    #pragma omp simd aligned(tr_0_0_xy_zzz_xxxx, tr_0_0_xy_zzz_xxxy, tr_0_0_xy_zzz_xxxz, tr_0_0_xy_zzz_xxyy, tr_0_0_xy_zzz_xxyz, tr_0_0_xy_zzz_xxzz, tr_0_0_xy_zzz_xyyy, tr_0_0_xy_zzz_xyyz, tr_0_0_xy_zzz_xyzz, tr_0_0_xy_zzz_xzzz, tr_0_0_xy_zzz_yyyy, tr_0_0_xy_zzz_yyyz, tr_0_0_xy_zzz_yyzz, tr_0_0_xy_zzz_yzzz, tr_0_0_xy_zzz_zzzz, tr_xyzzz_xxxx, tr_xyzzz_xxxy, tr_xyzzz_xxxz, tr_xyzzz_xxyy, tr_xyzzz_xxyz, tr_xyzzz_xxzz, tr_xyzzz_xyyy, tr_xyzzz_xyyz, tr_xyzzz_xyzz, tr_xyzzz_xzzz, tr_xyzzz_yyyy, tr_xyzzz_yyyz, tr_xyzzz_yyzz, tr_xyzzz_yzzz, tr_xyzzz_zzzz, tr_xzzz_xxx, tr_xzzz_xxxxy, tr_xzzz_xxxyy, tr_xzzz_xxxyz, tr_xzzz_xxy, tr_xzzz_xxyyy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xyy, tr_xzzz_xyyyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_yyy, tr_xzzz_yyyyy, tr_xzzz_yyyyz, tr_xzzz_yyyzz, tr_xzzz_yyz, tr_xzzz_yyzzz, tr_xzzz_yzz, tr_xzzz_yzzzz, tr_xzzz_zzz, tr_yzzz_xxx, tr_yzzz_xxxxx, tr_yzzz_xxxxy, tr_yzzz_xxxxz, tr_yzzz_xxxyy, tr_yzzz_xxxyz, tr_yzzz_xxxzz, tr_yzzz_xxy, tr_yzzz_xxyyy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xxzzz, tr_yzzz_xyy, tr_yzzz_xyyyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_xzzzz, tr_yzzz_yyy, tr_yzzz_yyz, tr_yzzz_yzz, tr_yzzz_zzz, tr_zzz_xx, tr_zzz_xxxx, tr_zzz_xxxxxy, tr_zzz_xxxxyy, tr_zzz_xxxxyz, tr_zzz_xxxy, tr_zzz_xxxyyy, tr_zzz_xxxyyz, tr_zzz_xxxyzz, tr_zzz_xxxz, tr_zzz_xxyy, tr_zzz_xxyyyy, tr_zzz_xxyyyz, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxyzzz, tr_zzz_xxzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyyyy, tr_zzz_xyyyyz, tr_zzz_xyyyzz, tr_zzz_xyyz, tr_zzz_xyyzzz, tr_zzz_xyzz, tr_zzz_xyzzzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_yy, tr_zzz_yyyy, tr_zzz_yyyz, tr_zzz_yyzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_zz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xy_zzz_xxxx[i] = -8.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxxxy[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xxx[i] * tbe_0 + 4.0 * tr_yzzz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xzzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xxxy[i] = 3.0 * tr_zzz_xx[i] - 6.0 * tr_zzz_xxyy[i] * tke_0 - 2.0 * tr_zzz_xxxx[i] * tke_0 + 4.0 * tr_zzz_xxxxyy[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_xxy[i] * tbe_0 + 4.0 * tr_yzzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xzzz_xxx[i] * tbe_0 + 4.0 * tr_xzzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xxxz[i] = -6.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_xxz[i] * tbe_0 + 4.0 * tr_yzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xxyy[i] = 4.0 * tr_zzz_xy[i] - 4.0 * tr_zzz_xyyy[i] * tke_0 - 4.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyy[i] * tbe_0 + 4.0 * tr_yzzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xzzz_xxy[i] * tbe_0 + 4.0 * tr_xzzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xxyz[i] = 2.0 * tr_zzz_xz[i] - 4.0 * tr_zzz_xyyz[i] * tke_0 - 2.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyz[i] * tbe_0 + 4.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xzzz_xxz[i] * tbe_0 + 4.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xxzz[i] = -4.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xzz[i] * tbe_0 + 4.0 * tr_yzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xyyy[i] = 3.0 * tr_zzz_yy[i] - 2.0 * tr_zzz_yyyy[i] * tke_0 - 6.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxyyyy[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yyy[i] * tbe_0 + 4.0 * tr_yzzz_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xzzz_xyy[i] * tbe_0 + 4.0 * tr_xzzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xyyz[i] = 2.0 * tr_zzz_yz[i] - 2.0 * tr_zzz_yyyz[i] * tke_0 - 4.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yyz[i] * tbe_0 + 4.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xzzz_xyz[i] * tbe_0 + 4.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xyzz[i] = tr_zzz_zz[i] - 2.0 * tr_zzz_yyzz[i] * tke_0 - 2.0 * tr_zzz_xxzz[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yzz[i] * tbe_0 + 4.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzzz_xzz[i] * tbe_0 + 4.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_xzzz[i] = -2.0 * tr_zzz_yzzz[i] * tke_0 + 4.0 * tr_zzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_zzz[i] * tbe_0 + 4.0 * tr_yzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_yyyy[i] = -8.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyyy[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyyy[i] * tbe_0 * tke_0 - 8.0 * tr_xzzz_yyy[i] * tbe_0 + 4.0 * tr_xzzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_yyyz[i] = -6.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xzzz_yyz[i] * tbe_0 + 4.0 * tr_xzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_yyzz[i] = -4.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xzzz_yzz[i] * tbe_0 + 4.0 * tr_xzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_yzzz[i] = -2.0 * tr_zzz_xzzz[i] * tke_0 + 4.0 * tr_zzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xzzz_zzz[i] * tbe_0 + 4.0 * tr_xzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xy_zzz_zzzz[i] = 4.0 * tr_zzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 300-315 components of targeted buffer : FG

    auto tr_0_0_xz_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg + 300);

    auto tr_0_0_xz_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 301);

    auto tr_0_0_xz_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 302);

    auto tr_0_0_xz_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 303);

    auto tr_0_0_xz_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 304);

    auto tr_0_0_xz_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 305);

    auto tr_0_0_xz_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 306);

    auto tr_0_0_xz_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 307);

    auto tr_0_0_xz_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 308);

    auto tr_0_0_xz_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 309);

    auto tr_0_0_xz_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 310);

    auto tr_0_0_xz_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 311);

    auto tr_0_0_xz_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 312);

    auto tr_0_0_xz_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 313);

    auto tr_0_0_xz_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 314);

    #pragma omp simd aligned(tr_0_0_xz_xxx_xxxx, tr_0_0_xz_xxx_xxxy, tr_0_0_xz_xxx_xxxz, tr_0_0_xz_xxx_xxyy, tr_0_0_xz_xxx_xxyz, tr_0_0_xz_xxx_xxzz, tr_0_0_xz_xxx_xyyy, tr_0_0_xz_xxx_xyyz, tr_0_0_xz_xxx_xyzz, tr_0_0_xz_xxx_xzzz, tr_0_0_xz_xxx_yyyy, tr_0_0_xz_xxx_yyyz, tr_0_0_xz_xxx_yyzz, tr_0_0_xz_xxx_yzzz, tr_0_0_xz_xxx_zzzz, tr_xx_xxx, tr_xx_xxxxz, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xx_zzzzz, tr_xxx_xx, tr_xxx_xxxx, tr_xxx_xxxxxz, tr_xxx_xxxxyz, tr_xxx_xxxxzz, tr_xxx_xxxy, tr_xxx_xxxyyz, tr_xxx_xxxyzz, tr_xxx_xxxz, tr_xxx_xxxzzz, tr_xxx_xxyy, tr_xxx_xxyyyz, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxyzzz, tr_xxx_xxzz, tr_xxx_xxzzzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyyyz, tr_xxx_xyyyzz, tr_xxx_xyyz, tr_xxx_xyyzzz, tr_xxx_xyzz, tr_xxx_xyzzzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_xzzzzz, tr_xxx_yy, tr_xxx_yyyz, tr_xxx_yyzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_zz, tr_xxx_zzzz, tr_xxxx_xxx, tr_xxxx_xxxxz, tr_xxxx_xxxyz, tr_xxxx_xxxzz, tr_xxxx_xxy, tr_xxxx_xxyyz, tr_xxxx_xxyzz, tr_xxxx_xxz, tr_xxxx_xxzzz, tr_xxxx_xyy, tr_xxxx_xyyyz, tr_xxxx_xyyzz, tr_xxxx_xyz, tr_xxxx_xyzzz, tr_xxxx_xzz, tr_xxxx_xzzzz, tr_xxxx_yyy, tr_xxxx_yyyyz, tr_xxxx_yyyzz, tr_xxxx_yyz, tr_xxxx_yyzzz, tr_xxxx_yzz, tr_xxxx_yzzzz, tr_xxxx_zzz, tr_xxxx_zzzzz, tr_xxxxz_xxxx, tr_xxxxz_xxxy, tr_xxxxz_xxxz, tr_xxxxz_xxyy, tr_xxxxz_xxyz, tr_xxxxz_xxzz, tr_xxxxz_xyyy, tr_xxxxz_xyyz, tr_xxxxz_xyzz, tr_xxxxz_xzzz, tr_xxxxz_yyyy, tr_xxxxz_yyyz, tr_xxxxz_yyzz, tr_xxxxz_yzzz, tr_xxxxz_zzzz, tr_xxxz_xxx, tr_xxxz_xxxxx, tr_xxxz_xxxxy, tr_xxxz_xxxxz, tr_xxxz_xxxyy, tr_xxxz_xxxyz, tr_xxxz_xxxzz, tr_xxxz_xxy, tr_xxxz_xxyyy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xxzzz, tr_xxxz_xyy, tr_xxxz_xyyyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_xzzzz, tr_xxxz_yyy, tr_xxxz_yyz, tr_xxxz_yzz, tr_xxxz_zzz, tr_xxz_xxxx, tr_xxz_xxxy, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyz, tr_xxz_xxzz, tr_xxz_xyyy, tr_xxz_xyyz, tr_xxz_xyzz, tr_xxz_xzzz, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yzzz, tr_xxz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xxx_xxxx[i] = -6.0 * tr_xx_xxxxz[i] * tke_0 - 6.0 * tr_xxz_xxxx[i] * tbe_0 - 8.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xxx[i] * tbe_0 + 4.0 * tr_xxxz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xxxy[i] = -6.0 * tr_xx_xxxyz[i] * tke_0 - 6.0 * tr_xxz_xxxy[i] * tbe_0 - 6.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxxz_xxy[i] * tbe_0 + 4.0 * tr_xxxz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xxxz[i] = 3.0 * tr_xx_xxx[i] - 6.0 * tr_xx_xxxzz[i] * tke_0 - 6.0 * tr_xxz_xxxz[i] * tbe_0 + 3.0 * tr_xxx_xx[i] - 6.0 * tr_xxx_xxzz[i] * tke_0 - 2.0 * tr_xxx_xxxx[i] * tke_0 + 4.0 * tr_xxx_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xxxz_xxz[i] * tbe_0 + 4.0 * tr_xxxz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xxx[i] * tbe_0 + 4.0 * tr_xxxx_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xxyy[i] = -6.0 * tr_xx_xxyyz[i] * tke_0 - 6.0 * tr_xxz_xxyy[i] * tbe_0 - 4.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xyy[i] * tbe_0 + 4.0 * tr_xxxz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xxyz[i] = 3.0 * tr_xx_xxy[i] - 6.0 * tr_xx_xxyzz[i] * tke_0 - 6.0 * tr_xxz_xxyz[i] * tbe_0 + 2.0 * tr_xxx_xy[i] - 4.0 * tr_xxx_xyzz[i] * tke_0 - 2.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xyz[i] * tbe_0 + 4.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xxy[i] * tbe_0 + 4.0 * tr_xxxx_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xxzz[i] = 6.0 * tr_xx_xxz[i] - 6.0 * tr_xx_xxzzz[i] * tke_0 - 6.0 * tr_xxz_xxzz[i] * tbe_0 + 4.0 * tr_xxx_xz[i] - 4.0 * tr_xxx_xzzz[i] * tke_0 - 4.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xzz[i] * tbe_0 + 4.0 * tr_xxxz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_xxz[i] * tbe_0 + 4.0 * tr_xxxx_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xyyy[i] = -6.0 * tr_xx_xyyyz[i] * tke_0 - 6.0 * tr_xxz_xyyy[i] * tbe_0 - 2.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_yyy[i] * tbe_0 + 4.0 * tr_xxxz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xyyz[i] = 3.0 * tr_xx_xyy[i] - 6.0 * tr_xx_xyyzz[i] * tke_0 - 6.0 * tr_xxz_xyyz[i] * tbe_0 + tr_xxx_yy[i] - 2.0 * tr_xxx_yyzz[i] * tke_0 - 2.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_yyz[i] * tbe_0 + 4.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_xyy[i] * tbe_0 + 4.0 * tr_xxxx_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xyzz[i] = 6.0 * tr_xx_xyz[i] - 6.0 * tr_xx_xyzzz[i] * tke_0 - 6.0 * tr_xxz_xyzz[i] * tbe_0 + 2.0 * tr_xxx_yz[i] - 2.0 * tr_xxx_yzzz[i] * tke_0 - 4.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_yzz[i] * tbe_0 + 4.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_xyz[i] * tbe_0 + 4.0 * tr_xxxx_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_xzzz[i] = 9.0 * tr_xx_xzz[i] - 6.0 * tr_xx_xzzzz[i] * tke_0 - 6.0 * tr_xxz_xzzz[i] * tbe_0 + 3.0 * tr_xxx_zz[i] - 2.0 * tr_xxx_zzzz[i] * tke_0 - 6.0 * tr_xxx_xxzz[i] * tke_0 + 4.0 * tr_xxx_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_zzz[i] * tbe_0 + 4.0 * tr_xxxz_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxx_xzz[i] * tbe_0 + 4.0 * tr_xxxx_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_yyyy[i] = -6.0 * tr_xx_yyyyz[i] * tke_0 - 6.0 * tr_xxz_yyyy[i] * tbe_0 + 4.0 * tr_xxx_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxx_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_yyyz[i] = 3.0 * tr_xx_yyy[i] - 6.0 * tr_xx_yyyzz[i] * tke_0 - 6.0 * tr_xxz_yyyz[i] * tbe_0 - 2.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxx_yyy[i] * tbe_0 + 4.0 * tr_xxxx_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_yyzz[i] = 6.0 * tr_xx_yyz[i] - 6.0 * tr_xx_yyzzz[i] * tke_0 - 6.0 * tr_xxz_yyzz[i] * tbe_0 - 4.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxx_yyz[i] * tbe_0 + 4.0 * tr_xxxx_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_yzzz[i] = 9.0 * tr_xx_yzz[i] - 6.0 * tr_xx_yzzzz[i] * tke_0 - 6.0 * tr_xxz_yzzz[i] * tbe_0 - 6.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxx_yzz[i] * tbe_0 + 4.0 * tr_xxxx_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxx_zzzz[i] = 12.0 * tr_xx_zzz[i] - 6.0 * tr_xx_zzzzz[i] * tke_0 - 6.0 * tr_xxz_zzzz[i] * tbe_0 - 8.0 * tr_xxx_xzzz[i] * tke_0 + 4.0 * tr_xxx_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xxxx_zzz[i] * tbe_0 + 4.0 * tr_xxxx_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxxz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 315-330 components of targeted buffer : FG

    auto tr_0_0_xz_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 315);

    auto tr_0_0_xz_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 316);

    auto tr_0_0_xz_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 317);

    auto tr_0_0_xz_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 318);

    auto tr_0_0_xz_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 319);

    auto tr_0_0_xz_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 320);

    auto tr_0_0_xz_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 321);

    auto tr_0_0_xz_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 322);

    auto tr_0_0_xz_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 323);

    auto tr_0_0_xz_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 324);

    auto tr_0_0_xz_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 325);

    auto tr_0_0_xz_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 326);

    auto tr_0_0_xz_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 327);

    auto tr_0_0_xz_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 328);

    auto tr_0_0_xz_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 329);

    #pragma omp simd aligned(tr_0_0_xz_xxy_xxxx, tr_0_0_xz_xxy_xxxy, tr_0_0_xz_xxy_xxxz, tr_0_0_xz_xxy_xxyy, tr_0_0_xz_xxy_xxyz, tr_0_0_xz_xxy_xxzz, tr_0_0_xz_xxy_xyyy, tr_0_0_xz_xxy_xyyz, tr_0_0_xz_xxy_xyzz, tr_0_0_xz_xxy_xzzz, tr_0_0_xz_xxy_yyyy, tr_0_0_xz_xxy_yyyz, tr_0_0_xz_xxy_yyzz, tr_0_0_xz_xxy_yzzz, tr_0_0_xz_xxy_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxz, tr_xxxy_xxxyz, tr_xxxy_xxxzz, tr_xxxy_xxy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xxzzz, tr_xxxy_xyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_xzzzz, tr_xxxy_yyy, tr_xxxy_yyyyz, tr_xxxy_yyyzz, tr_xxxy_yyz, tr_xxxy_yyzzz, tr_xxxy_yzz, tr_xxxy_yzzzz, tr_xxxy_zzz, tr_xxxy_zzzzz, tr_xxxyz_xxxx, tr_xxxyz_xxxy, tr_xxxyz_xxxz, tr_xxxyz_xxyy, tr_xxxyz_xxyz, tr_xxxyz_xxzz, tr_xxxyz_xyyy, tr_xxxyz_xyyz, tr_xxxyz_xyzz, tr_xxxyz_xzzz, tr_xxxyz_yyyy, tr_xxxyz_yyyz, tr_xxxyz_yyzz, tr_xxxyz_yzzz, tr_xxxyz_zzzz, tr_xxy_xx, tr_xxy_xxxx, tr_xxy_xxxxxz, tr_xxy_xxxxyz, tr_xxy_xxxxzz, tr_xxy_xxxy, tr_xxy_xxxyyz, tr_xxy_xxxyzz, tr_xxy_xxxz, tr_xxy_xxxzzz, tr_xxy_xxyy, tr_xxy_xxyyyz, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxyzzz, tr_xxy_xxzz, tr_xxy_xxzzzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyyyz, tr_xxy_xyyyzz, tr_xxy_xyyz, tr_xxy_xyyzzz, tr_xxy_xyzz, tr_xxy_xyzzzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_xzzzzz, tr_xxy_yy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_zz, tr_xxy_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxx, tr_xxyz_xxxxy, tr_xxyz_xxxxz, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyz, tr_xxyz_yzz, tr_xxyz_zzz, tr_xy_xxx, tr_xy_xxxxz, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xy_zzzzz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xxy_xxxx[i] = -4.0 * tr_xy_xxxxz[i] * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 - 8.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xxxy[i] = -4.0 * tr_xy_xxxyz[i] * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 - 6.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xxxz[i] = 2.0 * tr_xy_xxx[i] - 4.0 * tr_xy_xxxzz[i] * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 + 3.0 * tr_xxy_xx[i] - 6.0 * tr_xxy_xxzz[i] * tke_0 - 2.0 * tr_xxy_xxxx[i] * tke_0 + 4.0 * tr_xxy_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xxx[i] * tbe_0 + 4.0 * tr_xxxy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xxyy[i] = -4.0 * tr_xy_xxyyz[i] * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 - 4.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xxyz[i] = 2.0 * tr_xy_xxy[i] - 4.0 * tr_xy_xxyzz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 + 2.0 * tr_xxy_xy[i] - 4.0 * tr_xxy_xyzz[i] * tke_0 - 2.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xxy[i] * tbe_0 + 4.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xxzz[i] = 4.0 * tr_xy_xxz[i] - 4.0 * tr_xy_xxzzz[i] * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 + 4.0 * tr_xxy_xz[i] - 4.0 * tr_xxy_xzzz[i] * tke_0 - 4.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_xxz[i] * tbe_0 + 4.0 * tr_xxxy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xyyy[i] = -4.0 * tr_xy_xyyyz[i] * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 - 2.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xyyz[i] = 2.0 * tr_xy_xyy[i] - 4.0 * tr_xy_xyyzz[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 + tr_xxy_yy[i] - 2.0 * tr_xxy_yyzz[i] * tke_0 - 2.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xyy[i] * tbe_0 + 4.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xyzz[i] = 4.0 * tr_xy_xyz[i] - 4.0 * tr_xy_xyzzz[i] * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 + 2.0 * tr_xxy_yz[i] - 2.0 * tr_xxy_yzzz[i] * tke_0 - 4.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_xyz[i] * tbe_0 + 4.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_xzzz[i] = 6.0 * tr_xy_xzz[i] - 4.0 * tr_xy_xzzzz[i] * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 + 3.0 * tr_xxy_zz[i] - 2.0 * tr_xxy_zzzz[i] * tke_0 - 6.0 * tr_xxy_xxzz[i] * tke_0 + 4.0 * tr_xxy_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxy_xzz[i] * tbe_0 + 4.0 * tr_xxxy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_yyyy[i] = -4.0 * tr_xy_yyyyz[i] * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 + 4.0 * tr_xxy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_yyyz[i] = 2.0 * tr_xy_yyy[i] - 4.0 * tr_xy_yyyzz[i] * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 - 2.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_yyy[i] * tbe_0 + 4.0 * tr_xxxy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_yyzz[i] = 4.0 * tr_xy_yyz[i] - 4.0 * tr_xy_yyzzz[i] * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 - 4.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_yyz[i] * tbe_0 + 4.0 * tr_xxxy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_yzzz[i] = 6.0 * tr_xy_yzz[i] - 4.0 * tr_xy_yzzzz[i] * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 - 6.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxy_yzz[i] * tbe_0 + 4.0 * tr_xxxy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxy_zzzz[i] = 8.0 * tr_xy_zzz[i] - 4.0 * tr_xy_zzzzz[i] * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 - 8.0 * tr_xxy_xzzz[i] * tke_0 + 4.0 * tr_xxy_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xxxy_zzz[i] * tbe_0 + 4.0 * tr_xxxy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 330-345 components of targeted buffer : FG

    auto tr_0_0_xz_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 330);

    auto tr_0_0_xz_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 331);

    auto tr_0_0_xz_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 332);

    auto tr_0_0_xz_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 333);

    auto tr_0_0_xz_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 334);

    auto tr_0_0_xz_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 335);

    auto tr_0_0_xz_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 336);

    auto tr_0_0_xz_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 337);

    auto tr_0_0_xz_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 338);

    auto tr_0_0_xz_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 339);

    auto tr_0_0_xz_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 340);

    auto tr_0_0_xz_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 341);

    auto tr_0_0_xz_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 342);

    auto tr_0_0_xz_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 343);

    auto tr_0_0_xz_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 344);

    #pragma omp simd aligned(tr_0_0_xz_xxz_xxxx, tr_0_0_xz_xxz_xxxy, tr_0_0_xz_xxz_xxxz, tr_0_0_xz_xxz_xxyy, tr_0_0_xz_xxz_xxyz, tr_0_0_xz_xxz_xxzz, tr_0_0_xz_xxz_xyyy, tr_0_0_xz_xxz_xyyz, tr_0_0_xz_xxz_xyzz, tr_0_0_xz_xxz_xzzz, tr_0_0_xz_xxz_yyyy, tr_0_0_xz_xxz_yyyz, tr_0_0_xz_xxz_yyzz, tr_0_0_xz_xxz_yzzz, tr_0_0_xz_xxz_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xx_xxx, tr_xx_xxxxx, tr_xx_xxxxy, tr_xx_xxxxz, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyz, tr_xx_yzz, tr_xx_zzz, tr_xxx_xxxx, tr_xxx_xxxy, tr_xxx_xxxz, tr_xxx_xxyy, tr_xxx_xxyz, tr_xxx_xxzz, tr_xxx_xyyy, tr_xxx_xyyz, tr_xxx_xyzz, tr_xxx_xzzz, tr_xxx_yyyy, tr_xxx_yyyz, tr_xxx_yyzz, tr_xxx_yzzz, tr_xxx_zzzz, tr_xxxz_xxx, tr_xxxz_xxxxz, tr_xxxz_xxxyz, tr_xxxz_xxxzz, tr_xxxz_xxy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xxzzz, tr_xxxz_xyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_xzzzz, tr_xxxz_yyy, tr_xxxz_yyyyz, tr_xxxz_yyyzz, tr_xxxz_yyz, tr_xxxz_yyzzz, tr_xxxz_yzz, tr_xxxz_yzzzz, tr_xxxz_zzz, tr_xxxz_zzzzz, tr_xxxzz_xxxx, tr_xxxzz_xxxy, tr_xxxzz_xxxz, tr_xxxzz_xxyy, tr_xxxzz_xxyz, tr_xxxzz_xxzz, tr_xxxzz_xyyy, tr_xxxzz_xyyz, tr_xxxzz_xyzz, tr_xxxzz_xzzz, tr_xxxzz_yyyy, tr_xxxzz_yyyz, tr_xxxzz_yyzz, tr_xxxzz_yzzz, tr_xxxzz_zzzz, tr_xxz_xx, tr_xxz_xxxx, tr_xxz_xxxxxz, tr_xxz_xxxxyz, tr_xxz_xxxxzz, tr_xxz_xxxy, tr_xxz_xxxyyz, tr_xxz_xxxyzz, tr_xxz_xxxz, tr_xxz_xxxzzz, tr_xxz_xxyy, tr_xxz_xxyyyz, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxyzzz, tr_xxz_xxzz, tr_xxz_xxzzzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyyyz, tr_xxz_xyyyzz, tr_xxz_xyyz, tr_xxz_xyyzzz, tr_xxz_xyzz, tr_xxz_xyzzzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_xzzzzz, tr_xxz_yy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_zz, tr_xxz_zzzz, tr_xxzz_xxx, tr_xxzz_xxxxx, tr_xxzz_xxxxy, tr_xxzz_xxxxz, tr_xxzz_xxxyy, tr_xxzz_xxxyz, tr_xxzz_xxxzz, tr_xxzz_xxy, tr_xxzz_xxyyy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xxzzz, tr_xxzz_xyy, tr_xxzz_xyyyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_xzzzz, tr_xxzz_yyy, tr_xxzz_yyz, tr_xxzz_yzz, tr_xxzz_zzz, tr_xz_xxx, tr_xz_xxxxz, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, tr_xz_zzzzz, tr_xzz_xxxx, tr_xzz_xxxy, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyz, tr_xzz_xxzz, tr_xzz_xyyy, tr_xzz_xyyz, tr_xzz_xyzz, tr_xzz_xzzz, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yzzz, tr_xzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xxz_xxxx[i] = 2.0 * tr_x_xxxx[i] - 4.0 * tr_xz_xxxxz[i] * tke_0 - 4.0 * tr_xzz_xxxx[i] * tbe_0 + 4.0 * tr_xx_xxx[i] - 2.0 * tr_xx_xxxxx[i] * tke_0 - 8.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xxx[i] * tbe_0 + 4.0 * tr_xxzz_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxx[i] * tbe_0 + 4.0 * tr_xxxz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xxxy[i] = 2.0 * tr_x_xxxy[i] - 4.0 * tr_xz_xxxyz[i] * tke_0 - 4.0 * tr_xzz_xxxy[i] * tbe_0 + 3.0 * tr_xx_xxy[i] - 2.0 * tr_xx_xxxxy[i] * tke_0 - 6.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xxzz_xxy[i] * tbe_0 + 4.0 * tr_xxzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxy[i] * tbe_0 + 4.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xxxz[i] = 2.0 * tr_x_xxxz[i] + 2.0 * tr_xz_xxx[i] - 4.0 * tr_xz_xxxzz[i] * tke_0 - 4.0 * tr_xzz_xxxz[i] * tbe_0 + 3.0 * tr_xx_xxz[i] - 2.0 * tr_xx_xxxxz[i] * tke_0 + 3.0 * tr_xxz_xx[i] - 6.0 * tr_xxz_xxzz[i] * tke_0 - 2.0 * tr_xxz_xxxx[i] * tke_0 + 4.0 * tr_xxz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xxzz_xxz[i] * tbe_0 + 4.0 * tr_xxzz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxxz[i] * tbe_0 - 2.0 * tr_xxxz_xxx[i] * tbe_0 + 4.0 * tr_xxxz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xxyy[i] = 2.0 * tr_x_xxyy[i] - 4.0 * tr_xz_xxyyz[i] * tke_0 - 4.0 * tr_xzz_xxyy[i] * tbe_0 + 2.0 * tr_xx_xyy[i] - 2.0 * tr_xx_xxxyy[i] * tke_0 - 4.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xyy[i] * tbe_0 + 4.0 * tr_xxzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxyy[i] * tbe_0 + 4.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xxyz[i] = 2.0 * tr_x_xxyz[i] + 2.0 * tr_xz_xxy[i] - 4.0 * tr_xz_xxyzz[i] * tke_0 - 4.0 * tr_xzz_xxyz[i] * tbe_0 + 2.0 * tr_xx_xyz[i] - 2.0 * tr_xx_xxxyz[i] * tke_0 + 2.0 * tr_xxz_xy[i] - 4.0 * tr_xxz_xyzz[i] * tke_0 - 2.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xyz[i] * tbe_0 + 4.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxyz[i] * tbe_0 - 2.0 * tr_xxxz_xxy[i] * tbe_0 + 4.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xxzz[i] = 2.0 * tr_x_xxzz[i] + 4.0 * tr_xz_xxz[i] - 4.0 * tr_xz_xxzzz[i] * tke_0 - 4.0 * tr_xzz_xxzz[i] * tbe_0 + 2.0 * tr_xx_xzz[i] - 2.0 * tr_xx_xxxzz[i] * tke_0 + 4.0 * tr_xxz_xz[i] - 4.0 * tr_xxz_xzzz[i] * tke_0 - 4.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xzz[i] * tbe_0 + 4.0 * tr_xxzz_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xxzz[i] * tbe_0 - 4.0 * tr_xxxz_xxz[i] * tbe_0 + 4.0 * tr_xxxz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xyyy[i] = 2.0 * tr_x_xyyy[i] - 4.0 * tr_xz_xyyyz[i] * tke_0 - 4.0 * tr_xzz_xyyy[i] * tbe_0 + tr_xx_yyy[i] - 2.0 * tr_xx_xxyyy[i] * tke_0 - 2.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_yyy[i] * tbe_0 + 4.0 * tr_xxzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyyy[i] * tbe_0 + 4.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xyyz[i] = 2.0 * tr_x_xyyz[i] + 2.0 * tr_xz_xyy[i] - 4.0 * tr_xz_xyyzz[i] * tke_0 - 4.0 * tr_xzz_xyyz[i] * tbe_0 + tr_xx_yyz[i] - 2.0 * tr_xx_xxyyz[i] * tke_0 + tr_xxz_yy[i] - 2.0 * tr_xxz_yyzz[i] * tke_0 - 2.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_yyz[i] * tbe_0 + 4.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyyz[i] * tbe_0 - 2.0 * tr_xxxz_xyy[i] * tbe_0 + 4.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xyzz[i] = 2.0 * tr_x_xyzz[i] + 4.0 * tr_xz_xyz[i] - 4.0 * tr_xz_xyzzz[i] * tke_0 - 4.0 * tr_xzz_xyzz[i] * tbe_0 + tr_xx_yzz[i] - 2.0 * tr_xx_xxyzz[i] * tke_0 + 2.0 * tr_xxz_yz[i] - 2.0 * tr_xxz_yzzz[i] * tke_0 - 4.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_yzz[i] * tbe_0 + 4.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xyzz[i] * tbe_0 - 4.0 * tr_xxxz_xyz[i] * tbe_0 + 4.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_xzzz[i] = 2.0 * tr_x_xzzz[i] + 6.0 * tr_xz_xzz[i] - 4.0 * tr_xz_xzzzz[i] * tke_0 - 4.0 * tr_xzz_xzzz[i] * tbe_0 + tr_xx_zzz[i] - 2.0 * tr_xx_xxzzz[i] * tke_0 + 3.0 * tr_xxz_zz[i] - 2.0 * tr_xxz_zzzz[i] * tke_0 - 6.0 * tr_xxz_xxzz[i] * tke_0 + 4.0 * tr_xxz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_zzz[i] * tbe_0 + 4.0 * tr_xxzz_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_xzzz[i] * tbe_0 - 6.0 * tr_xxxz_xzz[i] * tbe_0 + 4.0 * tr_xxxz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_yyyy[i] = 2.0 * tr_x_yyyy[i] - 4.0 * tr_xz_yyyyz[i] * tke_0 - 4.0 * tr_xzz_yyyy[i] * tbe_0 - 2.0 * tr_xx_xyyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyyy[i] * tbe_0 + 4.0 * tr_xxxz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_yyyz[i] = 2.0 * tr_x_yyyz[i] + 2.0 * tr_xz_yyy[i] - 4.0 * tr_xz_yyyzz[i] * tke_0 - 4.0 * tr_xzz_yyyz[i] * tbe_0 - 2.0 * tr_xx_xyyyz[i] * tke_0 - 2.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyyz[i] * tbe_0 - 2.0 * tr_xxxz_yyy[i] * tbe_0 + 4.0 * tr_xxxz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_yyzz[i] = 2.0 * tr_x_yyzz[i] + 4.0 * tr_xz_yyz[i] - 4.0 * tr_xz_yyzzz[i] * tke_0 - 4.0 * tr_xzz_yyzz[i] * tbe_0 - 2.0 * tr_xx_xyyzz[i] * tke_0 - 4.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yyzz[i] * tbe_0 - 4.0 * tr_xxxz_yyz[i] * tbe_0 + 4.0 * tr_xxxz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_yzzz[i] = 2.0 * tr_x_yzzz[i] + 6.0 * tr_xz_yzz[i] - 4.0 * tr_xz_yzzzz[i] * tke_0 - 4.0 * tr_xzz_yzzz[i] * tbe_0 - 2.0 * tr_xx_xyzzz[i] * tke_0 - 6.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_yzzz[i] * tbe_0 - 6.0 * tr_xxxz_yzz[i] * tbe_0 + 4.0 * tr_xxxz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xxz_zzzz[i] = 2.0 * tr_x_zzzz[i] + 8.0 * tr_xz_zzz[i] - 4.0 * tr_xz_zzzzz[i] * tke_0 - 4.0 * tr_xzz_zzzz[i] * tbe_0 - 2.0 * tr_xx_xzzzz[i] * tke_0 - 8.0 * tr_xxz_xzzz[i] * tke_0 + 4.0 * tr_xxz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxx_zzzz[i] * tbe_0 - 8.0 * tr_xxxz_zzz[i] * tbe_0 + 4.0 * tr_xxxz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 345-360 components of targeted buffer : FG

    auto tr_0_0_xz_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 345);

    auto tr_0_0_xz_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 346);

    auto tr_0_0_xz_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 347);

    auto tr_0_0_xz_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 348);

    auto tr_0_0_xz_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 349);

    auto tr_0_0_xz_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 350);

    auto tr_0_0_xz_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 351);

    auto tr_0_0_xz_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 352);

    auto tr_0_0_xz_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 353);

    auto tr_0_0_xz_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 354);

    auto tr_0_0_xz_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 355);

    auto tr_0_0_xz_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 356);

    auto tr_0_0_xz_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 357);

    auto tr_0_0_xz_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 358);

    auto tr_0_0_xz_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 359);

    #pragma omp simd aligned(tr_0_0_xz_xyy_xxxx, tr_0_0_xz_xyy_xxxy, tr_0_0_xz_xyy_xxxz, tr_0_0_xz_xyy_xxyy, tr_0_0_xz_xyy_xxyz, tr_0_0_xz_xyy_xxzz, tr_0_0_xz_xyy_xyyy, tr_0_0_xz_xyy_xyyz, tr_0_0_xz_xyy_xyzz, tr_0_0_xz_xyy_xzzz, tr_0_0_xz_xyy_yyyy, tr_0_0_xz_xyy_yyyz, tr_0_0_xz_xyy_yyzz, tr_0_0_xz_xyy_yzzz, tr_0_0_xz_xyy_zzzz, tr_xxyy_xxx, tr_xxyy_xxxxz, tr_xxyy_xxxyz, tr_xxyy_xxxzz, tr_xxyy_xxy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xxzzz, tr_xxyy_xyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_xzzzz, tr_xxyy_yyy, tr_xxyy_yyyyz, tr_xxyy_yyyzz, tr_xxyy_yyz, tr_xxyy_yyzzz, tr_xxyy_yzz, tr_xxyy_yzzzz, tr_xxyy_zzz, tr_xxyy_zzzzz, tr_xxyyz_xxxx, tr_xxyyz_xxxy, tr_xxyyz_xxxz, tr_xxyyz_xxyy, tr_xxyyz_xxyz, tr_xxyyz_xxzz, tr_xxyyz_xyyy, tr_xxyyz_xyyz, tr_xxyyz_xyzz, tr_xxyyz_xzzz, tr_xxyyz_yyyy, tr_xxyyz_yyyz, tr_xxyyz_yyzz, tr_xxyyz_yzzz, tr_xxyyz_zzzz, tr_xyy_xx, tr_xyy_xxxx, tr_xyy_xxxxxz, tr_xyy_xxxxyz, tr_xyy_xxxxzz, tr_xyy_xxxy, tr_xyy_xxxyyz, tr_xyy_xxxyzz, tr_xyy_xxxz, tr_xyy_xxxzzz, tr_xyy_xxyy, tr_xyy_xxyyyz, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxyzzz, tr_xyy_xxzz, tr_xyy_xxzzzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyyyz, tr_xyy_xyyyzz, tr_xyy_xyyz, tr_xyy_xyyzzz, tr_xyy_xyzz, tr_xyy_xyzzzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_xzzzzz, tr_xyy_yy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_zz, tr_xyy_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxx, tr_xyyz_xxxxy, tr_xyyz_xxxxz, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyz, tr_xyyz_yzz, tr_xyyz_zzz, tr_yy_xxx, tr_yy_xxxxz, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yy_zzzzz, tr_yyz_xxxx, tr_yyz_xxxy, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyz, tr_yyz_xxzz, tr_yyz_xyyy, tr_yyz_xyyz, tr_yyz_xyzz, tr_yyz_xzzz, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yzzz, tr_yyz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xyy_xxxx[i] = -2.0 * tr_yy_xxxxz[i] * tke_0 - 2.0 * tr_yyz_xxxx[i] * tbe_0 - 8.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xxxy[i] = -2.0 * tr_yy_xxxyz[i] * tke_0 - 2.0 * tr_yyz_xxxy[i] * tbe_0 - 6.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xxxz[i] = tr_yy_xxx[i] - 2.0 * tr_yy_xxxzz[i] * tke_0 - 2.0 * tr_yyz_xxxz[i] * tbe_0 + 3.0 * tr_xyy_xx[i] - 6.0 * tr_xyy_xxzz[i] * tke_0 - 2.0 * tr_xyy_xxxx[i] * tke_0 + 4.0 * tr_xyy_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xxx[i] * tbe_0 + 4.0 * tr_xxyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xxyy[i] = -2.0 * tr_yy_xxyyz[i] * tke_0 - 2.0 * tr_yyz_xxyy[i] * tbe_0 - 4.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xxyz[i] = tr_yy_xxy[i] - 2.0 * tr_yy_xxyzz[i] * tke_0 - 2.0 * tr_yyz_xxyz[i] * tbe_0 + 2.0 * tr_xyy_xy[i] - 4.0 * tr_xyy_xyzz[i] * tke_0 - 2.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xxy[i] * tbe_0 + 4.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xxzz[i] = 2.0 * tr_yy_xxz[i] - 2.0 * tr_yy_xxzzz[i] * tke_0 - 2.0 * tr_yyz_xxzz[i] * tbe_0 + 4.0 * tr_xyy_xz[i] - 4.0 * tr_xyy_xzzz[i] * tke_0 - 4.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_xxz[i] * tbe_0 + 4.0 * tr_xxyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xyyy[i] = -2.0 * tr_yy_xyyyz[i] * tke_0 - 2.0 * tr_yyz_xyyy[i] * tbe_0 - 2.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xyyz[i] = tr_yy_xyy[i] - 2.0 * tr_yy_xyyzz[i] * tke_0 - 2.0 * tr_yyz_xyyz[i] * tbe_0 + tr_xyy_yy[i] - 2.0 * tr_xyy_yyzz[i] * tke_0 - 2.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xyy[i] * tbe_0 + 4.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xyzz[i] = 2.0 * tr_yy_xyz[i] - 2.0 * tr_yy_xyzzz[i] * tke_0 - 2.0 * tr_yyz_xyzz[i] * tbe_0 + 2.0 * tr_xyy_yz[i] - 2.0 * tr_xyy_yzzz[i] * tke_0 - 4.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_xyz[i] * tbe_0 + 4.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_xzzz[i] = 3.0 * tr_yy_xzz[i] - 2.0 * tr_yy_xzzzz[i] * tke_0 - 2.0 * tr_yyz_xzzz[i] * tbe_0 + 3.0 * tr_xyy_zz[i] - 2.0 * tr_xyy_zzzz[i] * tke_0 - 6.0 * tr_xyy_xxzz[i] * tke_0 + 4.0 * tr_xyy_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxyy_xzz[i] * tbe_0 + 4.0 * tr_xxyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_yyyy[i] = -2.0 * tr_yy_yyyyz[i] * tke_0 - 2.0 * tr_yyz_yyyy[i] * tbe_0 + 4.0 * tr_xyy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_yyyz[i] = tr_yy_yyy[i] - 2.0 * tr_yy_yyyzz[i] * tke_0 - 2.0 * tr_yyz_yyyz[i] * tbe_0 - 2.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_yyy[i] * tbe_0 + 4.0 * tr_xxyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_yyzz[i] = 2.0 * tr_yy_yyz[i] - 2.0 * tr_yy_yyzzz[i] * tke_0 - 2.0 * tr_yyz_yyzz[i] * tbe_0 - 4.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_yyz[i] * tbe_0 + 4.0 * tr_xxyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_yzzz[i] = 3.0 * tr_yy_yzz[i] - 2.0 * tr_yy_yzzzz[i] * tke_0 - 2.0 * tr_yyz_yzzz[i] * tbe_0 - 6.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxyy_yzz[i] * tbe_0 + 4.0 * tr_xxyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyy_zzzz[i] = 4.0 * tr_yy_zzz[i] - 2.0 * tr_yy_zzzzz[i] * tke_0 - 2.0 * tr_yyz_zzzz[i] * tbe_0 - 8.0 * tr_xyy_xzzz[i] * tke_0 + 4.0 * tr_xyy_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xxyy_zzz[i] * tbe_0 + 4.0 * tr_xxyy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 360-375 components of targeted buffer : FG

    auto tr_0_0_xz_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 360);

    auto tr_0_0_xz_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 361);

    auto tr_0_0_xz_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 362);

    auto tr_0_0_xz_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 363);

    auto tr_0_0_xz_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 364);

    auto tr_0_0_xz_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 365);

    auto tr_0_0_xz_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 366);

    auto tr_0_0_xz_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 367);

    auto tr_0_0_xz_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 368);

    auto tr_0_0_xz_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 369);

    auto tr_0_0_xz_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 370);

    auto tr_0_0_xz_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 371);

    auto tr_0_0_xz_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 372);

    auto tr_0_0_xz_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 373);

    auto tr_0_0_xz_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 374);

    #pragma omp simd aligned(tr_0_0_xz_xyz_xxxx, tr_0_0_xz_xyz_xxxy, tr_0_0_xz_xyz_xxxz, tr_0_0_xz_xyz_xxyy, tr_0_0_xz_xyz_xxyz, tr_0_0_xz_xyz_xxzz, tr_0_0_xz_xyz_xyyy, tr_0_0_xz_xyz_xyyz, tr_0_0_xz_xyz_xyzz, tr_0_0_xz_xyz_xzzz, tr_0_0_xz_xyz_yyyy, tr_0_0_xz_xyz_yyyz, tr_0_0_xz_xyz_yyzz, tr_0_0_xz_xyz_yzzz, tr_0_0_xz_xyz_zzzz, tr_xxy_xxxx, tr_xxy_xxxy, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyz, tr_xxy_xxzz, tr_xxy_xyyy, tr_xxy_xyyz, tr_xxy_xyzz, tr_xxy_xzzz, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yzzz, tr_xxy_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxz, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxyz_zzzzz, tr_xxyzz_xxxx, tr_xxyzz_xxxy, tr_xxyzz_xxxz, tr_xxyzz_xxyy, tr_xxyzz_xxyz, tr_xxyzz_xxzz, tr_xxyzz_xyyy, tr_xxyzz_xyyz, tr_xxyzz_xyzz, tr_xxyzz_xzzz, tr_xxyzz_yyyy, tr_xxyzz_yyyz, tr_xxyzz_yyzz, tr_xxyzz_yzzz, tr_xxyzz_zzzz, tr_xy_xxx, tr_xy_xxxxx, tr_xy_xxxxy, tr_xy_xxxxz, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyz, tr_xy_yzz, tr_xy_zzz, tr_xyz_xx, tr_xyz_xxxx, tr_xyz_xxxxxz, tr_xyz_xxxxyz, tr_xyz_xxxxzz, tr_xyz_xxxy, tr_xyz_xxxyyz, tr_xyz_xxxyzz, tr_xyz_xxxz, tr_xyz_xxxzzz, tr_xyz_xxyy, tr_xyz_xxyyyz, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxyzzz, tr_xyz_xxzz, tr_xyz_xxzzzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyyyz, tr_xyz_xyyyzz, tr_xyz_xyyz, tr_xyz_xyyzzz, tr_xyz_xyzz, tr_xyz_xyzzzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_xzzzzz, tr_xyz_yy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_zz, tr_xyz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxx, tr_xyzz_xxxxy, tr_xyzz_xxxxz, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyz, tr_xyzz_yzz, tr_xyzz_zzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, tr_yz_xxx, tr_yz_xxxxz, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_yz_zzzzz, tr_yzz_xxxx, tr_yzz_xxxy, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyz, tr_yzz_xxzz, tr_yzz_xyyy, tr_yzz_xyyz, tr_yzz_xyzz, tr_yzz_xzzz, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yzzz, tr_yzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xyz_xxxx[i] = tr_y_xxxx[i] - 2.0 * tr_yz_xxxxz[i] * tke_0 - 2.0 * tr_yzz_xxxx[i] * tbe_0 + 4.0 * tr_xy_xxx[i] - 2.0 * tr_xy_xxxxx[i] * tke_0 - 8.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xxxy[i] = tr_y_xxxy[i] - 2.0 * tr_yz_xxxyz[i] * tke_0 - 2.0 * tr_yzz_xxxy[i] * tbe_0 + 3.0 * tr_xy_xxy[i] - 2.0 * tr_xy_xxxxy[i] * tke_0 - 6.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxy[i] * tbe_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xxxz[i] = tr_y_xxxz[i] + tr_yz_xxx[i] - 2.0 * tr_yz_xxxzz[i] * tke_0 - 2.0 * tr_yzz_xxxz[i] * tbe_0 + 3.0 * tr_xy_xxz[i] - 2.0 * tr_xy_xxxxz[i] * tke_0 + 3.0 * tr_xyz_xx[i] - 6.0 * tr_xyz_xxzz[i] * tke_0 - 2.0 * tr_xyz_xxxx[i] * tke_0 + 4.0 * tr_xyz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxz[i] * tbe_0 - 2.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xxyy[i] = tr_y_xxyy[i] - 2.0 * tr_yz_xxyyz[i] * tke_0 - 2.0 * tr_yzz_xxyy[i] * tbe_0 + 2.0 * tr_xy_xyy[i] - 2.0 * tr_xy_xxxyy[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxyy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xxyz[i] = tr_y_xxyz[i] + tr_yz_xxy[i] - 2.0 * tr_yz_xxyzz[i] * tke_0 - 2.0 * tr_yzz_xxyz[i] * tbe_0 + 2.0 * tr_xy_xyz[i] - 2.0 * tr_xy_xxxyz[i] * tke_0 + 2.0 * tr_xyz_xy[i] - 4.0 * tr_xyz_xyzz[i] * tke_0 - 2.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxyz[i] * tbe_0 - 2.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xxzz[i] = tr_y_xxzz[i] + 2.0 * tr_yz_xxz[i] - 2.0 * tr_yz_xxzzz[i] * tke_0 - 2.0 * tr_yzz_xxzz[i] * tbe_0 + 2.0 * tr_xy_xzz[i] - 2.0 * tr_xy_xxxzz[i] * tke_0 + 4.0 * tr_xyz_xz[i] - 4.0 * tr_xyz_xzzz[i] * tke_0 - 4.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxzz[i] * tbe_0 - 4.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xyyy[i] = tr_y_xyyy[i] - 2.0 * tr_yz_xyyyz[i] * tke_0 - 2.0 * tr_yzz_xyyy[i] * tbe_0 + tr_xy_yyy[i] - 2.0 * tr_xy_xxyyy[i] * tke_0 - 2.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xyyz[i] = tr_y_xyyz[i] + tr_yz_xyy[i] - 2.0 * tr_yz_xyyzz[i] * tke_0 - 2.0 * tr_yzz_xyyz[i] * tbe_0 + tr_xy_yyz[i] - 2.0 * tr_xy_xxyyz[i] * tke_0 + tr_xyz_yy[i] - 2.0 * tr_xyz_yyzz[i] * tke_0 - 2.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyyz[i] * tbe_0 - 2.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xyzz[i] = tr_y_xyzz[i] + 2.0 * tr_yz_xyz[i] - 2.0 * tr_yz_xyzzz[i] * tke_0 - 2.0 * tr_yzz_xyzz[i] * tbe_0 + tr_xy_yzz[i] - 2.0 * tr_xy_xxyzz[i] * tke_0 + 2.0 * tr_xyz_yz[i] - 2.0 * tr_xyz_yzzz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyzz[i] * tbe_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_xzzz[i] = tr_y_xzzz[i] + 3.0 * tr_yz_xzz[i] - 2.0 * tr_yz_xzzzz[i] * tke_0 - 2.0 * tr_yzz_xzzz[i] * tbe_0 + tr_xy_zzz[i] - 2.0 * tr_xy_xxzzz[i] * tke_0 + 3.0 * tr_xyz_zz[i] - 2.0 * tr_xyz_zzzz[i] * tke_0 - 6.0 * tr_xyz_xxzz[i] * tke_0 + 4.0 * tr_xyz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xzzz[i] * tbe_0 - 6.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_yyyy[i] = tr_y_yyyy[i] - 2.0 * tr_yz_yyyyz[i] * tke_0 - 2.0 * tr_yzz_yyyy[i] * tbe_0 - 2.0 * tr_xy_xyyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_yyyz[i] = tr_y_yyyz[i] + tr_yz_yyy[i] - 2.0 * tr_yz_yyyzz[i] * tke_0 - 2.0 * tr_yzz_yyyz[i] * tbe_0 - 2.0 * tr_xy_xyyyz[i] * tke_0 - 2.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyyz[i] * tbe_0 - 2.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_yyzz[i] = tr_y_yyzz[i] + 2.0 * tr_yz_yyz[i] - 2.0 * tr_yz_yyzzz[i] * tke_0 - 2.0 * tr_yzz_yyzz[i] * tbe_0 - 2.0 * tr_xy_xyyzz[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyzz[i] * tbe_0 - 4.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_yzzz[i] = tr_y_yzzz[i] + 3.0 * tr_yz_yzz[i] - 2.0 * tr_yz_yzzzz[i] * tke_0 - 2.0 * tr_yzz_yzzz[i] * tbe_0 - 2.0 * tr_xy_xyzzz[i] * tke_0 - 6.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yzzz[i] * tbe_0 - 6.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xyz_zzzz[i] = tr_y_zzzz[i] + 4.0 * tr_yz_zzz[i] - 2.0 * tr_yz_zzzzz[i] * tke_0 - 2.0 * tr_yzz_zzzz[i] * tbe_0 - 2.0 * tr_xy_xzzzz[i] * tke_0 - 8.0 * tr_xyz_xzzz[i] * tke_0 + 4.0 * tr_xyz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_zzzz[i] * tbe_0 - 8.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 375-390 components of targeted buffer : FG

    auto tr_0_0_xz_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 375);

    auto tr_0_0_xz_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 376);

    auto tr_0_0_xz_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 377);

    auto tr_0_0_xz_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 378);

    auto tr_0_0_xz_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 379);

    auto tr_0_0_xz_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 380);

    auto tr_0_0_xz_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 381);

    auto tr_0_0_xz_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 382);

    auto tr_0_0_xz_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 383);

    auto tr_0_0_xz_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 384);

    auto tr_0_0_xz_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 385);

    auto tr_0_0_xz_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 386);

    auto tr_0_0_xz_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 387);

    auto tr_0_0_xz_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 388);

    auto tr_0_0_xz_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 389);

    #pragma omp simd aligned(tr_0_0_xz_xzz_xxxx, tr_0_0_xz_xzz_xxxy, tr_0_0_xz_xzz_xxxz, tr_0_0_xz_xzz_xxyy, tr_0_0_xz_xzz_xxyz, tr_0_0_xz_xzz_xxzz, tr_0_0_xz_xzz_xyyy, tr_0_0_xz_xzz_xyyz, tr_0_0_xz_xzz_xyzz, tr_0_0_xz_xzz_xzzz, tr_0_0_xz_xzz_yyyy, tr_0_0_xz_xzz_yyyz, tr_0_0_xz_xzz_yyzz, tr_0_0_xz_xzz_yzzz, tr_0_0_xz_xzz_zzzz, tr_xxz_xxxx, tr_xxz_xxxy, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyz, tr_xxz_xxzz, tr_xxz_xyyy, tr_xxz_xyyz, tr_xxz_xyzz, tr_xxz_xzzz, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yzzz, tr_xxz_zzzz, tr_xxzz_xxx, tr_xxzz_xxxxz, tr_xxzz_xxxyz, tr_xxzz_xxxzz, tr_xxzz_xxy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xxzzz, tr_xxzz_xyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_xzzzz, tr_xxzz_yyy, tr_xxzz_yyyyz, tr_xxzz_yyyzz, tr_xxzz_yyz, tr_xxzz_yyzzz, tr_xxzz_yzz, tr_xxzz_yzzzz, tr_xxzz_zzz, tr_xxzz_zzzzz, tr_xxzzz_xxxx, tr_xxzzz_xxxy, tr_xxzzz_xxxz, tr_xxzzz_xxyy, tr_xxzzz_xxyz, tr_xxzzz_xxzz, tr_xxzzz_xyyy, tr_xxzzz_xyyz, tr_xxzzz_xyzz, tr_xxzzz_xzzz, tr_xxzzz_yyyy, tr_xxzzz_yyyz, tr_xxzzz_yyzz, tr_xxzzz_yzzz, tr_xxzzz_zzzz, tr_xz_xxx, tr_xz_xxxxx, tr_xz_xxxxy, tr_xz_xxxxz, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyz, tr_xz_yzz, tr_xz_zzz, tr_xzz_xx, tr_xzz_xxxx, tr_xzz_xxxxxz, tr_xzz_xxxxyz, tr_xzz_xxxxzz, tr_xzz_xxxy, tr_xzz_xxxyyz, tr_xzz_xxxyzz, tr_xzz_xxxz, tr_xzz_xxxzzz, tr_xzz_xxyy, tr_xzz_xxyyyz, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxyzzz, tr_xzz_xxzz, tr_xzz_xxzzzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyyyz, tr_xzz_xyyyzz, tr_xzz_xyyz, tr_xzz_xyyzzz, tr_xzz_xyzz, tr_xzz_xyzzzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_xzzzzz, tr_xzz_yy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_zz, tr_xzz_zzzz, tr_xzzz_xxx, tr_xzzz_xxxxx, tr_xzzz_xxxxy, tr_xzzz_xxxxz, tr_xzzz_xxxyy, tr_xzzz_xxxyz, tr_xzzz_xxxzz, tr_xzzz_xxy, tr_xzzz_xxyyy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xxzzz, tr_xzzz_xyy, tr_xzzz_xyyyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_xzzzz, tr_xzzz_yyy, tr_xzzz_yyz, tr_xzzz_yzz, tr_xzzz_zzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, tr_zz_xxx, tr_zz_xxxxz, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, tr_zz_zzzzz, tr_zzz_xxxx, tr_zzz_xxxy, tr_zzz_xxxz, tr_zzz_xxyy, tr_zzz_xxyz, tr_zzz_xxzz, tr_zzz_xyyy, tr_zzz_xyyz, tr_zzz_xyzz, tr_zzz_xzzz, tr_zzz_yyyy, tr_zzz_yyyz, tr_zzz_yyzz, tr_zzz_yzzz, tr_zzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_xzz_xxxx[i] = 2.0 * tr_z_xxxx[i] - 2.0 * tr_zz_xxxxz[i] * tke_0 - 2.0 * tr_zzz_xxxx[i] * tbe_0 + 8.0 * tr_xz_xxx[i] - 4.0 * tr_xz_xxxxx[i] * tke_0 - 8.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xxx[i] * tbe_0 + 4.0 * tr_xzzz_xxxxx[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxxx[i] * tbe_0 + 4.0 * tr_xxzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xxxy[i] = 2.0 * tr_z_xxxy[i] - 2.0 * tr_zz_xxxyz[i] * tke_0 - 2.0 * tr_zzz_xxxy[i] * tbe_0 + 6.0 * tr_xz_xxy[i] - 4.0 * tr_xz_xxxxy[i] * tke_0 - 6.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_xzzz_xxy[i] * tbe_0 + 4.0 * tr_xzzz_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxxy[i] * tbe_0 + 4.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xxxz[i] = 2.0 * tr_z_xxxz[i] + tr_zz_xxx[i] - 2.0 * tr_zz_xxxzz[i] * tke_0 - 2.0 * tr_zzz_xxxz[i] * tbe_0 + 6.0 * tr_xz_xxz[i] - 4.0 * tr_xz_xxxxz[i] * tke_0 + 3.0 * tr_xzz_xx[i] - 6.0 * tr_xzz_xxzz[i] * tke_0 - 2.0 * tr_xzz_xxxx[i] * tke_0 + 4.0 * tr_xzz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_xzzz_xxz[i] * tbe_0 + 4.0 * tr_xzzz_xxxxz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxxz[i] * tbe_0 - 2.0 * tr_xxzz_xxx[i] * tbe_0 + 4.0 * tr_xxzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xxyy[i] = 2.0 * tr_z_xxyy[i] - 2.0 * tr_zz_xxyyz[i] * tke_0 - 2.0 * tr_zzz_xxyy[i] * tbe_0 + 4.0 * tr_xz_xyy[i] - 4.0 * tr_xz_xxxyy[i] * tke_0 - 4.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xyy[i] * tbe_0 + 4.0 * tr_xzzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxyy[i] * tbe_0 + 4.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xxyz[i] = 2.0 * tr_z_xxyz[i] + tr_zz_xxy[i] - 2.0 * tr_zz_xxyzz[i] * tke_0 - 2.0 * tr_zzz_xxyz[i] * tbe_0 + 4.0 * tr_xz_xyz[i] - 4.0 * tr_xz_xxxyz[i] * tke_0 + 2.0 * tr_xzz_xy[i] - 4.0 * tr_xzz_xyzz[i] * tke_0 - 2.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xyz[i] * tbe_0 + 4.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxyz[i] * tbe_0 - 2.0 * tr_xxzz_xxy[i] * tbe_0 + 4.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xxzz[i] = 2.0 * tr_z_xxzz[i] + 2.0 * tr_zz_xxz[i] - 2.0 * tr_zz_xxzzz[i] * tke_0 - 2.0 * tr_zzz_xxzz[i] * tbe_0 + 4.0 * tr_xz_xzz[i] - 4.0 * tr_xz_xxxzz[i] * tke_0 + 4.0 * tr_xzz_xz[i] - 4.0 * tr_xzz_xzzz[i] * tke_0 - 4.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xzz[i] * tbe_0 + 4.0 * tr_xzzz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xxzz[i] * tbe_0 - 4.0 * tr_xxzz_xxz[i] * tbe_0 + 4.0 * tr_xxzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xyyy[i] = 2.0 * tr_z_xyyy[i] - 2.0 * tr_zz_xyyyz[i] * tke_0 - 2.0 * tr_zzz_xyyy[i] * tbe_0 + 2.0 * tr_xz_yyy[i] - 4.0 * tr_xz_xxyyy[i] * tke_0 - 2.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_yyy[i] * tbe_0 + 4.0 * tr_xzzz_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xyyy[i] * tbe_0 + 4.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xyyz[i] = 2.0 * tr_z_xyyz[i] + tr_zz_xyy[i] - 2.0 * tr_zz_xyyzz[i] * tke_0 - 2.0 * tr_zzz_xyyz[i] * tbe_0 + 2.0 * tr_xz_yyz[i] - 4.0 * tr_xz_xxyyz[i] * tke_0 + tr_xzz_yy[i] - 2.0 * tr_xzz_yyzz[i] * tke_0 - 2.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_yyz[i] * tbe_0 + 4.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xyyz[i] * tbe_0 - 2.0 * tr_xxzz_xyy[i] * tbe_0 + 4.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xyzz[i] = 2.0 * tr_z_xyzz[i] + 2.0 * tr_zz_xyz[i] - 2.0 * tr_zz_xyzzz[i] * tke_0 - 2.0 * tr_zzz_xyzz[i] * tbe_0 + 2.0 * tr_xz_yzz[i] - 4.0 * tr_xz_xxyzz[i] * tke_0 + 2.0 * tr_xzz_yz[i] - 2.0 * tr_xzz_yzzz[i] * tke_0 - 4.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_yzz[i] * tbe_0 + 4.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xyzz[i] * tbe_0 - 4.0 * tr_xxzz_xyz[i] * tbe_0 + 4.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_xzzz[i] = 2.0 * tr_z_xzzz[i] + 3.0 * tr_zz_xzz[i] - 2.0 * tr_zz_xzzzz[i] * tke_0 - 2.0 * tr_zzz_xzzz[i] * tbe_0 + 2.0 * tr_xz_zzz[i] - 4.0 * tr_xz_xxzzz[i] * tke_0 + 3.0 * tr_xzz_zz[i] - 2.0 * tr_xzz_zzzz[i] * tke_0 - 6.0 * tr_xzz_xxzz[i] * tke_0 + 4.0 * tr_xzz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_zzz[i] * tbe_0 + 4.0 * tr_xzzz_xxzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_xzzz[i] * tbe_0 - 6.0 * tr_xxzz_xzz[i] * tbe_0 + 4.0 * tr_xxzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_yyyy[i] = 2.0 * tr_z_yyyy[i] - 2.0 * tr_zz_yyyyz[i] * tke_0 - 2.0 * tr_zzz_yyyy[i] * tbe_0 - 4.0 * tr_xz_xyyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_yyyy[i] * tbe_0 + 4.0 * tr_xxzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_yyyz[i] = 2.0 * tr_z_yyyz[i] + tr_zz_yyy[i] - 2.0 * tr_zz_yyyzz[i] * tke_0 - 2.0 * tr_zzz_yyyz[i] * tbe_0 - 4.0 * tr_xz_xyyyz[i] * tke_0 - 2.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_yyyz[i] * tbe_0 - 2.0 * tr_xxzz_yyy[i] * tbe_0 + 4.0 * tr_xxzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_yyzz[i] = 2.0 * tr_z_yyzz[i] + 2.0 * tr_zz_yyz[i] - 2.0 * tr_zz_yyzzz[i] * tke_0 - 2.0 * tr_zzz_yyzz[i] * tbe_0 - 4.0 * tr_xz_xyyzz[i] * tke_0 - 4.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_yyzz[i] * tbe_0 - 4.0 * tr_xxzz_yyz[i] * tbe_0 + 4.0 * tr_xxzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_yzzz[i] = 2.0 * tr_z_yzzz[i] + 3.0 * tr_zz_yzz[i] - 2.0 * tr_zz_yzzzz[i] * tke_0 - 2.0 * tr_zzz_yzzz[i] * tbe_0 - 4.0 * tr_xz_xyzzz[i] * tke_0 - 6.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_yzzz[i] * tbe_0 - 6.0 * tr_xxzz_yzz[i] * tbe_0 + 4.0 * tr_xxzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_xzz_zzzz[i] = 2.0 * tr_z_zzzz[i] + 4.0 * tr_zz_zzz[i] - 2.0 * tr_zz_zzzzz[i] * tke_0 - 2.0 * tr_zzz_zzzz[i] * tbe_0 - 4.0 * tr_xz_xzzzz[i] * tke_0 - 8.0 * tr_xzz_xzzz[i] * tke_0 + 4.0 * tr_xzz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxz_zzzz[i] * tbe_0 - 8.0 * tr_xxzz_zzz[i] * tbe_0 + 4.0 * tr_xxzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 390-405 components of targeted buffer : FG

    auto tr_0_0_xz_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 390);

    auto tr_0_0_xz_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 391);

    auto tr_0_0_xz_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 392);

    auto tr_0_0_xz_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 393);

    auto tr_0_0_xz_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 394);

    auto tr_0_0_xz_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 395);

    auto tr_0_0_xz_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 396);

    auto tr_0_0_xz_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 397);

    auto tr_0_0_xz_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 398);

    auto tr_0_0_xz_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 399);

    auto tr_0_0_xz_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 400);

    auto tr_0_0_xz_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 401);

    auto tr_0_0_xz_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 402);

    auto tr_0_0_xz_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 403);

    auto tr_0_0_xz_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 404);

    #pragma omp simd aligned(tr_0_0_xz_yyy_xxxx, tr_0_0_xz_yyy_xxxy, tr_0_0_xz_yyy_xxxz, tr_0_0_xz_yyy_xxyy, tr_0_0_xz_yyy_xxyz, tr_0_0_xz_yyy_xxzz, tr_0_0_xz_yyy_xyyy, tr_0_0_xz_yyy_xyyz, tr_0_0_xz_yyy_xyzz, tr_0_0_xz_yyy_xzzz, tr_0_0_xz_yyy_yyyy, tr_0_0_xz_yyy_yyyz, tr_0_0_xz_yyy_yyzz, tr_0_0_xz_yyy_yzzz, tr_0_0_xz_yyy_zzzz, tr_xyyy_xxx, tr_xyyy_xxxxz, tr_xyyy_xxxyz, tr_xyyy_xxxzz, tr_xyyy_xxy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xxzzz, tr_xyyy_xyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_xzzzz, tr_xyyy_yyy, tr_xyyy_yyyyz, tr_xyyy_yyyzz, tr_xyyy_yyz, tr_xyyy_yyzzz, tr_xyyy_yzz, tr_xyyy_yzzzz, tr_xyyy_zzz, tr_xyyy_zzzzz, tr_xyyyz_xxxx, tr_xyyyz_xxxy, tr_xyyyz_xxxz, tr_xyyyz_xxyy, tr_xyyyz_xxyz, tr_xyyyz_xxzz, tr_xyyyz_xyyy, tr_xyyyz_xyyz, tr_xyyyz_xyzz, tr_xyyyz_xzzz, tr_xyyyz_yyyy, tr_xyyyz_yyyz, tr_xyyyz_yyzz, tr_xyyyz_yzzz, tr_xyyyz_zzzz, tr_yyy_xx, tr_yyy_xxxx, tr_yyy_xxxxxz, tr_yyy_xxxxyz, tr_yyy_xxxxzz, tr_yyy_xxxy, tr_yyy_xxxyyz, tr_yyy_xxxyzz, tr_yyy_xxxz, tr_yyy_xxxzzz, tr_yyy_xxyy, tr_yyy_xxyyyz, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxyzzz, tr_yyy_xxzz, tr_yyy_xxzzzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyyyz, tr_yyy_xyyyzz, tr_yyy_xyyz, tr_yyy_xyyzzz, tr_yyy_xyzz, tr_yyy_xyzzzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_xzzzzz, tr_yyy_yy, tr_yyy_yyyz, tr_yyy_yyzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_zz, tr_yyy_zzzz, tr_yyyz_xxx, tr_yyyz_xxxxx, tr_yyyz_xxxxy, tr_yyyz_xxxxz, tr_yyyz_xxxyy, tr_yyyz_xxxyz, tr_yyyz_xxxzz, tr_yyyz_xxy, tr_yyyz_xxyyy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xxzzz, tr_yyyz_xyy, tr_yyyz_xyyyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_xzzzz, tr_yyyz_yyy, tr_yyyz_yyz, tr_yyyz_yzz, tr_yyyz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_yyy_xxxx[i] = -8.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xxx[i] * tbe_0 + 4.0 * tr_yyyz_xxxxx[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xxxy[i] = -6.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_xxy[i] * tbe_0 + 4.0 * tr_yyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xxxz[i] = 3.0 * tr_yyy_xx[i] - 6.0 * tr_yyy_xxzz[i] * tke_0 - 2.0 * tr_yyy_xxxx[i] * tke_0 + 4.0 * tr_yyy_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_xxz[i] * tbe_0 + 4.0 * tr_yyyz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xxx[i] * tbe_0 + 4.0 * tr_xyyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xxyy[i] = -4.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyy[i] * tbe_0 + 4.0 * tr_yyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xxyz[i] = 2.0 * tr_yyy_xy[i] - 4.0 * tr_yyy_xyzz[i] * tke_0 - 2.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyz[i] * tbe_0 + 4.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xxy[i] * tbe_0 + 4.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xxzz[i] = 4.0 * tr_yyy_xz[i] - 4.0 * tr_yyy_xzzz[i] * tke_0 - 4.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xzz[i] * tbe_0 + 4.0 * tr_yyyz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_xxz[i] * tbe_0 + 4.0 * tr_xyyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xyyy[i] = -2.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yyy[i] * tbe_0 + 4.0 * tr_yyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xyyz[i] = tr_yyy_yy[i] - 2.0 * tr_yyy_yyzz[i] * tke_0 - 2.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yyz[i] * tbe_0 + 4.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xyy[i] * tbe_0 + 4.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xyzz[i] = 2.0 * tr_yyy_yz[i] - 2.0 * tr_yyy_yzzz[i] * tke_0 - 4.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_yzz[i] * tbe_0 + 4.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_xyz[i] * tbe_0 + 4.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_xzzz[i] = 3.0 * tr_yyy_zz[i] - 2.0 * tr_yyy_zzzz[i] * tke_0 - 6.0 * tr_yyy_xxzz[i] * tke_0 + 4.0 * tr_yyy_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_zzz[i] * tbe_0 + 4.0 * tr_yyyz_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyyy_xzz[i] * tbe_0 + 4.0 * tr_xyyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_yyyy[i] = 4.0 * tr_yyy_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_yyyz[i] = -2.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_yyy[i] * tbe_0 + 4.0 * tr_xyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_yyzz[i] = -4.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_yyz[i] * tbe_0 + 4.0 * tr_xyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_yzzz[i] = -6.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyyy_yzz[i] * tbe_0 + 4.0 * tr_xyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyy_zzzz[i] = -8.0 * tr_yyy_xzzz[i] * tke_0 + 4.0 * tr_yyy_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xyyy_zzz[i] * tbe_0 + 4.0 * tr_xyyy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 405-420 components of targeted buffer : FG

    auto tr_0_0_xz_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 405);

    auto tr_0_0_xz_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 406);

    auto tr_0_0_xz_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 407);

    auto tr_0_0_xz_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 408);

    auto tr_0_0_xz_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 409);

    auto tr_0_0_xz_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 410);

    auto tr_0_0_xz_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 411);

    auto tr_0_0_xz_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 412);

    auto tr_0_0_xz_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 413);

    auto tr_0_0_xz_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 414);

    auto tr_0_0_xz_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 415);

    auto tr_0_0_xz_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 416);

    auto tr_0_0_xz_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 417);

    auto tr_0_0_xz_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 418);

    auto tr_0_0_xz_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 419);

    #pragma omp simd aligned(tr_0_0_xz_yyz_xxxx, tr_0_0_xz_yyz_xxxy, tr_0_0_xz_yyz_xxxz, tr_0_0_xz_yyz_xxyy, tr_0_0_xz_yyz_xxyz, tr_0_0_xz_yyz_xxzz, tr_0_0_xz_yyz_xyyy, tr_0_0_xz_yyz_xyyz, tr_0_0_xz_yyz_xyzz, tr_0_0_xz_yyz_xzzz, tr_0_0_xz_yyz_yyyy, tr_0_0_xz_yyz_yyyz, tr_0_0_xz_yyz_yyzz, tr_0_0_xz_yyz_yzzz, tr_0_0_xz_yyz_zzzz, tr_xyy_xxxx, tr_xyy_xxxy, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyz, tr_xyy_xxzz, tr_xyy_xyyy, tr_xyy_xyyz, tr_xyy_xyzz, tr_xyy_xzzz, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yzzz, tr_xyy_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxz, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyyz_zzzzz, tr_xyyzz_xxxx, tr_xyyzz_xxxy, tr_xyyzz_xxxz, tr_xyyzz_xxyy, tr_xyyzz_xxyz, tr_xyyzz_xxzz, tr_xyyzz_xyyy, tr_xyyzz_xyyz, tr_xyyzz_xyzz, tr_xyyzz_xzzz, tr_xyyzz_yyyy, tr_xyyzz_yyyz, tr_xyyzz_yyzz, tr_xyyzz_yzzz, tr_xyyzz_zzzz, tr_yy_xxx, tr_yy_xxxxx, tr_yy_xxxxy, tr_yy_xxxxz, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyz, tr_yy_yzz, tr_yy_zzz, tr_yyz_xx, tr_yyz_xxxx, tr_yyz_xxxxxz, tr_yyz_xxxxyz, tr_yyz_xxxxzz, tr_yyz_xxxy, tr_yyz_xxxyyz, tr_yyz_xxxyzz, tr_yyz_xxxz, tr_yyz_xxxzzz, tr_yyz_xxyy, tr_yyz_xxyyyz, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxyzzz, tr_yyz_xxzz, tr_yyz_xxzzzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyyyz, tr_yyz_xyyyzz, tr_yyz_xyyz, tr_yyz_xyyzzz, tr_yyz_xyzz, tr_yyz_xyzzzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_xzzzzz, tr_yyz_yy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_zz, tr_yyz_zzzz, tr_yyzz_xxx, tr_yyzz_xxxxx, tr_yyzz_xxxxy, tr_yyzz_xxxxz, tr_yyzz_xxxyy, tr_yyzz_xxxyz, tr_yyzz_xxxzz, tr_yyzz_xxy, tr_yyzz_xxyyy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xxzzz, tr_yyzz_xyy, tr_yyzz_xyyyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_xzzzz, tr_yyzz_yyy, tr_yyzz_yyz, tr_yyzz_yzz, tr_yyzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_yyz_xxxx[i] = 4.0 * tr_yy_xxx[i] - 2.0 * tr_yy_xxxxx[i] * tke_0 - 8.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xxx[i] * tbe_0 + 4.0 * tr_yyzz_xxxxx[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xxxy[i] = 3.0 * tr_yy_xxy[i] - 2.0 * tr_yy_xxxxy[i] * tke_0 - 6.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_xxy[i] * tbe_0 + 4.0 * tr_yyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxy[i] * tbe_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xxxz[i] = 3.0 * tr_yy_xxz[i] - 2.0 * tr_yy_xxxxz[i] * tke_0 + 3.0 * tr_yyz_xx[i] - 6.0 * tr_yyz_xxzz[i] * tke_0 - 2.0 * tr_yyz_xxxx[i] * tke_0 + 4.0 * tr_yyz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_xxz[i] * tbe_0 + 4.0 * tr_yyzz_xxxxz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxz[i] * tbe_0 - 2.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xxyy[i] = 2.0 * tr_yy_xyy[i] - 2.0 * tr_yy_xxxyy[i] * tke_0 - 4.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyy[i] * tbe_0 + 4.0 * tr_yyzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxyy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xxyz[i] = 2.0 * tr_yy_xyz[i] - 2.0 * tr_yy_xxxyz[i] * tke_0 + 2.0 * tr_yyz_xy[i] - 4.0 * tr_yyz_xyzz[i] * tke_0 - 2.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyz[i] * tbe_0 + 4.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxyz[i] * tbe_0 - 2.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xxzz[i] = 2.0 * tr_yy_xzz[i] - 2.0 * tr_yy_xxxzz[i] * tke_0 + 4.0 * tr_yyz_xz[i] - 4.0 * tr_yyz_xzzz[i] * tke_0 - 4.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xzz[i] * tbe_0 + 4.0 * tr_yyzz_xxxzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxzz[i] * tbe_0 - 4.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xyyy[i] = tr_yy_yyy[i] - 2.0 * tr_yy_xxyyy[i] * tke_0 - 2.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yyy[i] * tbe_0 + 4.0 * tr_yyzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xyyz[i] = tr_yy_yyz[i] - 2.0 * tr_yy_xxyyz[i] * tke_0 + tr_yyz_yy[i] - 2.0 * tr_yyz_yyzz[i] * tke_0 - 2.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yyz[i] * tbe_0 + 4.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyyz[i] * tbe_0 - 2.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xyzz[i] = tr_yy_yzz[i] - 2.0 * tr_yy_xxyzz[i] * tke_0 + 2.0 * tr_yyz_yz[i] - 2.0 * tr_yyz_yzzz[i] * tke_0 - 4.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_yzz[i] * tbe_0 + 4.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyzz[i] * tbe_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_xzzz[i] = tr_yy_zzz[i] - 2.0 * tr_yy_xxzzz[i] * tke_0 + 3.0 * tr_yyz_zz[i] - 2.0 * tr_yyz_zzzz[i] * tke_0 - 6.0 * tr_yyz_xxzz[i] * tke_0 + 4.0 * tr_yyz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_zzz[i] * tbe_0 + 4.0 * tr_yyzz_xxzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xzzz[i] * tbe_0 - 6.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_yyyy[i] = -2.0 * tr_yy_xyyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_yyyz[i] = -2.0 * tr_yy_xyyyz[i] * tke_0 - 2.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyyz[i] * tbe_0 - 2.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_yyzz[i] = -2.0 * tr_yy_xyyzz[i] * tke_0 - 4.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyzz[i] * tbe_0 - 4.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_yzzz[i] = -2.0 * tr_yy_xyzzz[i] * tke_0 - 6.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yzzz[i] * tbe_0 - 6.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yyz_zzzz[i] = -2.0 * tr_yy_xzzzz[i] * tke_0 - 8.0 * tr_yyz_xzzz[i] * tke_0 + 4.0 * tr_yyz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_zzzz[i] * tbe_0 - 8.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 420-435 components of targeted buffer : FG

    auto tr_0_0_xz_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 420);

    auto tr_0_0_xz_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 421);

    auto tr_0_0_xz_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 422);

    auto tr_0_0_xz_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 423);

    auto tr_0_0_xz_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 424);

    auto tr_0_0_xz_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 425);

    auto tr_0_0_xz_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 426);

    auto tr_0_0_xz_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 427);

    auto tr_0_0_xz_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 428);

    auto tr_0_0_xz_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 429);

    auto tr_0_0_xz_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 430);

    auto tr_0_0_xz_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 431);

    auto tr_0_0_xz_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 432);

    auto tr_0_0_xz_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 433);

    auto tr_0_0_xz_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 434);

    #pragma omp simd aligned(tr_0_0_xz_yzz_xxxx, tr_0_0_xz_yzz_xxxy, tr_0_0_xz_yzz_xxxz, tr_0_0_xz_yzz_xxyy, tr_0_0_xz_yzz_xxyz, tr_0_0_xz_yzz_xxzz, tr_0_0_xz_yzz_xyyy, tr_0_0_xz_yzz_xyyz, tr_0_0_xz_yzz_xyzz, tr_0_0_xz_yzz_xzzz, tr_0_0_xz_yzz_yyyy, tr_0_0_xz_yzz_yyyz, tr_0_0_xz_yzz_yyzz, tr_0_0_xz_yzz_yzzz, tr_0_0_xz_yzz_zzzz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxz, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xyzz_zzzzz, tr_xyzzz_xxxx, tr_xyzzz_xxxy, tr_xyzzz_xxxz, tr_xyzzz_xxyy, tr_xyzzz_xxyz, tr_xyzzz_xxzz, tr_xyzzz_xyyy, tr_xyzzz_xyyz, tr_xyzzz_xyzz, tr_xyzzz_xzzz, tr_xyzzz_yyyy, tr_xyzzz_yyyz, tr_xyzzz_yyzz, tr_xyzzz_yzzz, tr_xyzzz_zzzz, tr_yz_xxx, tr_yz_xxxxx, tr_yz_xxxxy, tr_yz_xxxxz, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyz, tr_yz_yzz, tr_yz_zzz, tr_yzz_xx, tr_yzz_xxxx, tr_yzz_xxxxxz, tr_yzz_xxxxyz, tr_yzz_xxxxzz, tr_yzz_xxxy, tr_yzz_xxxyyz, tr_yzz_xxxyzz, tr_yzz_xxxz, tr_yzz_xxxzzz, tr_yzz_xxyy, tr_yzz_xxyyyz, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxyzzz, tr_yzz_xxzz, tr_yzz_xxzzzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyyyz, tr_yzz_xyyyzz, tr_yzz_xyyz, tr_yzz_xyyzzz, tr_yzz_xyzz, tr_yzz_xyzzzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_xzzzzz, tr_yzz_yy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_zz, tr_yzz_zzzz, tr_yzzz_xxx, tr_yzzz_xxxxx, tr_yzzz_xxxxy, tr_yzzz_xxxxz, tr_yzzz_xxxyy, tr_yzzz_xxxyz, tr_yzzz_xxxzz, tr_yzzz_xxy, tr_yzzz_xxyyy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xxzzz, tr_yzzz_xyy, tr_yzzz_xyyyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_xzzzz, tr_yzzz_yyy, tr_yzzz_yyz, tr_yzzz_yzz, tr_yzzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_yzz_xxxx[i] = 8.0 * tr_yz_xxx[i] - 4.0 * tr_yz_xxxxx[i] * tke_0 - 8.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xxx[i] * tbe_0 + 4.0 * tr_yzzz_xxxxx[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xxxy[i] = 6.0 * tr_yz_xxy[i] - 4.0 * tr_yz_xxxxy[i] * tke_0 - 6.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_xxy[i] * tbe_0 + 4.0 * tr_yzzz_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xxxz[i] = 6.0 * tr_yz_xxz[i] - 4.0 * tr_yz_xxxxz[i] * tke_0 + 3.0 * tr_yzz_xx[i] - 6.0 * tr_yzz_xxzz[i] * tke_0 - 2.0 * tr_yzz_xxxx[i] * tke_0 + 4.0 * tr_yzz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_xxz[i] * tbe_0 + 4.0 * tr_yzzz_xxxxz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 - 2.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xxyy[i] = 4.0 * tr_yz_xyy[i] - 4.0 * tr_yz_xxxyy[i] * tke_0 - 4.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyy[i] * tbe_0 + 4.0 * tr_yzzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xxyz[i] = 4.0 * tr_yz_xyz[i] - 4.0 * tr_yz_xxxyz[i] * tke_0 + 2.0 * tr_yzz_xy[i] - 4.0 * tr_yzz_xyzz[i] * tke_0 - 2.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyz[i] * tbe_0 + 4.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 - 2.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xxzz[i] = 4.0 * tr_yz_xzz[i] - 4.0 * tr_yz_xxxzz[i] * tke_0 + 4.0 * tr_yzz_xz[i] - 4.0 * tr_yzz_xzzz[i] * tke_0 - 4.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xzz[i] * tbe_0 + 4.0 * tr_yzzz_xxxzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 - 4.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xyyy[i] = 2.0 * tr_yz_yyy[i] - 4.0 * tr_yz_xxyyy[i] * tke_0 - 2.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yyy[i] * tbe_0 + 4.0 * tr_yzzz_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xyyz[i] = 2.0 * tr_yz_yyz[i] - 4.0 * tr_yz_xxyyz[i] * tke_0 + tr_yzz_yy[i] - 2.0 * tr_yzz_yyzz[i] * tke_0 - 2.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yyz[i] * tbe_0 + 4.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 - 2.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xyzz[i] = 2.0 * tr_yz_yzz[i] - 4.0 * tr_yz_xxyzz[i] * tke_0 + 2.0 * tr_yzz_yz[i] - 2.0 * tr_yzz_yzzz[i] * tke_0 - 4.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_yzz[i] * tbe_0 + 4.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_xzzz[i] = 2.0 * tr_yz_zzz[i] - 4.0 * tr_yz_xxzzz[i] * tke_0 + 3.0 * tr_yzz_zz[i] - 2.0 * tr_yzz_zzzz[i] * tke_0 - 6.0 * tr_yzz_xxzz[i] * tke_0 + 4.0 * tr_yzz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_zzz[i] * tbe_0 + 4.0 * tr_yzzz_xxzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 - 6.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_yyyy[i] = -4.0 * tr_yz_xyyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_yyyz[i] = -4.0 * tr_yz_xyyyz[i] * tke_0 - 2.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 - 2.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_yyzz[i] = -4.0 * tr_yz_xyyzz[i] * tke_0 - 4.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 - 4.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_yzzz[i] = -4.0 * tr_yz_xyzzz[i] * tke_0 - 6.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 - 6.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_yzz_zzzz[i] = -4.0 * tr_yz_xzzzz[i] * tke_0 - 8.0 * tr_yzz_xzzz[i] * tke_0 + 4.0 * tr_yzz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 - 8.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 435-450 components of targeted buffer : FG

    auto tr_0_0_xz_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 435);

    auto tr_0_0_xz_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 436);

    auto tr_0_0_xz_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 437);

    auto tr_0_0_xz_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 438);

    auto tr_0_0_xz_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 439);

    auto tr_0_0_xz_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 440);

    auto tr_0_0_xz_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 441);

    auto tr_0_0_xz_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 442);

    auto tr_0_0_xz_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 443);

    auto tr_0_0_xz_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 444);

    auto tr_0_0_xz_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 445);

    auto tr_0_0_xz_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 446);

    auto tr_0_0_xz_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 447);

    auto tr_0_0_xz_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 448);

    auto tr_0_0_xz_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 449);

    #pragma omp simd aligned(tr_0_0_xz_zzz_xxxx, tr_0_0_xz_zzz_xxxy, tr_0_0_xz_zzz_xxxz, tr_0_0_xz_zzz_xxyy, tr_0_0_xz_zzz_xxyz, tr_0_0_xz_zzz_xxzz, tr_0_0_xz_zzz_xyyy, tr_0_0_xz_zzz_xyyz, tr_0_0_xz_zzz_xyzz, tr_0_0_xz_zzz_xzzz, tr_0_0_xz_zzz_yyyy, tr_0_0_xz_zzz_yyyz, tr_0_0_xz_zzz_yyzz, tr_0_0_xz_zzz_yzzz, tr_0_0_xz_zzz_zzzz, tr_xzz_xxxx, tr_xzz_xxxy, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyz, tr_xzz_xxzz, tr_xzz_xyyy, tr_xzz_xyyz, tr_xzz_xyzz, tr_xzz_xzzz, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yzzz, tr_xzz_zzzz, tr_xzzz_xxx, tr_xzzz_xxxxz, tr_xzzz_xxxyz, tr_xzzz_xxxzz, tr_xzzz_xxy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xxzzz, tr_xzzz_xyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_xzzzz, tr_xzzz_yyy, tr_xzzz_yyyyz, tr_xzzz_yyyzz, tr_xzzz_yyz, tr_xzzz_yyzzz, tr_xzzz_yzz, tr_xzzz_yzzzz, tr_xzzz_zzz, tr_xzzz_zzzzz, tr_xzzzz_xxxx, tr_xzzzz_xxxy, tr_xzzzz_xxxz, tr_xzzzz_xxyy, tr_xzzzz_xxyz, tr_xzzzz_xxzz, tr_xzzzz_xyyy, tr_xzzzz_xyyz, tr_xzzzz_xyzz, tr_xzzzz_xzzz, tr_xzzzz_yyyy, tr_xzzzz_yyyz, tr_xzzzz_yyzz, tr_xzzzz_yzzz, tr_xzzzz_zzzz, tr_zz_xxx, tr_zz_xxxxx, tr_zz_xxxxy, tr_zz_xxxxz, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyz, tr_zz_yzz, tr_zz_zzz, tr_zzz_xx, tr_zzz_xxxx, tr_zzz_xxxxxz, tr_zzz_xxxxyz, tr_zzz_xxxxzz, tr_zzz_xxxy, tr_zzz_xxxyyz, tr_zzz_xxxyzz, tr_zzz_xxxz, tr_zzz_xxxzzz, tr_zzz_xxyy, tr_zzz_xxyyyz, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxyzzz, tr_zzz_xxzz, tr_zzz_xxzzzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyyyz, tr_zzz_xyyyzz, tr_zzz_xyyz, tr_zzz_xyyzzz, tr_zzz_xyzz, tr_zzz_xyzzzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_xzzzzz, tr_zzz_yy, tr_zzz_yyyz, tr_zzz_yyzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_zz, tr_zzz_zzzz, tr_zzzz_xxx, tr_zzzz_xxxxx, tr_zzzz_xxxxy, tr_zzzz_xxxxz, tr_zzzz_xxxyy, tr_zzzz_xxxyz, tr_zzzz_xxxzz, tr_zzzz_xxy, tr_zzzz_xxyyy, tr_zzzz_xxyyz, tr_zzzz_xxyzz, tr_zzzz_xxz, tr_zzzz_xxzzz, tr_zzzz_xyy, tr_zzzz_xyyyy, tr_zzzz_xyyyz, tr_zzzz_xyyzz, tr_zzzz_xyz, tr_zzzz_xyzzz, tr_zzzz_xzz, tr_zzzz_xzzzz, tr_zzzz_yyy, tr_zzzz_yyz, tr_zzzz_yzz, tr_zzzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_xz_zzz_xxxx[i] = 12.0 * tr_zz_xxx[i] - 6.0 * tr_zz_xxxxx[i] * tke_0 - 8.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxxxz[i] * tke_0 * tke_0 - 8.0 * tr_zzzz_xxx[i] * tbe_0 + 4.0 * tr_zzzz_xxxxx[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxxx[i] * tbe_0 + 4.0 * tr_xzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xxxy[i] = 9.0 * tr_zz_xxy[i] - 6.0 * tr_zz_xxxxy[i] * tke_0 - 6.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxxxyz[i] * tke_0 * tke_0 - 6.0 * tr_zzzz_xxy[i] * tbe_0 + 4.0 * tr_zzzz_xxxxy[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxxy[i] * tbe_0 + 4.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xxxz[i] = 9.0 * tr_zz_xxz[i] - 6.0 * tr_zz_xxxxz[i] * tke_0 + 3.0 * tr_zzz_xx[i] - 6.0 * tr_zzz_xxzz[i] * tke_0 - 2.0 * tr_zzz_xxxx[i] * tke_0 + 4.0 * tr_zzz_xxxxzz[i] * tke_0 * tke_0 - 6.0 * tr_zzzz_xxz[i] * tbe_0 + 4.0 * tr_zzzz_xxxxz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxxz[i] * tbe_0 - 2.0 * tr_xzzz_xxx[i] * tbe_0 + 4.0 * tr_xzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xxyy[i] = 6.0 * tr_zz_xyy[i] - 6.0 * tr_zz_xxxyy[i] * tke_0 - 4.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xxxyyz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xyy[i] * tbe_0 + 4.0 * tr_zzzz_xxxyy[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxyy[i] * tbe_0 + 4.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xxyz[i] = 6.0 * tr_zz_xyz[i] - 6.0 * tr_zz_xxxyz[i] * tke_0 + 2.0 * tr_zzz_xy[i] - 4.0 * tr_zzz_xyzz[i] * tke_0 - 2.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxyzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xyz[i] * tbe_0 + 4.0 * tr_zzzz_xxxyz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxyz[i] * tbe_0 - 2.0 * tr_xzzz_xxy[i] * tbe_0 + 4.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xxzz[i] = 6.0 * tr_zz_xzz[i] - 6.0 * tr_zz_xxxzz[i] * tke_0 + 4.0 * tr_zzz_xz[i] - 4.0 * tr_zzz_xzzz[i] * tke_0 - 4.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xzz[i] * tbe_0 + 4.0 * tr_zzzz_xxxzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xxzz[i] * tbe_0 - 4.0 * tr_xzzz_xxz[i] * tbe_0 + 4.0 * tr_xzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xyyy[i] = 3.0 * tr_zz_yyy[i] - 6.0 * tr_zz_xxyyy[i] * tke_0 - 2.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_xxyyyz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_yyy[i] * tbe_0 + 4.0 * tr_zzzz_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xyyy[i] * tbe_0 + 4.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xyyz[i] = 3.0 * tr_zz_yyz[i] - 6.0 * tr_zz_xxyyz[i] * tke_0 + tr_zzz_yy[i] - 2.0 * tr_zzz_yyzz[i] * tke_0 - 2.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_yyz[i] * tbe_0 + 4.0 * tr_zzzz_xxyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xyyz[i] * tbe_0 - 2.0 * tr_xzzz_xyy[i] * tbe_0 + 4.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xyzz[i] = 3.0 * tr_zz_yzz[i] - 6.0 * tr_zz_xxyzz[i] * tke_0 + 2.0 * tr_zzz_yz[i] - 2.0 * tr_zzz_yzzz[i] * tke_0 - 4.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyzzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_yzz[i] * tbe_0 + 4.0 * tr_zzzz_xxyzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xyzz[i] * tbe_0 - 4.0 * tr_xzzz_xyz[i] * tbe_0 + 4.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_xzzz[i] = 3.0 * tr_zz_zzz[i] - 6.0 * tr_zz_xxzzz[i] * tke_0 + 3.0 * tr_zzz_zz[i] - 2.0 * tr_zzz_zzzz[i] * tke_0 - 6.0 * tr_zzz_xxzz[i] * tke_0 + 4.0 * tr_zzz_xxzzzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_zzz[i] * tbe_0 + 4.0 * tr_zzzz_xxzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_xzzz[i] * tbe_0 - 6.0 * tr_xzzz_xzz[i] * tbe_0 + 4.0 * tr_xzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_yyyy[i] = -6.0 * tr_zz_xyyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyyz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xyyyy[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_yyyy[i] * tbe_0 + 4.0 * tr_xzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_yyyz[i] = -6.0 * tr_zz_xyyyz[i] * tke_0 - 2.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_yyyz[i] * tbe_0 - 2.0 * tr_xzzz_yyy[i] * tbe_0 + 4.0 * tr_xzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_yyzz[i] = -6.0 * tr_zz_xyyzz[i] * tke_0 - 4.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xyyzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_yyzz[i] * tbe_0 - 4.0 * tr_xzzz_yyz[i] * tbe_0 + 4.0 * tr_xzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_yzzz[i] = -6.0 * tr_zz_xyzzz[i] * tke_0 - 6.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_yzzz[i] * tbe_0 - 6.0 * tr_xzzz_yzz[i] * tbe_0 + 4.0 * tr_xzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_xz_zzz_zzzz[i] = -6.0 * tr_zz_xzzzz[i] * tke_0 - 8.0 * tr_zzz_xzzz[i] * tke_0 + 4.0 * tr_zzz_xzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xzzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xzz_zzzz[i] * tbe_0 - 8.0 * tr_xzzz_zzz[i] * tbe_0 + 4.0 * tr_xzzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 450-465 components of targeted buffer : FG

    auto tr_0_0_yy_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg + 450);

    auto tr_0_0_yy_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 451);

    auto tr_0_0_yy_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 452);

    auto tr_0_0_yy_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 453);

    auto tr_0_0_yy_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 454);

    auto tr_0_0_yy_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 455);

    auto tr_0_0_yy_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 456);

    auto tr_0_0_yy_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 457);

    auto tr_0_0_yy_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 458);

    auto tr_0_0_yy_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 459);

    auto tr_0_0_yy_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 460);

    auto tr_0_0_yy_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 461);

    auto tr_0_0_yy_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 462);

    auto tr_0_0_yy_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 463);

    auto tr_0_0_yy_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 464);

    #pragma omp simd aligned(tr_0_0_yy_xxx_xxxx, tr_0_0_yy_xxx_xxxy, tr_0_0_yy_xxx_xxxz, tr_0_0_yy_xxx_xxyy, tr_0_0_yy_xxx_xxyz, tr_0_0_yy_xxx_xxzz, tr_0_0_yy_xxx_xyyy, tr_0_0_yy_xxx_xyyz, tr_0_0_yy_xxx_xyzz, tr_0_0_yy_xxx_xzzz, tr_0_0_yy_xxx_yyyy, tr_0_0_yy_xxx_yyyz, tr_0_0_yy_xxx_yyzz, tr_0_0_yy_xxx_yzzz, tr_0_0_yy_xxx_zzzz, tr_xxx_xx, tr_xxx_xxxx, tr_xxx_xxxxyy, tr_xxx_xxxy, tr_xxx_xxxyyy, tr_xxx_xxxyyz, tr_xxx_xxxz, tr_xxx_xxyy, tr_xxx_xxyyyy, tr_xxx_xxyyyz, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyyyy, tr_xxx_xyyyyz, tr_xxx_xyyyzz, tr_xxx_xyyz, tr_xxx_xyyzzz, tr_xxx_xyzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_yy, tr_xxx_yyyy, tr_xxx_yyyyyy, tr_xxx_yyyyyz, tr_xxx_yyyyzz, tr_xxx_yyyz, tr_xxx_yyyzzz, tr_xxx_yyzz, tr_xxx_yyzzzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_zz, tr_xxx_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxy, tr_xxxy_xxxyy, tr_xxxy_xxxyz, tr_xxxy_xxy, tr_xxxy_xxyyy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xyy, tr_xxxy_xyyyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_yyy, tr_xxxy_yyyyy, tr_xxxy_yyyyz, tr_xxxy_yyyzz, tr_xxxy_yyz, tr_xxxy_yyzzz, tr_xxxy_yzz, tr_xxxy_yzzzz, tr_xxxy_zzz, tr_xxxyy_xxxx, tr_xxxyy_xxxy, tr_xxxyy_xxxz, tr_xxxyy_xxyy, tr_xxxyy_xxyz, tr_xxxyy_xxzz, tr_xxxyy_xyyy, tr_xxxyy_xyyz, tr_xxxyy_xyzz, tr_xxxyy_xzzz, tr_xxxyy_yyyy, tr_xxxyy_yyyz, tr_xxxyy_yyzz, tr_xxxyy_yzzz, tr_xxxyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xxx_xxxx[i] = -2.0 * tr_xxx_xxxx[i] * tbe_0 - 2.0 * tr_xxx_xxxx[i] * tke_0 + 4.0 * tr_xxx_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xxxy[i] = -2.0 * tr_xxx_xxxy[i] * tbe_0 - 6.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xxx[i] * tbe_0 + 8.0 * tr_xxxy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xxxz[i] = -2.0 * tr_xxx_xxxz[i] * tbe_0 - 2.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xxyy[i] = 2.0 * tr_xxx_xx[i] - 2.0 * tr_xxx_xxyy[i] * tbe_0 - 10.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xxy[i] * tbe_0 + 8.0 * tr_xxxy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xxyz[i] = -2.0 * tr_xxx_xxyz[i] * tbe_0 - 6.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xxz[i] * tbe_0 + 8.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xxzz[i] = -2.0 * tr_xxx_xxzz[i] * tbe_0 - 2.0 * tr_xxx_xxzz[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xyyy[i] = 6.0 * tr_xxx_xy[i] - 2.0 * tr_xxx_xyyy[i] * tbe_0 - 14.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xxxy_xyy[i] * tbe_0 + 8.0 * tr_xxxy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xyyz[i] = 2.0 * tr_xxx_xz[i] - 2.0 * tr_xxx_xyyz[i] * tbe_0 - 10.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_xyz[i] * tbe_0 + 8.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xyzz[i] = -2.0 * tr_xxx_xyzz[i] * tbe_0 - 6.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_xzz[i] * tbe_0 + 8.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_xzzz[i] = -2.0 * tr_xxx_xzzz[i] * tbe_0 - 2.0 * tr_xxx_xzzz[i] * tke_0 + 4.0 * tr_xxx_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_yyyy[i] = 12.0 * tr_xxx_yy[i] - 2.0 * tr_xxx_yyyy[i] * tbe_0 - 18.0 * tr_xxx_yyyy[i] * tke_0 + 4.0 * tr_xxx_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xxxy_yyy[i] * tbe_0 + 8.0 * tr_xxxy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_yyyz[i] = 6.0 * tr_xxx_yz[i] - 2.0 * tr_xxx_yyyz[i] * tbe_0 - 14.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xxxy_yyz[i] * tbe_0 + 8.0 * tr_xxxy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_yyzz[i] = 2.0 * tr_xxx_zz[i] - 2.0 * tr_xxx_yyzz[i] * tbe_0 - 10.0 * tr_xxx_yyzz[i] * tke_0 + 4.0 * tr_xxx_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxy_yzz[i] * tbe_0 + 8.0 * tr_xxxy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_yzzz[i] = -2.0 * tr_xxx_yzzz[i] * tbe_0 - 6.0 * tr_xxx_yzzz[i] * tke_0 + 4.0 * tr_xxx_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxy_zzz[i] * tbe_0 + 8.0 * tr_xxxy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxx_zzzz[i] = -2.0 * tr_xxx_zzzz[i] * tbe_0 - 2.0 * tr_xxx_zzzz[i] * tke_0 + 4.0 * tr_xxx_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 465-480 components of targeted buffer : FG

    auto tr_0_0_yy_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 465);

    auto tr_0_0_yy_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 466);

    auto tr_0_0_yy_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 467);

    auto tr_0_0_yy_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 468);

    auto tr_0_0_yy_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 469);

    auto tr_0_0_yy_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 470);

    auto tr_0_0_yy_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 471);

    auto tr_0_0_yy_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 472);

    auto tr_0_0_yy_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 473);

    auto tr_0_0_yy_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 474);

    auto tr_0_0_yy_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 475);

    auto tr_0_0_yy_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 476);

    auto tr_0_0_yy_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 477);

    auto tr_0_0_yy_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 478);

    auto tr_0_0_yy_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 479);

    #pragma omp simd aligned(tr_0_0_yy_xxy_xxxx, tr_0_0_yy_xxy_xxxy, tr_0_0_yy_xxy_xxxz, tr_0_0_yy_xxy_xxyy, tr_0_0_yy_xxy_xxyz, tr_0_0_yy_xxy_xxzz, tr_0_0_yy_xxy_xyyy, tr_0_0_yy_xxy_xyyz, tr_0_0_yy_xxy_xyzz, tr_0_0_yy_xxy_xzzz, tr_0_0_yy_xxy_yyyy, tr_0_0_yy_xxy_yyyz, tr_0_0_yy_xxy_yyzz, tr_0_0_yy_xxy_yzzz, tr_0_0_yy_xxy_zzzz, tr_xx_xxx, tr_xx_xxxxy, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_yyy, tr_xx_yyyyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xxy_xx, tr_xxy_xxxx, tr_xxy_xxxxyy, tr_xxy_xxxy, tr_xxy_xxxyyy, tr_xxy_xxxyyz, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyyyy, tr_xxy_xxyyyz, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyyyy, tr_xxy_xyyyyz, tr_xxy_xyyyzz, tr_xxy_xyyz, tr_xxy_xyyzzz, tr_xxy_xyzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_yy, tr_xxy_yyyy, tr_xxy_yyyyyy, tr_xxy_yyyyyz, tr_xxy_yyyyzz, tr_xxy_yyyz, tr_xxy_yyyzzz, tr_xxy_yyzz, tr_xxy_yyzzzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_zz, tr_xxy_zzzz, tr_xxyy_xxx, tr_xxyy_xxxxy, tr_xxyy_xxxyy, tr_xxyy_xxxyz, tr_xxyy_xxy, tr_xxyy_xxyyy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xyy, tr_xxyy_xyyyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_yyy, tr_xxyy_yyyyy, tr_xxyy_yyyyz, tr_xxyy_yyyzz, tr_xxyy_yyz, tr_xxyy_yyzzz, tr_xxyy_yzz, tr_xxyy_yzzzz, tr_xxyy_zzz, tr_xxyyy_xxxx, tr_xxyyy_xxxy, tr_xxyyy_xxxz, tr_xxyyy_xxyy, tr_xxyyy_xxyz, tr_xxyyy_xxzz, tr_xxyyy_xyyy, tr_xxyyy_xyyz, tr_xxyyy_xyzz, tr_xxyyy_xzzz, tr_xxyyy_yyyy, tr_xxyyy_yyyz, tr_xxyyy_yyzz, tr_xxyyy_yzzz, tr_xxyyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xxy_xxxx[i] = -4.0 * tr_xx_xxxxy[i] * tke_0 - 6.0 * tr_xxy_xxxx[i] * tbe_0 - 2.0 * tr_xxy_xxxx[i] * tke_0 + 4.0 * tr_xxy_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xxxy[i] = 2.0 * tr_xx_xxx[i] - 4.0 * tr_xx_xxxyy[i] * tke_0 - 6.0 * tr_xxy_xxxy[i] * tbe_0 - 6.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xxx[i] * tbe_0 + 8.0 * tr_xxyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xxxz[i] = -4.0 * tr_xx_xxxyz[i] * tke_0 - 6.0 * tr_xxy_xxxz[i] * tbe_0 - 2.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xxyy[i] = 4.0 * tr_xx_xxy[i] - 4.0 * tr_xx_xxyyy[i] * tke_0 + 2.0 * tr_xxy_xx[i] - 6.0 * tr_xxy_xxyy[i] * tbe_0 - 10.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xxy[i] * tbe_0 + 8.0 * tr_xxyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xxyz[i] = 2.0 * tr_xx_xxz[i] - 4.0 * tr_xx_xxyyz[i] * tke_0 - 6.0 * tr_xxy_xxyz[i] * tbe_0 - 6.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xxz[i] * tbe_0 + 8.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xxzz[i] = -4.0 * tr_xx_xxyzz[i] * tke_0 - 6.0 * tr_xxy_xxzz[i] * tbe_0 - 2.0 * tr_xxy_xxzz[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xyyy[i] = 6.0 * tr_xx_xyy[i] - 4.0 * tr_xx_xyyyy[i] * tke_0 + 6.0 * tr_xxy_xy[i] - 6.0 * tr_xxy_xyyy[i] * tbe_0 - 14.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xxyy_xyy[i] * tbe_0 + 8.0 * tr_xxyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xyyz[i] = 4.0 * tr_xx_xyz[i] - 4.0 * tr_xx_xyyyz[i] * tke_0 + 2.0 * tr_xxy_xz[i] - 6.0 * tr_xxy_xyyz[i] * tbe_0 - 10.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_xyz[i] * tbe_0 + 8.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xyzz[i] = 2.0 * tr_xx_xzz[i] - 4.0 * tr_xx_xyyzz[i] * tke_0 - 6.0 * tr_xxy_xyzz[i] * tbe_0 - 6.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_xzz[i] * tbe_0 + 8.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_xzzz[i] = -4.0 * tr_xx_xyzzz[i] * tke_0 - 6.0 * tr_xxy_xzzz[i] * tbe_0 - 2.0 * tr_xxy_xzzz[i] * tke_0 + 4.0 * tr_xxy_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_yyyy[i] = 8.0 * tr_xx_yyy[i] - 4.0 * tr_xx_yyyyy[i] * tke_0 + 12.0 * tr_xxy_yy[i] - 6.0 * tr_xxy_yyyy[i] * tbe_0 - 18.0 * tr_xxy_yyyy[i] * tke_0 + 4.0 * tr_xxy_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xxyy_yyy[i] * tbe_0 + 8.0 * tr_xxyy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_yyyz[i] = 6.0 * tr_xx_yyz[i] - 4.0 * tr_xx_yyyyz[i] * tke_0 + 6.0 * tr_xxy_yz[i] - 6.0 * tr_xxy_yyyz[i] * tbe_0 - 14.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xxyy_yyz[i] * tbe_0 + 8.0 * tr_xxyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_yyzz[i] = 4.0 * tr_xx_yzz[i] - 4.0 * tr_xx_yyyzz[i] * tke_0 + 2.0 * tr_xxy_zz[i] - 6.0 * tr_xxy_yyzz[i] * tbe_0 - 10.0 * tr_xxy_yyzz[i] * tke_0 + 4.0 * tr_xxy_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyy_yzz[i] * tbe_0 + 8.0 * tr_xxyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_yzzz[i] = 2.0 * tr_xx_zzz[i] - 4.0 * tr_xx_yyzzz[i] * tke_0 - 6.0 * tr_xxy_yzzz[i] * tbe_0 - 6.0 * tr_xxy_yzzz[i] * tke_0 + 4.0 * tr_xxy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyy_zzz[i] * tbe_0 + 8.0 * tr_xxyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxy_zzzz[i] = -4.0 * tr_xx_yzzzz[i] * tke_0 - 6.0 * tr_xxy_zzzz[i] * tbe_0 - 2.0 * tr_xxy_zzzz[i] * tke_0 + 4.0 * tr_xxy_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 480-495 components of targeted buffer : FG

    auto tr_0_0_yy_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 480);

    auto tr_0_0_yy_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 481);

    auto tr_0_0_yy_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 482);

    auto tr_0_0_yy_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 483);

    auto tr_0_0_yy_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 484);

    auto tr_0_0_yy_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 485);

    auto tr_0_0_yy_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 486);

    auto tr_0_0_yy_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 487);

    auto tr_0_0_yy_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 488);

    auto tr_0_0_yy_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 489);

    auto tr_0_0_yy_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 490);

    auto tr_0_0_yy_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 491);

    auto tr_0_0_yy_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 492);

    auto tr_0_0_yy_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 493);

    auto tr_0_0_yy_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 494);

    #pragma omp simd aligned(tr_0_0_yy_xxz_xxxx, tr_0_0_yy_xxz_xxxy, tr_0_0_yy_xxz_xxxz, tr_0_0_yy_xxz_xxyy, tr_0_0_yy_xxz_xxyz, tr_0_0_yy_xxz_xxzz, tr_0_0_yy_xxz_xyyy, tr_0_0_yy_xxz_xyyz, tr_0_0_yy_xxz_xyzz, tr_0_0_yy_xxz_xzzz, tr_0_0_yy_xxz_yyyy, tr_0_0_yy_xxz_yyyz, tr_0_0_yy_xxz_yyzz, tr_0_0_yy_xxz_yzzz, tr_0_0_yy_xxz_zzzz, tr_xxyyz_xxxx, tr_xxyyz_xxxy, tr_xxyyz_xxxz, tr_xxyyz_xxyy, tr_xxyyz_xxyz, tr_xxyyz_xxzz, tr_xxyyz_xyyy, tr_xxyyz_xyyz, tr_xxyyz_xyzz, tr_xxyyz_xzzz, tr_xxyyz_yyyy, tr_xxyyz_yyyz, tr_xxyyz_yyzz, tr_xxyyz_yzzz, tr_xxyyz_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxy, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_yyy, tr_xxyz_yyyyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxz_xx, tr_xxz_xxxx, tr_xxz_xxxxyy, tr_xxz_xxxy, tr_xxz_xxxyyy, tr_xxz_xxxyyz, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyyyy, tr_xxz_xxyyyz, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyyyy, tr_xxz_xyyyyz, tr_xxz_xyyyzz, tr_xxz_xyyz, tr_xxz_xyyzzz, tr_xxz_xyzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_yy, tr_xxz_yyyy, tr_xxz_yyyyyy, tr_xxz_yyyyyz, tr_xxz_yyyyzz, tr_xxz_yyyz, tr_xxz_yyyzzz, tr_xxz_yyzz, tr_xxz_yyzzzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_zz, tr_xxz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xxz_xxxx[i] = -2.0 * tr_xxz_xxxx[i] * tbe_0 - 2.0 * tr_xxz_xxxx[i] * tke_0 + 4.0 * tr_xxz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xxxy[i] = -2.0 * tr_xxz_xxxy[i] * tbe_0 - 6.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xxx[i] * tbe_0 + 8.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xxxz[i] = -2.0 * tr_xxz_xxxz[i] * tbe_0 - 2.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xxyy[i] = 2.0 * tr_xxz_xx[i] - 2.0 * tr_xxz_xxyy[i] * tbe_0 - 10.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xxy[i] * tbe_0 + 8.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xxyz[i] = -2.0 * tr_xxz_xxyz[i] * tbe_0 - 6.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xxz[i] * tbe_0 + 8.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xxzz[i] = -2.0 * tr_xxz_xxzz[i] * tbe_0 - 2.0 * tr_xxz_xxzz[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xyyy[i] = 6.0 * tr_xxz_xy[i] - 2.0 * tr_xxz_xyyy[i] * tbe_0 - 14.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_xyy[i] * tbe_0 + 8.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xyyz[i] = 2.0 * tr_xxz_xz[i] - 2.0 * tr_xxz_xyyz[i] * tbe_0 - 10.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xyz[i] * tbe_0 + 8.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xyzz[i] = -2.0 * tr_xxz_xyzz[i] * tbe_0 - 6.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xzz[i] * tbe_0 + 8.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_xzzz[i] = -2.0 * tr_xxz_xzzz[i] * tbe_0 - 2.0 * tr_xxz_xzzz[i] * tke_0 + 4.0 * tr_xxz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_yyyy[i] = 12.0 * tr_xxz_yy[i] - 2.0 * tr_xxz_yyyy[i] * tbe_0 - 18.0 * tr_xxz_yyyy[i] * tke_0 + 4.0 * tr_xxz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xxyz_yyy[i] * tbe_0 + 8.0 * tr_xxyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_yyyz[i] = 6.0 * tr_xxz_yz[i] - 2.0 * tr_xxz_yyyz[i] * tbe_0 - 14.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_yyz[i] * tbe_0 + 8.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_yyzz[i] = 2.0 * tr_xxz_zz[i] - 2.0 * tr_xxz_yyzz[i] * tbe_0 - 10.0 * tr_xxz_yyzz[i] * tke_0 + 4.0 * tr_xxz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_yzz[i] * tbe_0 + 8.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_yzzz[i] = -2.0 * tr_xxz_yzzz[i] * tbe_0 - 6.0 * tr_xxz_yzzz[i] * tke_0 + 4.0 * tr_xxz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_zzz[i] * tbe_0 + 8.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xxz_zzzz[i] = -2.0 * tr_xxz_zzzz[i] * tbe_0 - 2.0 * tr_xxz_zzzz[i] * tke_0 + 4.0 * tr_xxz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 495-510 components of targeted buffer : FG

    auto tr_0_0_yy_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 495);

    auto tr_0_0_yy_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 496);

    auto tr_0_0_yy_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 497);

    auto tr_0_0_yy_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 498);

    auto tr_0_0_yy_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 499);

    auto tr_0_0_yy_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 500);

    auto tr_0_0_yy_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 501);

    auto tr_0_0_yy_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 502);

    auto tr_0_0_yy_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 503);

    auto tr_0_0_yy_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 504);

    auto tr_0_0_yy_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 505);

    auto tr_0_0_yy_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 506);

    auto tr_0_0_yy_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 507);

    auto tr_0_0_yy_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 508);

    auto tr_0_0_yy_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 509);

    #pragma omp simd aligned(tr_0_0_yy_xyy_xxxx, tr_0_0_yy_xyy_xxxy, tr_0_0_yy_xyy_xxxz, tr_0_0_yy_xyy_xxyy, tr_0_0_yy_xyy_xxyz, tr_0_0_yy_xyy_xxzz, tr_0_0_yy_xyy_xyyy, tr_0_0_yy_xyy_xyyz, tr_0_0_yy_xyy_xyzz, tr_0_0_yy_xyy_xzzz, tr_0_0_yy_xyy_yyyy, tr_0_0_yy_xyy_yyyz, tr_0_0_yy_xyy_yyzz, tr_0_0_yy_xyy_yzzz, tr_0_0_yy_xyy_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xy_xxx, tr_xy_xxxxy, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_yyy, tr_xy_yyyyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xyy_xx, tr_xyy_xxxx, tr_xyy_xxxxyy, tr_xyy_xxxy, tr_xyy_xxxyyy, tr_xyy_xxxyyz, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyyyy, tr_xyy_xxyyyz, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyyyy, tr_xyy_xyyyyz, tr_xyy_xyyyzz, tr_xyy_xyyz, tr_xyy_xyyzzz, tr_xyy_xyzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_yy, tr_xyy_yyyy, tr_xyy_yyyyyy, tr_xyy_yyyyyz, tr_xyy_yyyyzz, tr_xyy_yyyz, tr_xyy_yyyzzz, tr_xyy_yyzz, tr_xyy_yyzzzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_zz, tr_xyy_zzzz, tr_xyyy_xxx, tr_xyyy_xxxxy, tr_xyyy_xxxyy, tr_xyyy_xxxyz, tr_xyyy_xxy, tr_xyyy_xxyyy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xyy, tr_xyyy_xyyyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_yyy, tr_xyyy_yyyyy, tr_xyyy_yyyyz, tr_xyyy_yyyzz, tr_xyyy_yyz, tr_xyyy_yyzzz, tr_xyyy_yzz, tr_xyyy_yzzzz, tr_xyyy_zzz, tr_xyyyy_xxxx, tr_xyyyy_xxxy, tr_xyyyy_xxxz, tr_xyyyy_xxyy, tr_xyyyy_xxyz, tr_xyyyy_xxzz, tr_xyyyy_xyyy, tr_xyyyy_xyyz, tr_xyyyy_xyzz, tr_xyyyy_xzzz, tr_xyyyy_yyyy, tr_xyyyy_yyyz, tr_xyyyy_yyzz, tr_xyyyy_yzzz, tr_xyyyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xyy_xxxx[i] = 2.0 * tr_x_xxxx[i] - 8.0 * tr_xy_xxxxy[i] * tke_0 - 10.0 * tr_xyy_xxxx[i] * tbe_0 - 2.0 * tr_xyy_xxxx[i] * tke_0 + 4.0 * tr_xyy_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xxxy[i] = 2.0 * tr_x_xxxy[i] + 4.0 * tr_xy_xxx[i] - 8.0 * tr_xy_xxxyy[i] * tke_0 - 10.0 * tr_xyy_xxxy[i] * tbe_0 - 6.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xxx[i] * tbe_0 + 8.0 * tr_xyyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xxxz[i] = 2.0 * tr_x_xxxz[i] - 8.0 * tr_xy_xxxyz[i] * tke_0 - 10.0 * tr_xyy_xxxz[i] * tbe_0 - 2.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xxyy[i] = 2.0 * tr_x_xxyy[i] + 8.0 * tr_xy_xxy[i] - 8.0 * tr_xy_xxyyy[i] * tke_0 + 2.0 * tr_xyy_xx[i] - 10.0 * tr_xyy_xxyy[i] * tbe_0 - 10.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xxy[i] * tbe_0 + 8.0 * tr_xyyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xxyz[i] = 2.0 * tr_x_xxyz[i] + 4.0 * tr_xy_xxz[i] - 8.0 * tr_xy_xxyyz[i] * tke_0 - 10.0 * tr_xyy_xxyz[i] * tbe_0 - 6.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xxz[i] * tbe_0 + 8.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xxzz[i] = 2.0 * tr_x_xxzz[i] - 8.0 * tr_xy_xxyzz[i] * tke_0 - 10.0 * tr_xyy_xxzz[i] * tbe_0 - 2.0 * tr_xyy_xxzz[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xyyy[i] = 2.0 * tr_x_xyyy[i] + 12.0 * tr_xy_xyy[i] - 8.0 * tr_xy_xyyyy[i] * tke_0 + 6.0 * tr_xyy_xy[i] - 10.0 * tr_xyy_xyyy[i] * tbe_0 - 14.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xyyy_xyy[i] * tbe_0 + 8.0 * tr_xyyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xyyz[i] = 2.0 * tr_x_xyyz[i] + 8.0 * tr_xy_xyz[i] - 8.0 * tr_xy_xyyyz[i] * tke_0 + 2.0 * tr_xyy_xz[i] - 10.0 * tr_xyy_xyyz[i] * tbe_0 - 10.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_xyz[i] * tbe_0 + 8.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xyzz[i] = 2.0 * tr_x_xyzz[i] + 4.0 * tr_xy_xzz[i] - 8.0 * tr_xy_xyyzz[i] * tke_0 - 10.0 * tr_xyy_xyzz[i] * tbe_0 - 6.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_xzz[i] * tbe_0 + 8.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_xzzz[i] = 2.0 * tr_x_xzzz[i] - 8.0 * tr_xy_xyzzz[i] * tke_0 - 10.0 * tr_xyy_xzzz[i] * tbe_0 - 2.0 * tr_xyy_xzzz[i] * tke_0 + 4.0 * tr_xyy_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_yyyy[i] = 2.0 * tr_x_yyyy[i] + 16.0 * tr_xy_yyy[i] - 8.0 * tr_xy_yyyyy[i] * tke_0 + 12.0 * tr_xyy_yy[i] - 10.0 * tr_xyy_yyyy[i] * tbe_0 - 18.0 * tr_xyy_yyyy[i] * tke_0 + 4.0 * tr_xyy_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xyyy_yyy[i] * tbe_0 + 8.0 * tr_xyyy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_yyyz[i] = 2.0 * tr_x_yyyz[i] + 12.0 * tr_xy_yyz[i] - 8.0 * tr_xy_yyyyz[i] * tke_0 + 6.0 * tr_xyy_yz[i] - 10.0 * tr_xyy_yyyz[i] * tbe_0 - 14.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xyyy_yyz[i] * tbe_0 + 8.0 * tr_xyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_yyzz[i] = 2.0 * tr_x_yyzz[i] + 8.0 * tr_xy_yzz[i] - 8.0 * tr_xy_yyyzz[i] * tke_0 + 2.0 * tr_xyy_zz[i] - 10.0 * tr_xyy_yyzz[i] * tbe_0 - 10.0 * tr_xyy_yyzz[i] * tke_0 + 4.0 * tr_xyy_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyy_yzz[i] * tbe_0 + 8.0 * tr_xyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_yzzz[i] = 2.0 * tr_x_yzzz[i] + 4.0 * tr_xy_zzz[i] - 8.0 * tr_xy_yyzzz[i] * tke_0 - 10.0 * tr_xyy_yzzz[i] * tbe_0 - 6.0 * tr_xyy_yzzz[i] * tke_0 + 4.0 * tr_xyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyy_zzz[i] * tbe_0 + 8.0 * tr_xyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyy_zzzz[i] = 2.0 * tr_x_zzzz[i] - 8.0 * tr_xy_yzzzz[i] * tke_0 - 10.0 * tr_xyy_zzzz[i] * tbe_0 - 2.0 * tr_xyy_zzzz[i] * tke_0 + 4.0 * tr_xyy_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 510-525 components of targeted buffer : FG

    auto tr_0_0_yy_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 510);

    auto tr_0_0_yy_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 511);

    auto tr_0_0_yy_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 512);

    auto tr_0_0_yy_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 513);

    auto tr_0_0_yy_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 514);

    auto tr_0_0_yy_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 515);

    auto tr_0_0_yy_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 516);

    auto tr_0_0_yy_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 517);

    auto tr_0_0_yy_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 518);

    auto tr_0_0_yy_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 519);

    auto tr_0_0_yy_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 520);

    auto tr_0_0_yy_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 521);

    auto tr_0_0_yy_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 522);

    auto tr_0_0_yy_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 523);

    auto tr_0_0_yy_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 524);

    #pragma omp simd aligned(tr_0_0_yy_xyz_xxxx, tr_0_0_yy_xyz_xxxy, tr_0_0_yy_xyz_xxxz, tr_0_0_yy_xyz_xxyy, tr_0_0_yy_xyz_xxyz, tr_0_0_yy_xyz_xxzz, tr_0_0_yy_xyz_xyyy, tr_0_0_yy_xyz_xyyz, tr_0_0_yy_xyz_xyzz, tr_0_0_yy_xyz_xzzz, tr_0_0_yy_xyz_yyyy, tr_0_0_yy_xyz_yyyz, tr_0_0_yy_xyz_yyzz, tr_0_0_yy_xyz_yzzz, tr_0_0_yy_xyz_zzzz, tr_xyyyz_xxxx, tr_xyyyz_xxxy, tr_xyyyz_xxxz, tr_xyyyz_xxyy, tr_xyyyz_xxyz, tr_xyyyz_xxzz, tr_xyyyz_xyyy, tr_xyyyz_xyyz, tr_xyyyz_xyzz, tr_xyyyz_xzzz, tr_xyyyz_yyyy, tr_xyyyz_yyyz, tr_xyyyz_yyzz, tr_xyyyz_yzzz, tr_xyyyz_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxy, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_yyy, tr_xyyz_yyyyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyz_xx, tr_xyz_xxxx, tr_xyz_xxxxyy, tr_xyz_xxxy, tr_xyz_xxxyyy, tr_xyz_xxxyyz, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyyyy, tr_xyz_xxyyyz, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyyyy, tr_xyz_xyyyyz, tr_xyz_xyyyzz, tr_xyz_xyyz, tr_xyz_xyyzzz, tr_xyz_xyzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_yy, tr_xyz_yyyy, tr_xyz_yyyyyy, tr_xyz_yyyyyz, tr_xyz_yyyyzz, tr_xyz_yyyz, tr_xyz_yyyzzz, tr_xyz_yyzz, tr_xyz_yyzzzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_zz, tr_xyz_zzzz, tr_xz_xxx, tr_xz_xxxxy, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_yyy, tr_xz_yyyyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xyz_xxxx[i] = -4.0 * tr_xz_xxxxy[i] * tke_0 - 6.0 * tr_xyz_xxxx[i] * tbe_0 - 2.0 * tr_xyz_xxxx[i] * tke_0 + 4.0 * tr_xyz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xxxy[i] = 2.0 * tr_xz_xxx[i] - 4.0 * tr_xz_xxxyy[i] * tke_0 - 6.0 * tr_xyz_xxxy[i] * tbe_0 - 6.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xxx[i] * tbe_0 + 8.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xxxz[i] = -4.0 * tr_xz_xxxyz[i] * tke_0 - 6.0 * tr_xyz_xxxz[i] * tbe_0 - 2.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xxyy[i] = 4.0 * tr_xz_xxy[i] - 4.0 * tr_xz_xxyyy[i] * tke_0 + 2.0 * tr_xyz_xx[i] - 6.0 * tr_xyz_xxyy[i] * tbe_0 - 10.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xxy[i] * tbe_0 + 8.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xxyz[i] = 2.0 * tr_xz_xxz[i] - 4.0 * tr_xz_xxyyz[i] * tke_0 - 6.0 * tr_xyz_xxyz[i] * tbe_0 - 6.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xxz[i] * tbe_0 + 8.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xxzz[i] = -4.0 * tr_xz_xxyzz[i] * tke_0 - 6.0 * tr_xyz_xxzz[i] * tbe_0 - 2.0 * tr_xyz_xxzz[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xyyy[i] = 6.0 * tr_xz_xyy[i] - 4.0 * tr_xz_xyyyy[i] * tke_0 + 6.0 * tr_xyz_xy[i] - 6.0 * tr_xyz_xyyy[i] * tbe_0 - 14.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_xyy[i] * tbe_0 + 8.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xyyz[i] = 4.0 * tr_xz_xyz[i] - 4.0 * tr_xz_xyyyz[i] * tke_0 + 2.0 * tr_xyz_xz[i] - 6.0 * tr_xyz_xyyz[i] * tbe_0 - 10.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xyz[i] * tbe_0 + 8.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xyzz[i] = 2.0 * tr_xz_xzz[i] - 4.0 * tr_xz_xyyzz[i] * tke_0 - 6.0 * tr_xyz_xyzz[i] * tbe_0 - 6.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xzz[i] * tbe_0 + 8.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_xzzz[i] = -4.0 * tr_xz_xyzzz[i] * tke_0 - 6.0 * tr_xyz_xzzz[i] * tbe_0 - 2.0 * tr_xyz_xzzz[i] * tke_0 + 4.0 * tr_xyz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_yyyy[i] = 8.0 * tr_xz_yyy[i] - 4.0 * tr_xz_yyyyy[i] * tke_0 + 12.0 * tr_xyz_yy[i] - 6.0 * tr_xyz_yyyy[i] * tbe_0 - 18.0 * tr_xyz_yyyy[i] * tke_0 + 4.0 * tr_xyz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xyyz_yyy[i] * tbe_0 + 8.0 * tr_xyyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_yyyz[i] = 6.0 * tr_xz_yyz[i] - 4.0 * tr_xz_yyyyz[i] * tke_0 + 6.0 * tr_xyz_yz[i] - 6.0 * tr_xyz_yyyz[i] * tbe_0 - 14.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_yyz[i] * tbe_0 + 8.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_yyzz[i] = 4.0 * tr_xz_yzz[i] - 4.0 * tr_xz_yyyzz[i] * tke_0 + 2.0 * tr_xyz_zz[i] - 6.0 * tr_xyz_yyzz[i] * tbe_0 - 10.0 * tr_xyz_yyzz[i] * tke_0 + 4.0 * tr_xyz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_yzz[i] * tbe_0 + 8.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_yzzz[i] = 2.0 * tr_xz_zzz[i] - 4.0 * tr_xz_yyzzz[i] * tke_0 - 6.0 * tr_xyz_yzzz[i] * tbe_0 - 6.0 * tr_xyz_yzzz[i] * tke_0 + 4.0 * tr_xyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_zzz[i] * tbe_0 + 8.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xyz_zzzz[i] = -4.0 * tr_xz_yzzzz[i] * tke_0 - 6.0 * tr_xyz_zzzz[i] * tbe_0 - 2.0 * tr_xyz_zzzz[i] * tke_0 + 4.0 * tr_xyz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 525-540 components of targeted buffer : FG

    auto tr_0_0_yy_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 525);

    auto tr_0_0_yy_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 526);

    auto tr_0_0_yy_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 527);

    auto tr_0_0_yy_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 528);

    auto tr_0_0_yy_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 529);

    auto tr_0_0_yy_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 530);

    auto tr_0_0_yy_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 531);

    auto tr_0_0_yy_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 532);

    auto tr_0_0_yy_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 533);

    auto tr_0_0_yy_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 534);

    auto tr_0_0_yy_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 535);

    auto tr_0_0_yy_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 536);

    auto tr_0_0_yy_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 537);

    auto tr_0_0_yy_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 538);

    auto tr_0_0_yy_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 539);

    #pragma omp simd aligned(tr_0_0_yy_xzz_xxxx, tr_0_0_yy_xzz_xxxy, tr_0_0_yy_xzz_xxxz, tr_0_0_yy_xzz_xxyy, tr_0_0_yy_xzz_xxyz, tr_0_0_yy_xzz_xxzz, tr_0_0_yy_xzz_xyyy, tr_0_0_yy_xzz_xyyz, tr_0_0_yy_xzz_xyzz, tr_0_0_yy_xzz_xzzz, tr_0_0_yy_xzz_yyyy, tr_0_0_yy_xzz_yyyz, tr_0_0_yy_xzz_yyzz, tr_0_0_yy_xzz_yzzz, tr_0_0_yy_xzz_zzzz, tr_xyyzz_xxxx, tr_xyyzz_xxxy, tr_xyyzz_xxxz, tr_xyyzz_xxyy, tr_xyyzz_xxyz, tr_xyyzz_xxzz, tr_xyyzz_xyyy, tr_xyyzz_xyyz, tr_xyyzz_xyzz, tr_xyyzz_xzzz, tr_xyyzz_yyyy, tr_xyyzz_yyyz, tr_xyyzz_yyzz, tr_xyyzz_yzzz, tr_xyyzz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxy, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_yyy, tr_xyzz_yyyyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xzz_xx, tr_xzz_xxxx, tr_xzz_xxxxyy, tr_xzz_xxxy, tr_xzz_xxxyyy, tr_xzz_xxxyyz, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyyyy, tr_xzz_xxyyyz, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyyyy, tr_xzz_xyyyyz, tr_xzz_xyyyzz, tr_xzz_xyyz, tr_xzz_xyyzzz, tr_xzz_xyzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_yy, tr_xzz_yyyy, tr_xzz_yyyyyy, tr_xzz_yyyyyz, tr_xzz_yyyyzz, tr_xzz_yyyz, tr_xzz_yyyzzz, tr_xzz_yyzz, tr_xzz_yyzzzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_zz, tr_xzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_xzz_xxxx[i] = -2.0 * tr_xzz_xxxx[i] * tbe_0 - 2.0 * tr_xzz_xxxx[i] * tke_0 + 4.0 * tr_xzz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xxxy[i] = -2.0 * tr_xzz_xxxy[i] * tbe_0 - 6.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xxx[i] * tbe_0 + 8.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xxxz[i] = -2.0 * tr_xzz_xxxz[i] * tbe_0 - 2.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xxyy[i] = 2.0 * tr_xzz_xx[i] - 2.0 * tr_xzz_xxyy[i] * tbe_0 - 10.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xxy[i] * tbe_0 + 8.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xxyz[i] = -2.0 * tr_xzz_xxyz[i] * tbe_0 - 6.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xxz[i] * tbe_0 + 8.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xxzz[i] = -2.0 * tr_xzz_xxzz[i] * tbe_0 - 2.0 * tr_xzz_xxzz[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xyyy[i] = 6.0 * tr_xzz_xy[i] - 2.0 * tr_xzz_xyyy[i] * tbe_0 - 14.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_xyy[i] * tbe_0 + 8.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xyyz[i] = 2.0 * tr_xzz_xz[i] - 2.0 * tr_xzz_xyyz[i] * tbe_0 - 10.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xyz[i] * tbe_0 + 8.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xyzz[i] = -2.0 * tr_xzz_xyzz[i] * tbe_0 - 6.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xzz[i] * tbe_0 + 8.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_xzzz[i] = -2.0 * tr_xzz_xzzz[i] * tbe_0 - 2.0 * tr_xzz_xzzz[i] * tke_0 + 4.0 * tr_xzz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_yyyy[i] = 12.0 * tr_xzz_yy[i] - 2.0 * tr_xzz_yyyy[i] * tbe_0 - 18.0 * tr_xzz_yyyy[i] * tke_0 + 4.0 * tr_xzz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_xyzz_yyy[i] * tbe_0 + 8.0 * tr_xyzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_yyyz[i] = 6.0 * tr_xzz_yz[i] - 2.0 * tr_xzz_yyyz[i] * tbe_0 - 14.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_yyz[i] * tbe_0 + 8.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_yyzz[i] = 2.0 * tr_xzz_zz[i] - 2.0 * tr_xzz_yyzz[i] * tbe_0 - 10.0 * tr_xzz_yyzz[i] * tke_0 + 4.0 * tr_xzz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_yzz[i] * tbe_0 + 8.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_yzzz[i] = -2.0 * tr_xzz_yzzz[i] * tbe_0 - 6.0 * tr_xzz_yzzz[i] * tke_0 + 4.0 * tr_xzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_zzz[i] * tbe_0 + 8.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_xzz_zzzz[i] = -2.0 * tr_xzz_zzzz[i] * tbe_0 - 2.0 * tr_xzz_zzzz[i] * tke_0 + 4.0 * tr_xzz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 540-555 components of targeted buffer : FG

    auto tr_0_0_yy_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 540);

    auto tr_0_0_yy_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 541);

    auto tr_0_0_yy_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 542);

    auto tr_0_0_yy_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 543);

    auto tr_0_0_yy_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 544);

    auto tr_0_0_yy_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 545);

    auto tr_0_0_yy_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 546);

    auto tr_0_0_yy_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 547);

    auto tr_0_0_yy_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 548);

    auto tr_0_0_yy_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 549);

    auto tr_0_0_yy_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 550);

    auto tr_0_0_yy_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 551);

    auto tr_0_0_yy_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 552);

    auto tr_0_0_yy_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 553);

    auto tr_0_0_yy_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 554);

    #pragma omp simd aligned(tr_0_0_yy_yyy_xxxx, tr_0_0_yy_yyy_xxxy, tr_0_0_yy_yyy_xxxz, tr_0_0_yy_yyy_xxyy, tr_0_0_yy_yyy_xxyz, tr_0_0_yy_yyy_xxzz, tr_0_0_yy_yyy_xyyy, tr_0_0_yy_yyy_xyyz, tr_0_0_yy_yyy_xyzz, tr_0_0_yy_yyy_xzzz, tr_0_0_yy_yyy_yyyy, tr_0_0_yy_yyy_yyyz, tr_0_0_yy_yyy_yyzz, tr_0_0_yy_yyy_yzzz, tr_0_0_yy_yyy_zzzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, tr_yy_xxx, tr_yy_xxxxy, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_yyy, tr_yy_yyyyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yyy_xx, tr_yyy_xxxx, tr_yyy_xxxxyy, tr_yyy_xxxy, tr_yyy_xxxyyy, tr_yyy_xxxyyz, tr_yyy_xxxz, tr_yyy_xxyy, tr_yyy_xxyyyy, tr_yyy_xxyyyz, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyyyy, tr_yyy_xyyyyz, tr_yyy_xyyyzz, tr_yyy_xyyz, tr_yyy_xyyzzz, tr_yyy_xyzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_yy, tr_yyy_yyyy, tr_yyy_yyyyyy, tr_yyy_yyyyyz, tr_yyy_yyyyzz, tr_yyy_yyyz, tr_yyy_yyyzzz, tr_yyy_yyzz, tr_yyy_yyzzzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_zz, tr_yyy_zzzz, tr_yyyy_xxx, tr_yyyy_xxxxy, tr_yyyy_xxxyy, tr_yyyy_xxxyz, tr_yyyy_xxy, tr_yyyy_xxyyy, tr_yyyy_xxyyz, tr_yyyy_xxyzz, tr_yyyy_xxz, tr_yyyy_xyy, tr_yyyy_xyyyy, tr_yyyy_xyyyz, tr_yyyy_xyyzz, tr_yyyy_xyz, tr_yyyy_xyzzz, tr_yyyy_xzz, tr_yyyy_yyy, tr_yyyy_yyyyy, tr_yyyy_yyyyz, tr_yyyy_yyyzz, tr_yyyy_yyz, tr_yyyy_yyzzz, tr_yyyy_yzz, tr_yyyy_yzzzz, tr_yyyy_zzz, tr_yyyyy_xxxx, tr_yyyyy_xxxy, tr_yyyyy_xxxz, tr_yyyyy_xxyy, tr_yyyyy_xxyz, tr_yyyyy_xxzz, tr_yyyyy_xyyy, tr_yyyyy_xyyz, tr_yyyyy_xyzz, tr_yyyyy_xzzz, tr_yyyyy_yyyy, tr_yyyyy_yyyz, tr_yyyyy_yyzz, tr_yyyyy_yzzz, tr_yyyyy_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_yyy_xxxx[i] = 6.0 * tr_y_xxxx[i] - 12.0 * tr_yy_xxxxy[i] * tke_0 - 14.0 * tr_yyy_xxxx[i] * tbe_0 - 2.0 * tr_yyy_xxxx[i] * tke_0 + 4.0 * tr_yyy_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_yyyy_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xxxy[i] = 6.0 * tr_y_xxxy[i] + 6.0 * tr_yy_xxx[i] - 12.0 * tr_yy_xxxyy[i] * tke_0 - 14.0 * tr_yyy_xxxy[i] * tbe_0 - 6.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xxx[i] * tbe_0 + 8.0 * tr_yyyy_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xxxz[i] = 6.0 * tr_y_xxxz[i] - 12.0 * tr_yy_xxxyz[i] * tke_0 - 14.0 * tr_yyy_xxxz[i] * tbe_0 - 2.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_yyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xxyy[i] = 6.0 * tr_y_xxyy[i] + 12.0 * tr_yy_xxy[i] - 12.0 * tr_yy_xxyyy[i] * tke_0 + 2.0 * tr_yyy_xx[i] - 14.0 * tr_yyy_xxyy[i] * tbe_0 - 10.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_yyyy_xxy[i] * tbe_0 + 8.0 * tr_yyyy_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xxyz[i] = 6.0 * tr_y_xxyz[i] + 6.0 * tr_yy_xxz[i] - 12.0 * tr_yy_xxyyz[i] * tke_0 - 14.0 * tr_yyy_xxyz[i] * tbe_0 - 6.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xxz[i] * tbe_0 + 8.0 * tr_yyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xxzz[i] = 6.0 * tr_y_xxzz[i] - 12.0 * tr_yy_xxyzz[i] * tke_0 - 14.0 * tr_yyy_xxzz[i] * tbe_0 - 2.0 * tr_yyy_xxzz[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xyyy[i] = 6.0 * tr_y_xyyy[i] + 18.0 * tr_yy_xyy[i] - 12.0 * tr_yy_xyyyy[i] * tke_0 + 6.0 * tr_yyy_xy[i] - 14.0 * tr_yyy_xyyy[i] * tbe_0 - 14.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_yyyy_xyy[i] * tbe_0 + 8.0 * tr_yyyy_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xyyz[i] = 6.0 * tr_y_xyyz[i] + 12.0 * tr_yy_xyz[i] - 12.0 * tr_yy_xyyyz[i] * tke_0 + 2.0 * tr_yyy_xz[i] - 14.0 * tr_yyy_xyyz[i] * tbe_0 - 10.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yyyy_xyz[i] * tbe_0 + 8.0 * tr_yyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xyzz[i] = 6.0 * tr_y_xyzz[i] + 6.0 * tr_yy_xzz[i] - 12.0 * tr_yy_xyyzz[i] * tke_0 - 14.0 * tr_yyy_xyzz[i] * tbe_0 - 6.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_xzz[i] * tbe_0 + 8.0 * tr_yyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_xzzz[i] = 6.0 * tr_y_xzzz[i] - 12.0 * tr_yy_xyzzz[i] * tke_0 - 14.0 * tr_yyy_xzzz[i] * tbe_0 - 2.0 * tr_yyy_xzzz[i] * tke_0 + 4.0 * tr_yyy_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_yyyy[i] = 6.0 * tr_y_yyyy[i] + 24.0 * tr_yy_yyy[i] - 12.0 * tr_yy_yyyyy[i] * tke_0 + 12.0 * tr_yyy_yy[i] - 14.0 * tr_yyy_yyyy[i] * tbe_0 - 18.0 * tr_yyy_yyyy[i] * tke_0 + 4.0 * tr_yyy_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_yyyy_yyy[i] * tbe_0 + 8.0 * tr_yyyy_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_yyyz[i] = 6.0 * tr_y_yyyz[i] + 18.0 * tr_yy_yyz[i] - 12.0 * tr_yy_yyyyz[i] * tke_0 + 6.0 * tr_yyy_yz[i] - 14.0 * tr_yyy_yyyz[i] * tbe_0 - 14.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_yyyy_yyz[i] * tbe_0 + 8.0 * tr_yyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_yyzz[i] = 6.0 * tr_y_yyzz[i] + 12.0 * tr_yy_yzz[i] - 12.0 * tr_yy_yyyzz[i] * tke_0 + 2.0 * tr_yyy_zz[i] - 14.0 * tr_yyy_yyzz[i] * tbe_0 - 10.0 * tr_yyy_yyzz[i] * tke_0 + 4.0 * tr_yyy_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_yyyy_yzz[i] * tbe_0 + 8.0 * tr_yyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_yzzz[i] = 6.0 * tr_y_yzzz[i] + 6.0 * tr_yy_zzz[i] - 12.0 * tr_yy_yyzzz[i] * tke_0 - 14.0 * tr_yyy_yzzz[i] * tbe_0 - 6.0 * tr_yyy_yzzz[i] * tke_0 + 4.0 * tr_yyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyy_zzz[i] * tbe_0 + 8.0 * tr_yyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyy_zzzz[i] = 6.0 * tr_y_zzzz[i] - 12.0 * tr_yy_yzzzz[i] * tke_0 - 14.0 * tr_yyy_zzzz[i] * tbe_0 - 2.0 * tr_yyy_zzzz[i] * tke_0 + 4.0 * tr_yyy_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyy_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 555-570 components of targeted buffer : FG

    auto tr_0_0_yy_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 555);

    auto tr_0_0_yy_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 556);

    auto tr_0_0_yy_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 557);

    auto tr_0_0_yy_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 558);

    auto tr_0_0_yy_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 559);

    auto tr_0_0_yy_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 560);

    auto tr_0_0_yy_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 561);

    auto tr_0_0_yy_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 562);

    auto tr_0_0_yy_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 563);

    auto tr_0_0_yy_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 564);

    auto tr_0_0_yy_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 565);

    auto tr_0_0_yy_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 566);

    auto tr_0_0_yy_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 567);

    auto tr_0_0_yy_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 568);

    auto tr_0_0_yy_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 569);

    #pragma omp simd aligned(tr_0_0_yy_yyz_xxxx, tr_0_0_yy_yyz_xxxy, tr_0_0_yy_yyz_xxxz, tr_0_0_yy_yyz_xxyy, tr_0_0_yy_yyz_xxyz, tr_0_0_yy_yyz_xxzz, tr_0_0_yy_yyz_xyyy, tr_0_0_yy_yyz_xyyz, tr_0_0_yy_yyz_xyzz, tr_0_0_yy_yyz_xzzz, tr_0_0_yy_yyz_yyyy, tr_0_0_yy_yyz_yyyz, tr_0_0_yy_yyz_yyzz, tr_0_0_yy_yyz_yzzz, tr_0_0_yy_yyz_zzzz, tr_yyyyz_xxxx, tr_yyyyz_xxxy, tr_yyyyz_xxxz, tr_yyyyz_xxyy, tr_yyyyz_xxyz, tr_yyyyz_xxzz, tr_yyyyz_xyyy, tr_yyyyz_xyyz, tr_yyyyz_xyzz, tr_yyyyz_xzzz, tr_yyyyz_yyyy, tr_yyyyz_yyyz, tr_yyyyz_yyzz, tr_yyyyz_yzzz, tr_yyyyz_zzzz, tr_yyyz_xxx, tr_yyyz_xxxxy, tr_yyyz_xxxyy, tr_yyyz_xxxyz, tr_yyyz_xxy, tr_yyyz_xxyyy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xyy, tr_yyyz_xyyyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_yyy, tr_yyyz_yyyyy, tr_yyyz_yyyyz, tr_yyyz_yyyzz, tr_yyyz_yyz, tr_yyyz_yyzzz, tr_yyyz_yzz, tr_yyyz_yzzzz, tr_yyyz_zzz, tr_yyz_xx, tr_yyz_xxxx, tr_yyz_xxxxyy, tr_yyz_xxxy, tr_yyz_xxxyyy, tr_yyz_xxxyyz, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyyyy, tr_yyz_xxyyyz, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyyyy, tr_yyz_xyyyyz, tr_yyz_xyyyzz, tr_yyz_xyyz, tr_yyz_xyyzzz, tr_yyz_xyzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_yy, tr_yyz_yyyy, tr_yyz_yyyyyy, tr_yyz_yyyyyz, tr_yyz_yyyyzz, tr_yyz_yyyz, tr_yyz_yyyzzz, tr_yyz_yyzz, tr_yyz_yyzzzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_zz, tr_yyz_zzzz, tr_yz_xxx, tr_yz_xxxxy, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_yyy, tr_yz_yyyyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_yyz_xxxx[i] = 2.0 * tr_z_xxxx[i] - 8.0 * tr_yz_xxxxy[i] * tke_0 - 10.0 * tr_yyz_xxxx[i] * tbe_0 - 2.0 * tr_yyz_xxxx[i] * tke_0 + 4.0 * tr_yyz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xxxy[i] = 2.0 * tr_z_xxxy[i] + 4.0 * tr_yz_xxx[i] - 8.0 * tr_yz_xxxyy[i] * tke_0 - 10.0 * tr_yyz_xxxy[i] * tbe_0 - 6.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xxx[i] * tbe_0 + 8.0 * tr_yyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xxxz[i] = 2.0 * tr_z_xxxz[i] - 8.0 * tr_yz_xxxyz[i] * tke_0 - 10.0 * tr_yyz_xxxz[i] * tbe_0 - 2.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xxyy[i] = 2.0 * tr_z_xxyy[i] + 8.0 * tr_yz_xxy[i] - 8.0 * tr_yz_xxyyy[i] * tke_0 + 2.0 * tr_yyz_xx[i] - 10.0 * tr_yyz_xxyy[i] * tbe_0 - 10.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xxy[i] * tbe_0 + 8.0 * tr_yyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xxyz[i] = 2.0 * tr_z_xxyz[i] + 4.0 * tr_yz_xxz[i] - 8.0 * tr_yz_xxyyz[i] * tke_0 - 10.0 * tr_yyz_xxyz[i] * tbe_0 - 6.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xxz[i] * tbe_0 + 8.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xxzz[i] = 2.0 * tr_z_xxzz[i] - 8.0 * tr_yz_xxyzz[i] * tke_0 - 10.0 * tr_yyz_xxzz[i] * tbe_0 - 2.0 * tr_yyz_xxzz[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xyyy[i] = 2.0 * tr_z_xyyy[i] + 12.0 * tr_yz_xyy[i] - 8.0 * tr_yz_xyyyy[i] * tke_0 + 6.0 * tr_yyz_xy[i] - 10.0 * tr_yyz_xyyy[i] * tbe_0 - 14.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_yyyz_xyy[i] * tbe_0 + 8.0 * tr_yyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xyyz[i] = 2.0 * tr_z_xyyz[i] + 8.0 * tr_yz_xyz[i] - 8.0 * tr_yz_xyyyz[i] * tke_0 + 2.0 * tr_yyz_xz[i] - 10.0 * tr_yyz_xyyz[i] * tbe_0 - 10.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xyz[i] * tbe_0 + 8.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xyzz[i] = 2.0 * tr_z_xyzz[i] + 4.0 * tr_yz_xzz[i] - 8.0 * tr_yz_xyyzz[i] * tke_0 - 10.0 * tr_yyz_xyzz[i] * tbe_0 - 6.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xzz[i] * tbe_0 + 8.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_xzzz[i] = 2.0 * tr_z_xzzz[i] - 8.0 * tr_yz_xyzzz[i] * tke_0 - 10.0 * tr_yyz_xzzz[i] * tbe_0 - 2.0 * tr_yyz_xzzz[i] * tke_0 + 4.0 * tr_yyz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_yyyy[i] = 2.0 * tr_z_yyyy[i] + 16.0 * tr_yz_yyy[i] - 8.0 * tr_yz_yyyyy[i] * tke_0 + 12.0 * tr_yyz_yy[i] - 10.0 * tr_yyz_yyyy[i] * tbe_0 - 18.0 * tr_yyz_yyyy[i] * tke_0 + 4.0 * tr_yyz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_yyyz_yyy[i] * tbe_0 + 8.0 * tr_yyyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_yyyz[i] = 2.0 * tr_z_yyyz[i] + 12.0 * tr_yz_yyz[i] - 8.0 * tr_yz_yyyyz[i] * tke_0 + 6.0 * tr_yyz_yz[i] - 10.0 * tr_yyz_yyyz[i] * tbe_0 - 14.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_yyyz_yyz[i] * tbe_0 + 8.0 * tr_yyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_yyzz[i] = 2.0 * tr_z_yyzz[i] + 8.0 * tr_yz_yzz[i] - 8.0 * tr_yz_yyyzz[i] * tke_0 + 2.0 * tr_yyz_zz[i] - 10.0 * tr_yyz_yyzz[i] * tbe_0 - 10.0 * tr_yyz_yyzz[i] * tke_0 + 4.0 * tr_yyz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_yzz[i] * tbe_0 + 8.0 * tr_yyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_yzzz[i] = 2.0 * tr_z_yzzz[i] + 4.0 * tr_yz_zzz[i] - 8.0 * tr_yz_yyzzz[i] * tke_0 - 10.0 * tr_yyz_yzzz[i] * tbe_0 - 6.0 * tr_yyz_yzzz[i] * tke_0 + 4.0 * tr_yyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_zzz[i] * tbe_0 + 8.0 * tr_yyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yyz_zzzz[i] = 2.0 * tr_z_zzzz[i] - 8.0 * tr_yz_yzzzz[i] * tke_0 - 10.0 * tr_yyz_zzzz[i] * tbe_0 - 2.0 * tr_yyz_zzzz[i] * tke_0 + 4.0 * tr_yyz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 570-585 components of targeted buffer : FG

    auto tr_0_0_yy_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 570);

    auto tr_0_0_yy_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 571);

    auto tr_0_0_yy_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 572);

    auto tr_0_0_yy_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 573);

    auto tr_0_0_yy_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 574);

    auto tr_0_0_yy_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 575);

    auto tr_0_0_yy_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 576);

    auto tr_0_0_yy_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 577);

    auto tr_0_0_yy_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 578);

    auto tr_0_0_yy_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 579);

    auto tr_0_0_yy_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 580);

    auto tr_0_0_yy_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 581);

    auto tr_0_0_yy_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 582);

    auto tr_0_0_yy_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 583);

    auto tr_0_0_yy_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 584);

    #pragma omp simd aligned(tr_0_0_yy_yzz_xxxx, tr_0_0_yy_yzz_xxxy, tr_0_0_yy_yzz_xxxz, tr_0_0_yy_yzz_xxyy, tr_0_0_yy_yzz_xxyz, tr_0_0_yy_yzz_xxzz, tr_0_0_yy_yzz_xyyy, tr_0_0_yy_yzz_xyyz, tr_0_0_yy_yzz_xyzz, tr_0_0_yy_yzz_xzzz, tr_0_0_yy_yzz_yyyy, tr_0_0_yy_yzz_yyyz, tr_0_0_yy_yzz_yyzz, tr_0_0_yy_yzz_yzzz, tr_0_0_yy_yzz_zzzz, tr_yyyzz_xxxx, tr_yyyzz_xxxy, tr_yyyzz_xxxz, tr_yyyzz_xxyy, tr_yyyzz_xxyz, tr_yyyzz_xxzz, tr_yyyzz_xyyy, tr_yyyzz_xyyz, tr_yyyzz_xyzz, tr_yyyzz_xzzz, tr_yyyzz_yyyy, tr_yyyzz_yyyz, tr_yyyzz_yyzz, tr_yyyzz_yzzz, tr_yyyzz_zzzz, tr_yyzz_xxx, tr_yyzz_xxxxy, tr_yyzz_xxxyy, tr_yyzz_xxxyz, tr_yyzz_xxy, tr_yyzz_xxyyy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xyy, tr_yyzz_xyyyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_yyy, tr_yyzz_yyyyy, tr_yyzz_yyyyz, tr_yyzz_yyyzz, tr_yyzz_yyz, tr_yyzz_yyzzz, tr_yyzz_yzz, tr_yyzz_yzzzz, tr_yyzz_zzz, tr_yzz_xx, tr_yzz_xxxx, tr_yzz_xxxxyy, tr_yzz_xxxy, tr_yzz_xxxyyy, tr_yzz_xxxyyz, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyyyy, tr_yzz_xxyyyz, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyyyy, tr_yzz_xyyyyz, tr_yzz_xyyyzz, tr_yzz_xyyz, tr_yzz_xyyzzz, tr_yzz_xyzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_yy, tr_yzz_yyyy, tr_yzz_yyyyyy, tr_yzz_yyyyyz, tr_yzz_yyyyzz, tr_yzz_yyyz, tr_yzz_yyyzzz, tr_yzz_yyzz, tr_yzz_yyzzzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_zz, tr_yzz_zzzz, tr_zz_xxx, tr_zz_xxxxy, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_yyy, tr_zz_yyyyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_yzz_xxxx[i] = -4.0 * tr_zz_xxxxy[i] * tke_0 - 6.0 * tr_yzz_xxxx[i] * tbe_0 - 2.0 * tr_yzz_xxxx[i] * tke_0 + 4.0 * tr_yzz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xxxy[i] = 2.0 * tr_zz_xxx[i] - 4.0 * tr_zz_xxxyy[i] * tke_0 - 6.0 * tr_yzz_xxxy[i] * tbe_0 - 6.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xxx[i] * tbe_0 + 8.0 * tr_yyzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xxxz[i] = -4.0 * tr_zz_xxxyz[i] * tke_0 - 6.0 * tr_yzz_xxxz[i] * tbe_0 - 2.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xxyy[i] = 4.0 * tr_zz_xxy[i] - 4.0 * tr_zz_xxyyy[i] * tke_0 + 2.0 * tr_yzz_xx[i] - 6.0 * tr_yzz_xxyy[i] * tbe_0 - 10.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xxy[i] * tbe_0 + 8.0 * tr_yyzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xxyz[i] = 2.0 * tr_zz_xxz[i] - 4.0 * tr_zz_xxyyz[i] * tke_0 - 6.0 * tr_yzz_xxyz[i] * tbe_0 - 6.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xxz[i] * tbe_0 + 8.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xxzz[i] = -4.0 * tr_zz_xxyzz[i] * tke_0 - 6.0 * tr_yzz_xxzz[i] * tbe_0 - 2.0 * tr_yzz_xxzz[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xyyy[i] = 6.0 * tr_zz_xyy[i] - 4.0 * tr_zz_xyyyy[i] * tke_0 + 6.0 * tr_yzz_xy[i] - 6.0 * tr_yzz_xyyy[i] * tbe_0 - 14.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_yyzz_xyy[i] * tbe_0 + 8.0 * tr_yyzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xyyz[i] = 4.0 * tr_zz_xyz[i] - 4.0 * tr_zz_xyyyz[i] * tke_0 + 2.0 * tr_yzz_xz[i] - 6.0 * tr_yzz_xyyz[i] * tbe_0 - 10.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xyz[i] * tbe_0 + 8.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xyzz[i] = 2.0 * tr_zz_xzz[i] - 4.0 * tr_zz_xyyzz[i] * tke_0 - 6.0 * tr_yzz_xyzz[i] * tbe_0 - 6.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xzz[i] * tbe_0 + 8.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_xzzz[i] = -4.0 * tr_zz_xyzzz[i] * tke_0 - 6.0 * tr_yzz_xzzz[i] * tbe_0 - 2.0 * tr_yzz_xzzz[i] * tke_0 + 4.0 * tr_yzz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_yyyy[i] = 8.0 * tr_zz_yyy[i] - 4.0 * tr_zz_yyyyy[i] * tke_0 + 12.0 * tr_yzz_yy[i] - 6.0 * tr_yzz_yyyy[i] * tbe_0 - 18.0 * tr_yzz_yyyy[i] * tke_0 + 4.0 * tr_yzz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_yyzz_yyy[i] * tbe_0 + 8.0 * tr_yyzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_yyyz[i] = 6.0 * tr_zz_yyz[i] - 4.0 * tr_zz_yyyyz[i] * tke_0 + 6.0 * tr_yzz_yz[i] - 6.0 * tr_yzz_yyyz[i] * tbe_0 - 14.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_yyzz_yyz[i] * tbe_0 + 8.0 * tr_yyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_yyzz[i] = 4.0 * tr_zz_yzz[i] - 4.0 * tr_zz_yyyzz[i] * tke_0 + 2.0 * tr_yzz_zz[i] - 6.0 * tr_yzz_yyzz[i] * tbe_0 - 10.0 * tr_yzz_yyzz[i] * tke_0 + 4.0 * tr_yzz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_yzz[i] * tbe_0 + 8.0 * tr_yyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_yzzz[i] = 2.0 * tr_zz_zzz[i] - 4.0 * tr_zz_yyzzz[i] * tke_0 - 6.0 * tr_yzz_yzzz[i] * tbe_0 - 6.0 * tr_yzz_yzzz[i] * tke_0 + 4.0 * tr_yzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_zzz[i] * tbe_0 + 8.0 * tr_yyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_yzz_zzzz[i] = -4.0 * tr_zz_yzzzz[i] * tke_0 - 6.0 * tr_yzz_zzzz[i] * tbe_0 - 2.0 * tr_yzz_zzzz[i] * tke_0 + 4.0 * tr_yzz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 585-600 components of targeted buffer : FG

    auto tr_0_0_yy_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 585);

    auto tr_0_0_yy_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 586);

    auto tr_0_0_yy_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 587);

    auto tr_0_0_yy_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 588);

    auto tr_0_0_yy_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 589);

    auto tr_0_0_yy_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 590);

    auto tr_0_0_yy_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 591);

    auto tr_0_0_yy_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 592);

    auto tr_0_0_yy_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 593);

    auto tr_0_0_yy_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 594);

    auto tr_0_0_yy_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 595);

    auto tr_0_0_yy_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 596);

    auto tr_0_0_yy_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 597);

    auto tr_0_0_yy_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 598);

    auto tr_0_0_yy_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 599);

    #pragma omp simd aligned(tr_0_0_yy_zzz_xxxx, tr_0_0_yy_zzz_xxxy, tr_0_0_yy_zzz_xxxz, tr_0_0_yy_zzz_xxyy, tr_0_0_yy_zzz_xxyz, tr_0_0_yy_zzz_xxzz, tr_0_0_yy_zzz_xyyy, tr_0_0_yy_zzz_xyyz, tr_0_0_yy_zzz_xyzz, tr_0_0_yy_zzz_xzzz, tr_0_0_yy_zzz_yyyy, tr_0_0_yy_zzz_yyyz, tr_0_0_yy_zzz_yyzz, tr_0_0_yy_zzz_yzzz, tr_0_0_yy_zzz_zzzz, tr_yyzzz_xxxx, tr_yyzzz_xxxy, tr_yyzzz_xxxz, tr_yyzzz_xxyy, tr_yyzzz_xxyz, tr_yyzzz_xxzz, tr_yyzzz_xyyy, tr_yyzzz_xyyz, tr_yyzzz_xyzz, tr_yyzzz_xzzz, tr_yyzzz_yyyy, tr_yyzzz_yyyz, tr_yyzzz_yyzz, tr_yyzzz_yzzz, tr_yyzzz_zzzz, tr_yzzz_xxx, tr_yzzz_xxxxy, tr_yzzz_xxxyy, tr_yzzz_xxxyz, tr_yzzz_xxy, tr_yzzz_xxyyy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xyy, tr_yzzz_xyyyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_yyy, tr_yzzz_yyyyy, tr_yzzz_yyyyz, tr_yzzz_yyyzz, tr_yzzz_yyz, tr_yzzz_yyzzz, tr_yzzz_yzz, tr_yzzz_yzzzz, tr_yzzz_zzz, tr_zzz_xx, tr_zzz_xxxx, tr_zzz_xxxxyy, tr_zzz_xxxy, tr_zzz_xxxyyy, tr_zzz_xxxyyz, tr_zzz_xxxz, tr_zzz_xxyy, tr_zzz_xxyyyy, tr_zzz_xxyyyz, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyyyy, tr_zzz_xyyyyz, tr_zzz_xyyyzz, tr_zzz_xyyz, tr_zzz_xyyzzz, tr_zzz_xyzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_yy, tr_zzz_yyyy, tr_zzz_yyyyyy, tr_zzz_yyyyyz, tr_zzz_yyyyzz, tr_zzz_yyyz, tr_zzz_yyyzzz, tr_zzz_yyzz, tr_zzz_yyzzzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_zz, tr_zzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yy_zzz_xxxx[i] = -2.0 * tr_zzz_xxxx[i] * tbe_0 - 2.0 * tr_zzz_xxxx[i] * tke_0 + 4.0 * tr_zzz_xxxxyy[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xxxy[i] = -2.0 * tr_zzz_xxxy[i] * tbe_0 - 6.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxyyy[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xxx[i] * tbe_0 + 8.0 * tr_yzzz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xxxz[i] = -2.0 * tr_zzz_xxxz[i] * tbe_0 - 2.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxyyz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xxyy[i] = 2.0 * tr_zzz_xx[i] - 2.0 * tr_zzz_xxyy[i] * tbe_0 - 10.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxyyyy[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xxy[i] * tbe_0 + 8.0 * tr_yzzz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xxyz[i] = -2.0 * tr_zzz_xxyz[i] * tbe_0 - 6.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xxz[i] * tbe_0 + 8.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xxzz[i] = -2.0 * tr_zzz_xxzz[i] * tbe_0 - 2.0 * tr_zzz_xxzz[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xyyy[i] = 6.0 * tr_zzz_xy[i] - 2.0 * tr_zzz_xyyy[i] * tbe_0 - 14.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyyy[i] * tke_0 * tke_0 - 12.0 * tr_yzzz_xyy[i] * tbe_0 + 8.0 * tr_yzzz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xyyz[i] = 2.0 * tr_zzz_xz[i] - 2.0 * tr_zzz_xyyz[i] * tbe_0 - 10.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xyz[i] * tbe_0 + 8.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xyzz[i] = -2.0 * tr_zzz_xyzz[i] * tbe_0 - 6.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xzz[i] * tbe_0 + 8.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_xzzz[i] = -2.0 * tr_zzz_xzzz[i] * tbe_0 - 2.0 * tr_zzz_xzzz[i] * tke_0 + 4.0 * tr_zzz_xyyzzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_yyyy[i] = 12.0 * tr_zzz_yy[i] - 2.0 * tr_zzz_yyyy[i] * tbe_0 - 18.0 * tr_zzz_yyyy[i] * tke_0 + 4.0 * tr_zzz_yyyyyy[i] * tke_0 * tke_0 - 16.0 * tr_yzzz_yyy[i] * tbe_0 + 8.0 * tr_yzzz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_yyyz[i] = 6.0 * tr_zzz_yz[i] - 2.0 * tr_zzz_yyyz[i] * tbe_0 - 14.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_yyyyyz[i] * tke_0 * tke_0 - 12.0 * tr_yzzz_yyz[i] * tbe_0 + 8.0 * tr_yzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_yyzz[i] = 2.0 * tr_zzz_zz[i] - 2.0 * tr_zzz_yyzz[i] * tbe_0 - 10.0 * tr_zzz_yyzz[i] * tke_0 + 4.0 * tr_zzz_yyyyzz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_yzz[i] * tbe_0 + 8.0 * tr_yzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_yzzz[i] = -2.0 * tr_zzz_yzzz[i] * tbe_0 - 6.0 * tr_zzz_yzzz[i] * tke_0 + 4.0 * tr_zzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_zzz[i] * tbe_0 + 8.0 * tr_yzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yy_zzz_zzzz[i] = -2.0 * tr_zzz_zzzz[i] * tbe_0 - 2.0 * tr_zzz_zzzz[i] * tke_0 + 4.0 * tr_zzz_yyzzzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 600-615 components of targeted buffer : FG

    auto tr_0_0_yz_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg + 600);

    auto tr_0_0_yz_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 601);

    auto tr_0_0_yz_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 602);

    auto tr_0_0_yz_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 603);

    auto tr_0_0_yz_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 604);

    auto tr_0_0_yz_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 605);

    auto tr_0_0_yz_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 606);

    auto tr_0_0_yz_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 607);

    auto tr_0_0_yz_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 608);

    auto tr_0_0_yz_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 609);

    auto tr_0_0_yz_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 610);

    auto tr_0_0_yz_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 611);

    auto tr_0_0_yz_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 612);

    auto tr_0_0_yz_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 613);

    auto tr_0_0_yz_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 614);

    #pragma omp simd aligned(tr_0_0_yz_xxx_xxxx, tr_0_0_yz_xxx_xxxy, tr_0_0_yz_xxx_xxxz, tr_0_0_yz_xxx_xxyy, tr_0_0_yz_xxx_xxyz, tr_0_0_yz_xxx_xxzz, tr_0_0_yz_xxx_xyyy, tr_0_0_yz_xxx_xyyz, tr_0_0_yz_xxx_xyzz, tr_0_0_yz_xxx_xzzz, tr_0_0_yz_xxx_yyyy, tr_0_0_yz_xxx_yyyz, tr_0_0_yz_xxx_yyzz, tr_0_0_yz_xxx_yzzz, tr_0_0_yz_xxx_zzzz, tr_xxx_xx, tr_xxx_xxxxyz, tr_xxx_xxxy, tr_xxx_xxxyyz, tr_xxx_xxxyzz, tr_xxx_xxxz, tr_xxx_xxyy, tr_xxx_xxyyyz, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxyzzz, tr_xxx_xxzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyyyz, tr_xxx_xyyyzz, tr_xxx_xyyz, tr_xxx_xyyzzz, tr_xxx_xyzz, tr_xxx_xyzzzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_yy, tr_xxx_yyyy, tr_xxx_yyyyyz, tr_xxx_yyyyzz, tr_xxx_yyyz, tr_xxx_yyyzzz, tr_xxx_yyzz, tr_xxx_yyzzzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_yzzzzz, tr_xxx_zz, tr_xxx_zzzz, tr_xxxy_xxx, tr_xxxy_xxxxz, tr_xxxy_xxxyz, tr_xxxy_xxxzz, tr_xxxy_xxy, tr_xxxy_xxyyz, tr_xxxy_xxyzz, tr_xxxy_xxz, tr_xxxy_xxzzz, tr_xxxy_xyy, tr_xxxy_xyyyz, tr_xxxy_xyyzz, tr_xxxy_xyz, tr_xxxy_xyzzz, tr_xxxy_xzz, tr_xxxy_xzzzz, tr_xxxy_yyy, tr_xxxy_yyyyz, tr_xxxy_yyyzz, tr_xxxy_yyz, tr_xxxy_yyzzz, tr_xxxy_yzz, tr_xxxy_yzzzz, tr_xxxy_zzz, tr_xxxy_zzzzz, tr_xxxyz_xxxx, tr_xxxyz_xxxy, tr_xxxyz_xxxz, tr_xxxyz_xxyy, tr_xxxyz_xxyz, tr_xxxyz_xxzz, tr_xxxyz_xyyy, tr_xxxyz_xyyz, tr_xxxyz_xyzz, tr_xxxyz_xzzz, tr_xxxyz_yyyy, tr_xxxyz_yyyz, tr_xxxyz_yyzz, tr_xxxyz_yzzz, tr_xxxyz_zzzz, tr_xxxz_xxx, tr_xxxz_xxxxy, tr_xxxz_xxxyy, tr_xxxz_xxxyz, tr_xxxz_xxy, tr_xxxz_xxyyy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xyy, tr_xxxz_xyyyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_yyy, tr_xxxz_yyyyy, tr_xxxz_yyyyz, tr_xxxz_yyyzz, tr_xxxz_yyz, tr_xxxz_yyzzz, tr_xxxz_yzz, tr_xxxz_yzzzz, tr_xxxz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xxx_xxxx[i] = 4.0 * tr_xxx_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xxxy[i] = -2.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_xxx[i] * tbe_0 + 4.0 * tr_xxxz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xxxz[i] = -2.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xxx[i] * tbe_0 + 4.0 * tr_xxxy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xxyy[i] = -4.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xxy[i] * tbe_0 + 4.0 * tr_xxxz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xxyz[i] = tr_xxx_xx[i] - 2.0 * tr_xxx_xxzz[i] * tke_0 - 2.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_xxz[i] * tbe_0 + 4.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xxy[i] * tbe_0 + 4.0 * tr_xxxy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xxzz[i] = -4.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_xxz[i] * tbe_0 + 4.0 * tr_xxxy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xyyy[i] = -6.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xxxz_xyy[i] * tbe_0 + 4.0 * tr_xxxz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xyyz[i] = 2.0 * tr_xxx_xy[i] - 4.0 * tr_xxx_xyzz[i] * tke_0 - 2.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xyz[i] * tbe_0 + 4.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_xyy[i] * tbe_0 + 4.0 * tr_xxxy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xyzz[i] = 2.0 * tr_xxx_xz[i] - 2.0 * tr_xxx_xzzz[i] * tke_0 - 4.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_xzz[i] * tbe_0 + 4.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_xyz[i] * tbe_0 + 4.0 * tr_xxxy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_xzzz[i] = -6.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxy_xzz[i] * tbe_0 + 4.0 * tr_xxxy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_yyyy[i] = -8.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_yyy[i] * tbe_0 + 4.0 * tr_xxxz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxxy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_yyyz[i] = 3.0 * tr_xxx_yy[i] - 6.0 * tr_xxx_yyzz[i] * tke_0 - 2.0 * tr_xxx_yyyy[i] * tke_0 + 4.0 * tr_xxx_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xxxz_yyz[i] * tbe_0 + 4.0 * tr_xxxz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxxy_yyy[i] * tbe_0 + 4.0 * tr_xxxy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_yyzz[i] = 4.0 * tr_xxx_yz[i] - 4.0 * tr_xxx_yzzz[i] * tke_0 - 4.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_yzz[i] * tbe_0 + 4.0 * tr_xxxz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxxy_yyz[i] * tbe_0 + 4.0 * tr_xxxy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_yzzz[i] = 3.0 * tr_xxx_zz[i] - 2.0 * tr_xxx_zzzz[i] * tke_0 - 6.0 * tr_xxx_yyzz[i] * tke_0 + 4.0 * tr_xxx_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxxz_zzz[i] * tbe_0 + 4.0 * tr_xxxz_yyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxxy_yzz[i] * tbe_0 + 4.0 * tr_xxxy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxx_zzzz[i] = -8.0 * tr_xxx_yzzz[i] * tke_0 + 4.0 * tr_xxx_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxxz_yzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xxxy_zzz[i] * tbe_0 + 4.0 * tr_xxxy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 615-630 components of targeted buffer : FG

    auto tr_0_0_yz_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 615);

    auto tr_0_0_yz_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 616);

    auto tr_0_0_yz_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 617);

    auto tr_0_0_yz_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 618);

    auto tr_0_0_yz_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 619);

    auto tr_0_0_yz_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 620);

    auto tr_0_0_yz_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 621);

    auto tr_0_0_yz_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 622);

    auto tr_0_0_yz_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 623);

    auto tr_0_0_yz_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 624);

    auto tr_0_0_yz_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 625);

    auto tr_0_0_yz_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 626);

    auto tr_0_0_yz_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 627);

    auto tr_0_0_yz_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 628);

    auto tr_0_0_yz_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 629);

    #pragma omp simd aligned(tr_0_0_yz_xxy_xxxx, tr_0_0_yz_xxy_xxxy, tr_0_0_yz_xxy_xxxz, tr_0_0_yz_xxy_xxyy, tr_0_0_yz_xxy_xxyz, tr_0_0_yz_xxy_xxzz, tr_0_0_yz_xxy_xyyy, tr_0_0_yz_xxy_xyyz, tr_0_0_yz_xxy_xyzz, tr_0_0_yz_xxy_xzzz, tr_0_0_yz_xxy_yyyy, tr_0_0_yz_xxy_yyyz, tr_0_0_yz_xxy_yyzz, tr_0_0_yz_xxy_yzzz, tr_0_0_yz_xxy_zzzz, tr_xx_xxx, tr_xx_xxxxz, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xx_zzzzz, tr_xxy_xx, tr_xxy_xxxxyz, tr_xxy_xxxy, tr_xxy_xxxyyz, tr_xxy_xxxyzz, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyyyz, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxyzzz, tr_xxy_xxzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyyyz, tr_xxy_xyyyzz, tr_xxy_xyyz, tr_xxy_xyyzzz, tr_xxy_xyzz, tr_xxy_xyzzzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_yy, tr_xxy_yyyy, tr_xxy_yyyyyz, tr_xxy_yyyyzz, tr_xxy_yyyz, tr_xxy_yyyzzz, tr_xxy_yyzz, tr_xxy_yyzzzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_yzzzzz, tr_xxy_zz, tr_xxy_zzzz, tr_xxyy_xxx, tr_xxyy_xxxxz, tr_xxyy_xxxyz, tr_xxyy_xxxzz, tr_xxyy_xxy, tr_xxyy_xxyyz, tr_xxyy_xxyzz, tr_xxyy_xxz, tr_xxyy_xxzzz, tr_xxyy_xyy, tr_xxyy_xyyyz, tr_xxyy_xyyzz, tr_xxyy_xyz, tr_xxyy_xyzzz, tr_xxyy_xzz, tr_xxyy_xzzzz, tr_xxyy_yyy, tr_xxyy_yyyyz, tr_xxyy_yyyzz, tr_xxyy_yyz, tr_xxyy_yyzzz, tr_xxyy_yzz, tr_xxyy_yzzzz, tr_xxyy_zzz, tr_xxyy_zzzzz, tr_xxyyz_xxxx, tr_xxyyz_xxxy, tr_xxyyz_xxxz, tr_xxyyz_xxyy, tr_xxyyz_xxyz, tr_xxyyz_xxzz, tr_xxyyz_xyyy, tr_xxyyz_xyyz, tr_xxyyz_xyzz, tr_xxyyz_xzzz, tr_xxyyz_yyyy, tr_xxyyz_yyyz, tr_xxyyz_yyzz, tr_xxyyz_yzzz, tr_xxyyz_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxy, tr_xxyz_xxxyy, tr_xxyz_xxxyz, tr_xxyz_xxy, tr_xxyz_xxyyy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xyy, tr_xxyz_xyyyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_yyy, tr_xxyz_yyyyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxz_xxxx, tr_xxz_xxxy, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyz, tr_xxz_xxzz, tr_xxz_xyyy, tr_xxz_xyyz, tr_xxz_xyzz, tr_xxz_xzzz, tr_xxz_yyyy, tr_xxz_yyyz, tr_xxz_yyzz, tr_xxz_yzzz, tr_xxz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xxy_xxxx[i] = -2.0 * tr_xx_xxxxz[i] * tke_0 - 2.0 * tr_xxz_xxxx[i] * tbe_0 + 4.0 * tr_xxy_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xxxy[i] = -2.0 * tr_xx_xxxyz[i] * tke_0 - 2.0 * tr_xxz_xxxy[i] * tbe_0 - 2.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xxxz[i] = tr_xx_xxx[i] - 2.0 * tr_xx_xxxzz[i] * tke_0 - 2.0 * tr_xxz_xxxz[i] * tbe_0 - 2.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xxx[i] * tbe_0 + 4.0 * tr_xxyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xxyy[i] = -2.0 * tr_xx_xxyyz[i] * tke_0 - 2.0 * tr_xxz_xxyy[i] * tbe_0 - 4.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xxyz[i] = tr_xx_xxy[i] - 2.0 * tr_xx_xxyzz[i] * tke_0 - 2.0 * tr_xxz_xxyz[i] * tbe_0 + tr_xxy_xx[i] - 2.0 * tr_xxy_xxzz[i] * tke_0 - 2.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xxy[i] * tbe_0 + 4.0 * tr_xxyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xxzz[i] = 2.0 * tr_xx_xxz[i] - 2.0 * tr_xx_xxzzz[i] * tke_0 - 2.0 * tr_xxz_xxzz[i] * tbe_0 - 4.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_xxz[i] * tbe_0 + 4.0 * tr_xxyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xyyy[i] = -2.0 * tr_xx_xyyyz[i] * tke_0 - 2.0 * tr_xxz_xyyy[i] * tbe_0 - 6.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xyyz[i] = tr_xx_xyy[i] - 2.0 * tr_xx_xyyzz[i] * tke_0 - 2.0 * tr_xxz_xyyz[i] * tbe_0 + 2.0 * tr_xxy_xy[i] - 4.0 * tr_xxy_xyzz[i] * tke_0 - 2.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_xyy[i] * tbe_0 + 4.0 * tr_xxyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xyzz[i] = 2.0 * tr_xx_xyz[i] - 2.0 * tr_xx_xyzzz[i] * tke_0 - 2.0 * tr_xxz_xyzz[i] * tbe_0 + 2.0 * tr_xxy_xz[i] - 2.0 * tr_xxy_xzzz[i] * tke_0 - 4.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_xyz[i] * tbe_0 + 4.0 * tr_xxyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_xzzz[i] = 3.0 * tr_xx_xzz[i] - 2.0 * tr_xx_xzzzz[i] * tke_0 - 2.0 * tr_xxz_xzzz[i] * tbe_0 - 6.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxyy_xzz[i] * tbe_0 + 4.0 * tr_xxyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_yyyy[i] = -2.0 * tr_xx_yyyyz[i] * tke_0 - 2.0 * tr_xxz_yyyy[i] * tbe_0 - 8.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xxyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_yyyz[i] = tr_xx_yyy[i] - 2.0 * tr_xx_yyyzz[i] * tke_0 - 2.0 * tr_xxz_yyyz[i] * tbe_0 + 3.0 * tr_xxy_yy[i] - 6.0 * tr_xxy_yyzz[i] * tke_0 - 2.0 * tr_xxy_yyyy[i] * tke_0 + 4.0 * tr_xxy_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxyy_yyy[i] * tbe_0 + 4.0 * tr_xxyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_yyzz[i] = 2.0 * tr_xx_yyz[i] - 2.0 * tr_xx_yyzzz[i] * tke_0 - 2.0 * tr_xxz_yyzz[i] * tbe_0 + 4.0 * tr_xxy_yz[i] - 4.0 * tr_xxy_yzzz[i] * tke_0 - 4.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xxyy_yyz[i] * tbe_0 + 4.0 * tr_xxyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_yzzz[i] = 3.0 * tr_xx_yzz[i] - 2.0 * tr_xx_yzzzz[i] * tke_0 - 2.0 * tr_xxz_yzzz[i] * tbe_0 + 3.0 * tr_xxy_zz[i] - 2.0 * tr_xxy_zzzz[i] * tke_0 - 6.0 * tr_xxy_yyzz[i] * tke_0 + 4.0 * tr_xxy_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xxyy_yzz[i] * tbe_0 + 4.0 * tr_xxyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxy_zzzz[i] = 4.0 * tr_xx_zzz[i] - 2.0 * tr_xx_zzzzz[i] * tke_0 - 2.0 * tr_xxz_zzzz[i] * tbe_0 - 8.0 * tr_xxy_yzzz[i] * tke_0 + 4.0 * tr_xxy_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xxyy_zzz[i] * tbe_0 + 4.0 * tr_xxyy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 630-645 components of targeted buffer : FG

    auto tr_0_0_yz_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 630);

    auto tr_0_0_yz_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 631);

    auto tr_0_0_yz_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 632);

    auto tr_0_0_yz_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 633);

    auto tr_0_0_yz_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 634);

    auto tr_0_0_yz_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 635);

    auto tr_0_0_yz_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 636);

    auto tr_0_0_yz_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 637);

    auto tr_0_0_yz_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 638);

    auto tr_0_0_yz_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 639);

    auto tr_0_0_yz_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 640);

    auto tr_0_0_yz_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 641);

    auto tr_0_0_yz_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 642);

    auto tr_0_0_yz_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 643);

    auto tr_0_0_yz_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 644);

    #pragma omp simd aligned(tr_0_0_yz_xxz_xxxx, tr_0_0_yz_xxz_xxxy, tr_0_0_yz_xxz_xxxz, tr_0_0_yz_xxz_xxyy, tr_0_0_yz_xxz_xxyz, tr_0_0_yz_xxz_xxzz, tr_0_0_yz_xxz_xyyy, tr_0_0_yz_xxz_xyyz, tr_0_0_yz_xxz_xyzz, tr_0_0_yz_xxz_xzzz, tr_0_0_yz_xxz_yyyy, tr_0_0_yz_xxz_yyyz, tr_0_0_yz_xxz_yyzz, tr_0_0_yz_xxz_yzzz, tr_0_0_yz_xxz_zzzz, tr_xx_xxx, tr_xx_xxxxy, tr_xx_xxxyy, tr_xx_xxxyz, tr_xx_xxy, tr_xx_xxyyy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xyy, tr_xx_xyyyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_yyy, tr_xx_yyyyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xxy_xxxx, tr_xxy_xxxy, tr_xxy_xxxz, tr_xxy_xxyy, tr_xxy_xxyz, tr_xxy_xxzz, tr_xxy_xyyy, tr_xxy_xyyz, tr_xxy_xyzz, tr_xxy_xzzz, tr_xxy_yyyy, tr_xxy_yyyz, tr_xxy_yyzz, tr_xxy_yzzz, tr_xxy_zzzz, tr_xxyz_xxx, tr_xxyz_xxxxz, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxyz_zzzzz, tr_xxyzz_xxxx, tr_xxyzz_xxxy, tr_xxyzz_xxxz, tr_xxyzz_xxyy, tr_xxyzz_xxyz, tr_xxyzz_xxzz, tr_xxyzz_xyyy, tr_xxyzz_xyyz, tr_xxyzz_xyzz, tr_xxyzz_xzzz, tr_xxyzz_yyyy, tr_xxyzz_yyyz, tr_xxyzz_yyzz, tr_xxyzz_yzzz, tr_xxyzz_zzzz, tr_xxz_xx, tr_xxz_xxxxyz, tr_xxz_xxxy, tr_xxz_xxxyyz, tr_xxz_xxxyzz, tr_xxz_xxxz, tr_xxz_xxyy, tr_xxz_xxyyyz, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxyzzz, tr_xxz_xxzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyyyz, tr_xxz_xyyyzz, tr_xxz_xyyz, tr_xxz_xyyzzz, tr_xxz_xyzz, tr_xxz_xyzzzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_yy, tr_xxz_yyyy, tr_xxz_yyyyyz, tr_xxz_yyyyzz, tr_xxz_yyyz, tr_xxz_yyyzzz, tr_xxz_yyzz, tr_xxz_yyzzzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_yzzzzz, tr_xxz_zz, tr_xxz_zzzz, tr_xxzz_xxx, tr_xxzz_xxxxy, tr_xxzz_xxxyy, tr_xxzz_xxxyz, tr_xxzz_xxy, tr_xxzz_xxyyy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xyy, tr_xxzz_xyyyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_yyy, tr_xxzz_yyyyy, tr_xxzz_yyyyz, tr_xxzz_yyyzz, tr_xxzz_yyz, tr_xxzz_yyzzz, tr_xxzz_yzz, tr_xxzz_yzzzz, tr_xxzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xxz_xxxx[i] = -2.0 * tr_xx_xxxxy[i] * tke_0 + 4.0 * tr_xxz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xxxy[i] = tr_xx_xxx[i] - 2.0 * tr_xx_xxxyy[i] * tke_0 - 2.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_xxx[i] * tbe_0 + 4.0 * tr_xxzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxy[i] * tbe_0 + 4.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xxxz[i] = -2.0 * tr_xx_xxxyz[i] * tke_0 - 2.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxxz[i] * tbe_0 - 2.0 * tr_xxyz_xxx[i] * tbe_0 + 4.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xxyy[i] = 2.0 * tr_xx_xxy[i] - 2.0 * tr_xx_xxyyy[i] * tke_0 - 4.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xxy[i] * tbe_0 + 4.0 * tr_xxzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxyy[i] * tbe_0 + 4.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xxyz[i] = tr_xx_xxz[i] - 2.0 * tr_xx_xxyyz[i] * tke_0 + tr_xxz_xx[i] - 2.0 * tr_xxz_xxzz[i] * tke_0 - 2.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_xxz[i] * tbe_0 + 4.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxyz[i] * tbe_0 - 2.0 * tr_xxyz_xxy[i] * tbe_0 + 4.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xxzz[i] = -2.0 * tr_xx_xxyzz[i] * tke_0 - 4.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xxzz[i] * tbe_0 - 4.0 * tr_xxyz_xxz[i] * tbe_0 + 4.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xyyy[i] = 3.0 * tr_xx_xyy[i] - 2.0 * tr_xx_xyyyy[i] * tke_0 - 6.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xxzz_xyy[i] * tbe_0 + 4.0 * tr_xxzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xyyz[i] = 2.0 * tr_xx_xyz[i] - 2.0 * tr_xx_xyyyz[i] * tke_0 + 2.0 * tr_xxz_xy[i] - 4.0 * tr_xxz_xyzz[i] * tke_0 - 2.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xyz[i] * tbe_0 + 4.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyyz[i] * tbe_0 - 2.0 * tr_xxyz_xyy[i] * tbe_0 + 4.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xyzz[i] = tr_xx_xzz[i] - 2.0 * tr_xx_xyyzz[i] * tke_0 + 2.0 * tr_xxz_xz[i] - 2.0 * tr_xxz_xzzz[i] * tke_0 - 4.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_xzz[i] * tbe_0 + 4.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xyzz[i] * tbe_0 - 4.0 * tr_xxyz_xyz[i] * tbe_0 + 4.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_xzzz[i] = -2.0 * tr_xx_xyzzz[i] * tke_0 - 6.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_xzzz[i] * tbe_0 - 6.0 * tr_xxyz_xzz[i] * tbe_0 + 4.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_yyyy[i] = 4.0 * tr_xx_yyy[i] - 2.0 * tr_xx_yyyyy[i] * tke_0 - 8.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_yyy[i] * tbe_0 + 4.0 * tr_xxzz_yyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_yyyz[i] = 3.0 * tr_xx_yyz[i] - 2.0 * tr_xx_yyyyz[i] * tke_0 + 3.0 * tr_xxz_yy[i] - 6.0 * tr_xxz_yyzz[i] * tke_0 - 2.0 * tr_xxz_yyyy[i] * tke_0 + 4.0 * tr_xxz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xxzz_yyz[i] * tbe_0 + 4.0 * tr_xxzz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyyz[i] * tbe_0 - 2.0 * tr_xxyz_yyy[i] * tbe_0 + 4.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_yyzz[i] = 2.0 * tr_xx_yzz[i] - 2.0 * tr_xx_yyyzz[i] * tke_0 + 4.0 * tr_xxz_yz[i] - 4.0 * tr_xxz_yzzz[i] * tke_0 - 4.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_yzz[i] * tbe_0 + 4.0 * tr_xxzz_yyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yyzz[i] * tbe_0 - 4.0 * tr_xxyz_yyz[i] * tbe_0 + 4.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_yzzz[i] = tr_xx_zzz[i] - 2.0 * tr_xx_yyzzz[i] * tke_0 + 3.0 * tr_xxz_zz[i] - 2.0 * tr_xxz_zzzz[i] * tke_0 - 6.0 * tr_xxz_yyzz[i] * tke_0 + 4.0 * tr_xxz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xxzz_zzz[i] * tbe_0 + 4.0 * tr_xxzz_yyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_yzzz[i] * tbe_0 - 6.0 * tr_xxyz_yzz[i] * tbe_0 + 4.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xxz_zzzz[i] = -2.0 * tr_xx_yzzzz[i] * tke_0 - 8.0 * tr_xxz_yzzz[i] * tke_0 + 4.0 * tr_xxz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xxzz_yzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xxy_zzzz[i] * tbe_0 - 8.0 * tr_xxyz_zzz[i] * tbe_0 + 4.0 * tr_xxyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 645-660 components of targeted buffer : FG

    auto tr_0_0_yz_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 645);

    auto tr_0_0_yz_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 646);

    auto tr_0_0_yz_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 647);

    auto tr_0_0_yz_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 648);

    auto tr_0_0_yz_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 649);

    auto tr_0_0_yz_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 650);

    auto tr_0_0_yz_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 651);

    auto tr_0_0_yz_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 652);

    auto tr_0_0_yz_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 653);

    auto tr_0_0_yz_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 654);

    auto tr_0_0_yz_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 655);

    auto tr_0_0_yz_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 656);

    auto tr_0_0_yz_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 657);

    auto tr_0_0_yz_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 658);

    auto tr_0_0_yz_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 659);

    #pragma omp simd aligned(tr_0_0_yz_xyy_xxxx, tr_0_0_yz_xyy_xxxy, tr_0_0_yz_xyy_xxxz, tr_0_0_yz_xyy_xxyy, tr_0_0_yz_xyy_xxyz, tr_0_0_yz_xyy_xxzz, tr_0_0_yz_xyy_xyyy, tr_0_0_yz_xyy_xyyz, tr_0_0_yz_xyy_xyzz, tr_0_0_yz_xyy_xzzz, tr_0_0_yz_xyy_yyyy, tr_0_0_yz_xyy_yyyz, tr_0_0_yz_xyy_yyzz, tr_0_0_yz_xyy_yzzz, tr_0_0_yz_xyy_zzzz, tr_xy_xxx, tr_xy_xxxxz, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xy_zzzzz, tr_xyy_xx, tr_xyy_xxxxyz, tr_xyy_xxxy, tr_xyy_xxxyyz, tr_xyy_xxxyzz, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyyyz, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxyzzz, tr_xyy_xxzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyyyz, tr_xyy_xyyyzz, tr_xyy_xyyz, tr_xyy_xyyzzz, tr_xyy_xyzz, tr_xyy_xyzzzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_yy, tr_xyy_yyyy, tr_xyy_yyyyyz, tr_xyy_yyyyzz, tr_xyy_yyyz, tr_xyy_yyyzzz, tr_xyy_yyzz, tr_xyy_yyzzzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_yzzzzz, tr_xyy_zz, tr_xyy_zzzz, tr_xyyy_xxx, tr_xyyy_xxxxz, tr_xyyy_xxxyz, tr_xyyy_xxxzz, tr_xyyy_xxy, tr_xyyy_xxyyz, tr_xyyy_xxyzz, tr_xyyy_xxz, tr_xyyy_xxzzz, tr_xyyy_xyy, tr_xyyy_xyyyz, tr_xyyy_xyyzz, tr_xyyy_xyz, tr_xyyy_xyzzz, tr_xyyy_xzz, tr_xyyy_xzzzz, tr_xyyy_yyy, tr_xyyy_yyyyz, tr_xyyy_yyyzz, tr_xyyy_yyz, tr_xyyy_yyzzz, tr_xyyy_yzz, tr_xyyy_yzzzz, tr_xyyy_zzz, tr_xyyy_zzzzz, tr_xyyyz_xxxx, tr_xyyyz_xxxy, tr_xyyyz_xxxz, tr_xyyyz_xxyy, tr_xyyyz_xxyz, tr_xyyyz_xxzz, tr_xyyyz_xyyy, tr_xyyyz_xyyz, tr_xyyyz_xyzz, tr_xyyyz_xzzz, tr_xyyyz_yyyy, tr_xyyyz_yyyz, tr_xyyyz_yyzz, tr_xyyyz_yzzz, tr_xyyyz_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxy, tr_xyyz_xxxyy, tr_xyyz_xxxyz, tr_xyyz_xxy, tr_xyyz_xxyyy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xyy, tr_xyyz_xyyyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_yyy, tr_xyyz_yyyyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xyy_xxxx[i] = -4.0 * tr_xy_xxxxz[i] * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 + 4.0 * tr_xyy_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xxxy[i] = -4.0 * tr_xy_xxxyz[i] * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 - 2.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xxxz[i] = 2.0 * tr_xy_xxx[i] - 4.0 * tr_xy_xxxzz[i] * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 - 2.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xxx[i] * tbe_0 + 4.0 * tr_xyyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xxyy[i] = -4.0 * tr_xy_xxyyz[i] * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 - 4.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xxyz[i] = 2.0 * tr_xy_xxy[i] - 4.0 * tr_xy_xxyzz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 + tr_xyy_xx[i] - 2.0 * tr_xyy_xxzz[i] * tke_0 - 2.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xxy[i] * tbe_0 + 4.0 * tr_xyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xxzz[i] = 4.0 * tr_xy_xxz[i] - 4.0 * tr_xy_xxzzz[i] * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 - 4.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_xxz[i] * tbe_0 + 4.0 * tr_xyyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xyyy[i] = -4.0 * tr_xy_xyyyz[i] * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 - 6.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xyyz[i] = 2.0 * tr_xy_xyy[i] - 4.0 * tr_xy_xyyzz[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 + 2.0 * tr_xyy_xy[i] - 4.0 * tr_xyy_xyzz[i] * tke_0 - 2.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_xyy[i] * tbe_0 + 4.0 * tr_xyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xyzz[i] = 4.0 * tr_xy_xyz[i] - 4.0 * tr_xy_xyzzz[i] * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 + 2.0 * tr_xyy_xz[i] - 2.0 * tr_xyy_xzzz[i] * tke_0 - 4.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_xyz[i] * tbe_0 + 4.0 * tr_xyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_xzzz[i] = 6.0 * tr_xy_xzz[i] - 4.0 * tr_xy_xzzzz[i] * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 - 6.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyyy_xzz[i] * tbe_0 + 4.0 * tr_xyyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_yyyy[i] = -4.0 * tr_xy_yyyyz[i] * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 - 8.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_xyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_yyyz[i] = 2.0 * tr_xy_yyy[i] - 4.0 * tr_xy_yyyzz[i] * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 + 3.0 * tr_xyy_yy[i] - 6.0 * tr_xyy_yyzz[i] * tke_0 - 2.0 * tr_xyy_yyyy[i] * tke_0 + 4.0 * tr_xyy_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyyy_yyy[i] * tbe_0 + 4.0 * tr_xyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_yyzz[i] = 4.0 * tr_xy_yyz[i] - 4.0 * tr_xy_yyzzz[i] * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 + 4.0 * tr_xyy_yz[i] - 4.0 * tr_xyy_yzzz[i] * tke_0 - 4.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyyy_yyz[i] * tbe_0 + 4.0 * tr_xyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_yzzz[i] = 6.0 * tr_xy_yzz[i] - 4.0 * tr_xy_yzzzz[i] * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 + 3.0 * tr_xyy_zz[i] - 2.0 * tr_xyy_zzzz[i] * tke_0 - 6.0 * tr_xyy_yyzz[i] * tke_0 + 4.0 * tr_xyy_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_xyyy_yzz[i] * tbe_0 + 4.0 * tr_xyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyy_zzzz[i] = 8.0 * tr_xy_zzz[i] - 4.0 * tr_xy_zzzzz[i] * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 - 8.0 * tr_xyy_yzzz[i] * tke_0 + 4.0 * tr_xyy_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_xyyy_zzz[i] * tbe_0 + 4.0 * tr_xyyy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 660-675 components of targeted buffer : FG

    auto tr_0_0_yz_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 660);

    auto tr_0_0_yz_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 661);

    auto tr_0_0_yz_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 662);

    auto tr_0_0_yz_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 663);

    auto tr_0_0_yz_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 664);

    auto tr_0_0_yz_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 665);

    auto tr_0_0_yz_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 666);

    auto tr_0_0_yz_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 667);

    auto tr_0_0_yz_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 668);

    auto tr_0_0_yz_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 669);

    auto tr_0_0_yz_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 670);

    auto tr_0_0_yz_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 671);

    auto tr_0_0_yz_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 672);

    auto tr_0_0_yz_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 673);

    auto tr_0_0_yz_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 674);

    #pragma omp simd aligned(tr_0_0_yz_xyz_xxxx, tr_0_0_yz_xyz_xxxy, tr_0_0_yz_xyz_xxxz, tr_0_0_yz_xyz_xxyy, tr_0_0_yz_xyz_xxyz, tr_0_0_yz_xyz_xxzz, tr_0_0_yz_xyz_xyyy, tr_0_0_yz_xyz_xyyz, tr_0_0_yz_xyz_xyzz, tr_0_0_yz_xyz_xzzz, tr_0_0_yz_xyz_yyyy, tr_0_0_yz_xyz_yyyz, tr_0_0_yz_xyz_yyzz, tr_0_0_yz_xyz_yzzz, tr_0_0_yz_xyz_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xy_xxx, tr_xy_xxxxy, tr_xy_xxxyy, tr_xy_xxxyz, tr_xy_xxy, tr_xy_xxyyy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xyy, tr_xy_xyyyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_yyy, tr_xy_yyyyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xyy_xxxx, tr_xyy_xxxy, tr_xyy_xxxz, tr_xyy_xxyy, tr_xyy_xxyz, tr_xyy_xxzz, tr_xyy_xyyy, tr_xyy_xyyz, tr_xyy_xyzz, tr_xyy_xzzz, tr_xyy_yyyy, tr_xyy_yyyz, tr_xyy_yyzz, tr_xyy_yzzz, tr_xyy_zzzz, tr_xyyz_xxx, tr_xyyz_xxxxz, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyyz_zzzzz, tr_xyyzz_xxxx, tr_xyyzz_xxxy, tr_xyyzz_xxxz, tr_xyyzz_xxyy, tr_xyyzz_xxyz, tr_xyyzz_xxzz, tr_xyyzz_xyyy, tr_xyyzz_xyyz, tr_xyyzz_xyzz, tr_xyyzz_xzzz, tr_xyyzz_yyyy, tr_xyyzz_yyyz, tr_xyyzz_yyzz, tr_xyyzz_yzzz, tr_xyyzz_zzzz, tr_xyz_xx, tr_xyz_xxxxyz, tr_xyz_xxxy, tr_xyz_xxxyyz, tr_xyz_xxxyzz, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyyyz, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxyzzz, tr_xyz_xxzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyyyz, tr_xyz_xyyyzz, tr_xyz_xyyz, tr_xyz_xyyzzz, tr_xyz_xyzz, tr_xyz_xyzzzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_yy, tr_xyz_yyyy, tr_xyz_yyyyyz, tr_xyz_yyyyzz, tr_xyz_yyyz, tr_xyz_yyyzzz, tr_xyz_yyzz, tr_xyz_yyzzzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_yzzzzz, tr_xyz_zz, tr_xyz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxy, tr_xyzz_xxxyy, tr_xyzz_xxxyz, tr_xyzz_xxy, tr_xyzz_xxyyy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xyy, tr_xyzz_xyyyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_yyy, tr_xyzz_yyyyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xz_xxx, tr_xz_xxxxz, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, tr_xz_zzzzz, tr_xzz_xxxx, tr_xzz_xxxy, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyz, tr_xzz_xxzz, tr_xzz_xyyy, tr_xzz_xyyz, tr_xzz_xyzz, tr_xzz_xzzz, tr_xzz_yyyy, tr_xzz_yyyz, tr_xzz_yyzz, tr_xzz_yzzz, tr_xzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xyz_xxxx[i] = tr_x_xxxx[i] - 2.0 * tr_xz_xxxxz[i] * tke_0 - 2.0 * tr_xzz_xxxx[i] * tbe_0 - 2.0 * tr_xy_xxxxy[i] * tke_0 + 4.0 * tr_xyz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xxxy[i] = tr_x_xxxy[i] - 2.0 * tr_xz_xxxyz[i] * tke_0 - 2.0 * tr_xzz_xxxy[i] * tbe_0 + tr_xy_xxx[i] - 2.0 * tr_xy_xxxyy[i] * tke_0 - 2.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxy[i] * tbe_0 + 4.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xxxz[i] = tr_x_xxxz[i] + tr_xz_xxx[i] - 2.0 * tr_xz_xxxzz[i] * tke_0 - 2.0 * tr_xzz_xxxz[i] * tbe_0 - 2.0 * tr_xy_xxxyz[i] * tke_0 - 2.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxxz[i] * tbe_0 - 2.0 * tr_xyyz_xxx[i] * tbe_0 + 4.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xxyy[i] = tr_x_xxyy[i] - 2.0 * tr_xz_xxyyz[i] * tke_0 - 2.0 * tr_xzz_xxyy[i] * tbe_0 + 2.0 * tr_xy_xxy[i] - 2.0 * tr_xy_xxyyy[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxyy[i] * tbe_0 + 4.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xxyz[i] = tr_x_xxyz[i] + tr_xz_xxy[i] - 2.0 * tr_xz_xxyzz[i] * tke_0 - 2.0 * tr_xzz_xxyz[i] * tbe_0 + tr_xy_xxz[i] - 2.0 * tr_xy_xxyyz[i] * tke_0 + tr_xyz_xx[i] - 2.0 * tr_xyz_xxzz[i] * tke_0 - 2.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxyz[i] * tbe_0 - 2.0 * tr_xyyz_xxy[i] * tbe_0 + 4.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xxzz[i] = tr_x_xxzz[i] + 2.0 * tr_xz_xxz[i] - 2.0 * tr_xz_xxzzz[i] * tke_0 - 2.0 * tr_xzz_xxzz[i] * tbe_0 - 2.0 * tr_xy_xxyzz[i] * tke_0 - 4.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xxzz[i] * tbe_0 - 4.0 * tr_xyyz_xxz[i] * tbe_0 + 4.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xyyy[i] = tr_x_xyyy[i] - 2.0 * tr_xz_xyyyz[i] * tke_0 - 2.0 * tr_xzz_xyyy[i] * tbe_0 + 3.0 * tr_xy_xyy[i] - 2.0 * tr_xy_xyyyy[i] * tke_0 - 6.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xyyz[i] = tr_x_xyyz[i] + tr_xz_xyy[i] - 2.0 * tr_xz_xyyzz[i] * tke_0 - 2.0 * tr_xzz_xyyz[i] * tbe_0 + 2.0 * tr_xy_xyz[i] - 2.0 * tr_xy_xyyyz[i] * tke_0 + 2.0 * tr_xyz_xy[i] - 4.0 * tr_xyz_xyzz[i] * tke_0 - 2.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyyz[i] * tbe_0 - 2.0 * tr_xyyz_xyy[i] * tbe_0 + 4.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xyzz[i] = tr_x_xyzz[i] + 2.0 * tr_xz_xyz[i] - 2.0 * tr_xz_xyzzz[i] * tke_0 - 2.0 * tr_xzz_xyzz[i] * tbe_0 + tr_xy_xzz[i] - 2.0 * tr_xy_xyyzz[i] * tke_0 + 2.0 * tr_xyz_xz[i] - 2.0 * tr_xyz_xzzz[i] * tke_0 - 4.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xyzz[i] * tbe_0 - 4.0 * tr_xyyz_xyz[i] * tbe_0 + 4.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_xzzz[i] = tr_x_xzzz[i] + 3.0 * tr_xz_xzz[i] - 2.0 * tr_xz_xzzzz[i] * tke_0 - 2.0 * tr_xzz_xzzz[i] * tbe_0 - 2.0 * tr_xy_xyzzz[i] * tke_0 - 6.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_xzzz[i] * tbe_0 - 6.0 * tr_xyyz_xzz[i] * tbe_0 + 4.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_yyyy[i] = tr_x_yyyy[i] - 2.0 * tr_xz_yyyyz[i] * tke_0 - 2.0 * tr_xzz_yyyy[i] * tbe_0 + 4.0 * tr_xy_yyy[i] - 2.0 * tr_xy_yyyyy[i] * tke_0 - 8.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_yyyz[i] = tr_x_yyyz[i] + tr_xz_yyy[i] - 2.0 * tr_xz_yyyzz[i] * tke_0 - 2.0 * tr_xzz_yyyz[i] * tbe_0 + 3.0 * tr_xy_yyz[i] - 2.0 * tr_xy_yyyyz[i] * tke_0 + 3.0 * tr_xyz_yy[i] - 6.0 * tr_xyz_yyzz[i] * tke_0 - 2.0 * tr_xyz_yyyy[i] * tke_0 + 4.0 * tr_xyz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyyz[i] * tbe_0 - 2.0 * tr_xyyz_yyy[i] * tbe_0 + 4.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_yyzz[i] = tr_x_yyzz[i] + 2.0 * tr_xz_yyz[i] - 2.0 * tr_xz_yyzzz[i] * tke_0 - 2.0 * tr_xzz_yyzz[i] * tbe_0 + 2.0 * tr_xy_yzz[i] - 2.0 * tr_xy_yyyzz[i] * tke_0 + 4.0 * tr_xyz_yz[i] - 4.0 * tr_xyz_yzzz[i] * tke_0 - 4.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yyzz[i] * tbe_0 - 4.0 * tr_xyyz_yyz[i] * tbe_0 + 4.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_yzzz[i] = tr_x_yzzz[i] + 3.0 * tr_xz_yzz[i] - 2.0 * tr_xz_yzzzz[i] * tke_0 - 2.0 * tr_xzz_yzzz[i] * tbe_0 + tr_xy_zzz[i] - 2.0 * tr_xy_yyzzz[i] * tke_0 + 3.0 * tr_xyz_zz[i] - 2.0 * tr_xyz_zzzz[i] * tke_0 - 6.0 * tr_xyz_yyzz[i] * tke_0 + 4.0 * tr_xyz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_yzzz[i] * tbe_0 - 6.0 * tr_xyyz_yzz[i] * tbe_0 + 4.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xyz_zzzz[i] = tr_x_zzzz[i] + 4.0 * tr_xz_zzz[i] - 2.0 * tr_xz_zzzzz[i] * tke_0 - 2.0 * tr_xzz_zzzz[i] * tbe_0 - 2.0 * tr_xy_yzzzz[i] * tke_0 - 8.0 * tr_xyz_yzzz[i] * tke_0 + 4.0 * tr_xyz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_xyy_zzzz[i] * tbe_0 - 8.0 * tr_xyyz_zzz[i] * tbe_0 + 4.0 * tr_xyyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 675-690 components of targeted buffer : FG

    auto tr_0_0_yz_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 675);

    auto tr_0_0_yz_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 676);

    auto tr_0_0_yz_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 677);

    auto tr_0_0_yz_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 678);

    auto tr_0_0_yz_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 679);

    auto tr_0_0_yz_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 680);

    auto tr_0_0_yz_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 681);

    auto tr_0_0_yz_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 682);

    auto tr_0_0_yz_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 683);

    auto tr_0_0_yz_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 684);

    auto tr_0_0_yz_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 685);

    auto tr_0_0_yz_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 686);

    auto tr_0_0_yz_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 687);

    auto tr_0_0_yz_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 688);

    auto tr_0_0_yz_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 689);

    #pragma omp simd aligned(tr_0_0_yz_xzz_xxxx, tr_0_0_yz_xzz_xxxy, tr_0_0_yz_xzz_xxxz, tr_0_0_yz_xzz_xxyy, tr_0_0_yz_xzz_xxyz, tr_0_0_yz_xzz_xxzz, tr_0_0_yz_xzz_xyyy, tr_0_0_yz_xzz_xyyz, tr_0_0_yz_xzz_xyzz, tr_0_0_yz_xzz_xzzz, tr_0_0_yz_xzz_yyyy, tr_0_0_yz_xzz_yyyz, tr_0_0_yz_xzz_yyzz, tr_0_0_yz_xzz_yzzz, tr_0_0_yz_xzz_zzzz, tr_xyz_xxxx, tr_xyz_xxxy, tr_xyz_xxxz, tr_xyz_xxyy, tr_xyz_xxyz, tr_xyz_xxzz, tr_xyz_xyyy, tr_xyz_xyyz, tr_xyz_xyzz, tr_xyz_xzzz, tr_xyz_yyyy, tr_xyz_yyyz, tr_xyz_yyzz, tr_xyz_yzzz, tr_xyz_zzzz, tr_xyzz_xxx, tr_xyzz_xxxxz, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xyzz_zzzzz, tr_xyzzz_xxxx, tr_xyzzz_xxxy, tr_xyzzz_xxxz, tr_xyzzz_xxyy, tr_xyzzz_xxyz, tr_xyzzz_xxzz, tr_xyzzz_xyyy, tr_xyzzz_xyyz, tr_xyzzz_xyzz, tr_xyzzz_xzzz, tr_xyzzz_yyyy, tr_xyzzz_yyyz, tr_xyzzz_yyzz, tr_xyzzz_yzzz, tr_xyzzz_zzzz, tr_xz_xxx, tr_xz_xxxxy, tr_xz_xxxyy, tr_xz_xxxyz, tr_xz_xxy, tr_xz_xxyyy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xyy, tr_xz_xyyyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_yyy, tr_xz_yyyyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, tr_xzz_xx, tr_xzz_xxxxyz, tr_xzz_xxxy, tr_xzz_xxxyyz, tr_xzz_xxxyzz, tr_xzz_xxxz, tr_xzz_xxyy, tr_xzz_xxyyyz, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxyzzz, tr_xzz_xxzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyyyz, tr_xzz_xyyyzz, tr_xzz_xyyz, tr_xzz_xyyzzz, tr_xzz_xyzz, tr_xzz_xyzzzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_yy, tr_xzz_yyyy, tr_xzz_yyyyyz, tr_xzz_yyyyzz, tr_xzz_yyyz, tr_xzz_yyyzzz, tr_xzz_yyzz, tr_xzz_yyzzzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_yzzzzz, tr_xzz_zz, tr_xzz_zzzz, tr_xzzz_xxx, tr_xzzz_xxxxy, tr_xzzz_xxxyy, tr_xzzz_xxxyz, tr_xzzz_xxy, tr_xzzz_xxyyy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xyy, tr_xzzz_xyyyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_yyy, tr_xzzz_yyyyy, tr_xzzz_yyyyz, tr_xzzz_yyyzz, tr_xzzz_yyz, tr_xzzz_yyzzz, tr_xzzz_yzz, tr_xzzz_yzzzz, tr_xzzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_xzz_xxxx[i] = -4.0 * tr_xz_xxxxy[i] * tke_0 + 4.0 * tr_xzz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xxxy[i] = 2.0 * tr_xz_xxx[i] - 4.0 * tr_xz_xxxyy[i] * tke_0 - 2.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_xxx[i] * tbe_0 + 4.0 * tr_xzzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxy[i] * tbe_0 + 4.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xxxz[i] = -4.0 * tr_xz_xxxyz[i] * tke_0 - 2.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxxz[i] * tbe_0 - 2.0 * tr_xyzz_xxx[i] * tbe_0 + 4.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xxyy[i] = 4.0 * tr_xz_xxy[i] - 4.0 * tr_xz_xxyyy[i] * tke_0 - 4.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xxy[i] * tbe_0 + 4.0 * tr_xzzz_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyy[i] * tbe_0 + 4.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xxyz[i] = 2.0 * tr_xz_xxz[i] - 4.0 * tr_xz_xxyyz[i] * tke_0 + tr_xzz_xx[i] - 2.0 * tr_xzz_xxzz[i] * tke_0 - 2.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_xxz[i] * tbe_0 + 4.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxyz[i] * tbe_0 - 2.0 * tr_xyzz_xxy[i] * tbe_0 + 4.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xxzz[i] = -4.0 * tr_xz_xxyzz[i] * tke_0 - 4.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xxzz[i] * tbe_0 - 4.0 * tr_xyzz_xxz[i] * tbe_0 + 4.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xyyy[i] = 6.0 * tr_xz_xyy[i] - 4.0 * tr_xz_xyyyy[i] * tke_0 - 6.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_xzzz_xyy[i] * tbe_0 + 4.0 * tr_xzzz_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xyyz[i] = 4.0 * tr_xz_xyz[i] - 4.0 * tr_xz_xyyyz[i] * tke_0 + 2.0 * tr_xzz_xy[i] - 4.0 * tr_xzz_xyzz[i] * tke_0 - 2.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xyz[i] * tbe_0 + 4.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyyz[i] * tbe_0 - 2.0 * tr_xyzz_xyy[i] * tbe_0 + 4.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xyzz[i] = 2.0 * tr_xz_xzz[i] - 4.0 * tr_xz_xyyzz[i] * tke_0 + 2.0 * tr_xzz_xz[i] - 2.0 * tr_xzz_xzzz[i] * tke_0 - 4.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_xzz[i] * tbe_0 + 4.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xyzz[i] * tbe_0 - 4.0 * tr_xyzz_xyz[i] * tbe_0 + 4.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_xzzz[i] = -4.0 * tr_xz_xyzzz[i] * tke_0 - 6.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_xzzz[i] * tbe_0 - 6.0 * tr_xyzz_xzz[i] * tbe_0 + 4.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_yyyy[i] = 8.0 * tr_xz_yyy[i] - 4.0 * tr_xz_yyyyy[i] * tke_0 - 8.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_yyy[i] * tbe_0 + 4.0 * tr_xzzz_yyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_yyyz[i] = 6.0 * tr_xz_yyz[i] - 4.0 * tr_xz_yyyyz[i] * tke_0 + 3.0 * tr_xzz_yy[i] - 6.0 * tr_xzz_yyzz[i] * tke_0 - 2.0 * tr_xzz_yyyy[i] * tke_0 + 4.0 * tr_xzz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_xzzz_yyz[i] * tbe_0 + 4.0 * tr_xzzz_yyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyyz[i] * tbe_0 - 2.0 * tr_xyzz_yyy[i] * tbe_0 + 4.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_yyzz[i] = 4.0 * tr_xz_yzz[i] - 4.0 * tr_xz_yyyzz[i] * tke_0 + 4.0 * tr_xzz_yz[i] - 4.0 * tr_xzz_yzzz[i] * tke_0 - 4.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_yzz[i] * tbe_0 + 4.0 * tr_xzzz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yyzz[i] * tbe_0 - 4.0 * tr_xyzz_yyz[i] * tbe_0 + 4.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_yzzz[i] = 2.0 * tr_xz_zzz[i] - 4.0 * tr_xz_yyzzz[i] * tke_0 + 3.0 * tr_xzz_zz[i] - 2.0 * tr_xzz_zzzz[i] * tke_0 - 6.0 * tr_xzz_yyzz[i] * tke_0 + 4.0 * tr_xzz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_xzzz_zzz[i] * tbe_0 + 4.0 * tr_xzzz_yyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_yzzz[i] * tbe_0 - 6.0 * tr_xyzz_yzz[i] * tbe_0 + 4.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_xzz_zzzz[i] = -4.0 * tr_xz_yzzzz[i] * tke_0 - 8.0 * tr_xzz_yzzz[i] * tke_0 + 4.0 * tr_xzz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_xzzz_yzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_xyz_zzzz[i] * tbe_0 - 8.0 * tr_xyzz_zzz[i] * tbe_0 + 4.0 * tr_xyzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 690-705 components of targeted buffer : FG

    auto tr_0_0_yz_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 690);

    auto tr_0_0_yz_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 691);

    auto tr_0_0_yz_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 692);

    auto tr_0_0_yz_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 693);

    auto tr_0_0_yz_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 694);

    auto tr_0_0_yz_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 695);

    auto tr_0_0_yz_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 696);

    auto tr_0_0_yz_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 697);

    auto tr_0_0_yz_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 698);

    auto tr_0_0_yz_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 699);

    auto tr_0_0_yz_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 700);

    auto tr_0_0_yz_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 701);

    auto tr_0_0_yz_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 702);

    auto tr_0_0_yz_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 703);

    auto tr_0_0_yz_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 704);

    #pragma omp simd aligned(tr_0_0_yz_yyy_xxxx, tr_0_0_yz_yyy_xxxy, tr_0_0_yz_yyy_xxxz, tr_0_0_yz_yyy_xxyy, tr_0_0_yz_yyy_xxyz, tr_0_0_yz_yyy_xxzz, tr_0_0_yz_yyy_xyyy, tr_0_0_yz_yyy_xyyz, tr_0_0_yz_yyy_xyzz, tr_0_0_yz_yyy_xzzz, tr_0_0_yz_yyy_yyyy, tr_0_0_yz_yyy_yyyz, tr_0_0_yz_yyy_yyzz, tr_0_0_yz_yyy_yzzz, tr_0_0_yz_yyy_zzzz, tr_yy_xxx, tr_yy_xxxxz, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yy_zzzzz, tr_yyy_xx, tr_yyy_xxxxyz, tr_yyy_xxxy, tr_yyy_xxxyyz, tr_yyy_xxxyzz, tr_yyy_xxxz, tr_yyy_xxyy, tr_yyy_xxyyyz, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxyzzz, tr_yyy_xxzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyyyz, tr_yyy_xyyyzz, tr_yyy_xyyz, tr_yyy_xyyzzz, tr_yyy_xyzz, tr_yyy_xyzzzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_yy, tr_yyy_yyyy, tr_yyy_yyyyyz, tr_yyy_yyyyzz, tr_yyy_yyyz, tr_yyy_yyyzzz, tr_yyy_yyzz, tr_yyy_yyzzzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_yzzzzz, tr_yyy_zz, tr_yyy_zzzz, tr_yyyy_xxx, tr_yyyy_xxxxz, tr_yyyy_xxxyz, tr_yyyy_xxxzz, tr_yyyy_xxy, tr_yyyy_xxyyz, tr_yyyy_xxyzz, tr_yyyy_xxz, tr_yyyy_xxzzz, tr_yyyy_xyy, tr_yyyy_xyyyz, tr_yyyy_xyyzz, tr_yyyy_xyz, tr_yyyy_xyzzz, tr_yyyy_xzz, tr_yyyy_xzzzz, tr_yyyy_yyy, tr_yyyy_yyyyz, tr_yyyy_yyyzz, tr_yyyy_yyz, tr_yyyy_yyzzz, tr_yyyy_yzz, tr_yyyy_yzzzz, tr_yyyy_zzz, tr_yyyy_zzzzz, tr_yyyyz_xxxx, tr_yyyyz_xxxy, tr_yyyyz_xxxz, tr_yyyyz_xxyy, tr_yyyyz_xxyz, tr_yyyyz_xxzz, tr_yyyyz_xyyy, tr_yyyyz_xyyz, tr_yyyyz_xyzz, tr_yyyyz_xzzz, tr_yyyyz_yyyy, tr_yyyyz_yyyz, tr_yyyyz_yyzz, tr_yyyyz_yzzz, tr_yyyyz_zzzz, tr_yyyz_xxx, tr_yyyz_xxxxy, tr_yyyz_xxxyy, tr_yyyz_xxxyz, tr_yyyz_xxy, tr_yyyz_xxyyy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xyy, tr_yyyz_xyyyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_yyy, tr_yyyz_yyyyy, tr_yyyz_yyyyz, tr_yyyz_yyyzz, tr_yyyz_yyz, tr_yyyz_yyzzz, tr_yyyz_yzz, tr_yyyz_yzzzz, tr_yyyz_zzz, tr_yyz_xxxx, tr_yyz_xxxy, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyz, tr_yyz_xxzz, tr_yyz_xyyy, tr_yyz_xyyz, tr_yyz_xyzz, tr_yyz_xzzz, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yzzz, tr_yyz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_yyy_xxxx[i] = -6.0 * tr_yy_xxxxz[i] * tke_0 - 6.0 * tr_yyz_xxxx[i] * tbe_0 + 4.0 * tr_yyy_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xxxxy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyy_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xxxy[i] = -6.0 * tr_yy_xxxyz[i] * tke_0 - 6.0 * tr_yyz_xxxy[i] * tbe_0 - 2.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_xxx[i] * tbe_0 + 4.0 * tr_yyyz_xxxyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyy_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xxxz[i] = 3.0 * tr_yy_xxx[i] - 6.0 * tr_yy_xxxzz[i] * tke_0 - 6.0 * tr_yyz_xxxz[i] * tbe_0 - 2.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyyy_xxx[i] * tbe_0 + 4.0 * tr_yyyy_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xxyy[i] = -6.0 * tr_yy_xxyyz[i] * tke_0 - 6.0 * tr_yyz_xxyy[i] * tbe_0 - 4.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xxy[i] * tbe_0 + 4.0 * tr_yyyz_xxyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyy_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xxyz[i] = 3.0 * tr_yy_xxy[i] - 6.0 * tr_yy_xxyzz[i] * tke_0 - 6.0 * tr_yyz_xxyz[i] * tbe_0 + tr_yyy_xx[i] - 2.0 * tr_yyy_xxzz[i] * tke_0 - 2.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_xxz[i] * tbe_0 + 4.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyyy_xxy[i] * tbe_0 + 4.0 * tr_yyyy_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xxzz[i] = 6.0 * tr_yy_xxz[i] - 6.0 * tr_yy_xxzzz[i] * tke_0 - 6.0 * tr_yyz_xxzz[i] * tbe_0 - 4.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyyy_xxz[i] * tbe_0 + 4.0 * tr_yyyy_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xyyy[i] = -6.0 * tr_yy_xyyyz[i] * tke_0 - 6.0 * tr_yyz_xyyy[i] * tbe_0 - 6.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_xyy[i] * tbe_0 + 4.0 * tr_yyyz_xyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyy_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xyyz[i] = 3.0 * tr_yy_xyy[i] - 6.0 * tr_yy_xyyzz[i] * tke_0 - 6.0 * tr_yyz_xyyz[i] * tbe_0 + 2.0 * tr_yyy_xy[i] - 4.0 * tr_yyy_xyzz[i] * tke_0 - 2.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyz[i] * tbe_0 + 4.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyyy_xyy[i] * tbe_0 + 4.0 * tr_yyyy_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xyzz[i] = 6.0 * tr_yy_xyz[i] - 6.0 * tr_yy_xyzzz[i] * tke_0 - 6.0 * tr_yyz_xyzz[i] * tbe_0 + 2.0 * tr_yyy_xz[i] - 2.0 * tr_yyy_xzzz[i] * tke_0 - 4.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_xzz[i] * tbe_0 + 4.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyyy_xyz[i] * tbe_0 + 4.0 * tr_yyyy_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_xzzz[i] = 9.0 * tr_yy_xzz[i] - 6.0 * tr_yy_xzzzz[i] * tke_0 - 6.0 * tr_yyz_xzzz[i] * tbe_0 - 6.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_yyyy_xzz[i] * tbe_0 + 4.0 * tr_yyyy_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_yyyy[i] = -6.0 * tr_yy_yyyyz[i] * tke_0 - 6.0 * tr_yyz_yyyy[i] * tbe_0 - 8.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_yyy[i] * tbe_0 + 4.0 * tr_yyyz_yyyyy[i] * tbe_0 * tke_0 + 4.0 * tr_yyyy_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_yyyz[i] = 3.0 * tr_yy_yyy[i] - 6.0 * tr_yy_yyyzz[i] * tke_0 - 6.0 * tr_yyz_yyyz[i] * tbe_0 + 3.0 * tr_yyy_yy[i] - 6.0 * tr_yyy_yyzz[i] * tke_0 - 2.0 * tr_yyy_yyyy[i] * tke_0 + 4.0 * tr_yyy_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_yyyz_yyz[i] * tbe_0 + 4.0 * tr_yyyz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyyy_yyy[i] * tbe_0 + 4.0 * tr_yyyy_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_yyzz[i] = 6.0 * tr_yy_yyz[i] - 6.0 * tr_yy_yyzzz[i] * tke_0 - 6.0 * tr_yyz_yyzz[i] * tbe_0 + 4.0 * tr_yyy_yz[i] - 4.0 * tr_yyy_yzzz[i] * tke_0 - 4.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_yzz[i] * tbe_0 + 4.0 * tr_yyyz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyyy_yyz[i] * tbe_0 + 4.0 * tr_yyyy_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_yzzz[i] = 9.0 * tr_yy_yzz[i] - 6.0 * tr_yy_yzzzz[i] * tke_0 - 6.0 * tr_yyz_yzzz[i] * tbe_0 + 3.0 * tr_yyy_zz[i] - 2.0 * tr_yyy_zzzz[i] * tke_0 - 6.0 * tr_yyy_yyzz[i] * tke_0 + 4.0 * tr_yyy_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyyz_zzz[i] * tbe_0 + 4.0 * tr_yyyz_yyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_yyyy_yzz[i] * tbe_0 + 4.0 * tr_yyyy_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyy_zzzz[i] = 12.0 * tr_yy_zzz[i] - 6.0 * tr_yy_zzzzz[i] * tke_0 - 6.0 * tr_yyz_zzzz[i] * tbe_0 - 8.0 * tr_yyy_yzzz[i] * tke_0 + 4.0 * tr_yyy_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyyz_yzzzz[i] * tbe_0 * tke_0 - 8.0 * tr_yyyy_zzz[i] * tbe_0 + 4.0 * tr_yyyy_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyyz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 705-720 components of targeted buffer : FG

    auto tr_0_0_yz_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 705);

    auto tr_0_0_yz_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 706);

    auto tr_0_0_yz_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 707);

    auto tr_0_0_yz_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 708);

    auto tr_0_0_yz_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 709);

    auto tr_0_0_yz_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 710);

    auto tr_0_0_yz_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 711);

    auto tr_0_0_yz_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 712);

    auto tr_0_0_yz_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 713);

    auto tr_0_0_yz_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 714);

    auto tr_0_0_yz_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 715);

    auto tr_0_0_yz_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 716);

    auto tr_0_0_yz_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 717);

    auto tr_0_0_yz_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 718);

    auto tr_0_0_yz_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 719);

    #pragma omp simd aligned(tr_0_0_yz_yyz_xxxx, tr_0_0_yz_yyz_xxxy, tr_0_0_yz_yyz_xxxz, tr_0_0_yz_yyz_xxyy, tr_0_0_yz_yyz_xxyz, tr_0_0_yz_yyz_xxzz, tr_0_0_yz_yyz_xyyy, tr_0_0_yz_yyz_xyyz, tr_0_0_yz_yyz_xyzz, tr_0_0_yz_yyz_xzzz, tr_0_0_yz_yyz_yyyy, tr_0_0_yz_yyz_yyyz, tr_0_0_yz_yyz_yyzz, tr_0_0_yz_yyz_yzzz, tr_0_0_yz_yyz_zzzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, tr_yy_xxx, tr_yy_xxxxy, tr_yy_xxxyy, tr_yy_xxxyz, tr_yy_xxy, tr_yy_xxyyy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xyy, tr_yy_xyyyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_yyy, tr_yy_yyyyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yyy_xxxx, tr_yyy_xxxy, tr_yyy_xxxz, tr_yyy_xxyy, tr_yyy_xxyz, tr_yyy_xxzz, tr_yyy_xyyy, tr_yyy_xyyz, tr_yyy_xyzz, tr_yyy_xzzz, tr_yyy_yyyy, tr_yyy_yyyz, tr_yyy_yyzz, tr_yyy_yzzz, tr_yyy_zzzz, tr_yyyz_xxx, tr_yyyz_xxxxz, tr_yyyz_xxxyz, tr_yyyz_xxxzz, tr_yyyz_xxy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xxzzz, tr_yyyz_xyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_xzzzz, tr_yyyz_yyy, tr_yyyz_yyyyz, tr_yyyz_yyyzz, tr_yyyz_yyz, tr_yyyz_yyzzz, tr_yyyz_yzz, tr_yyyz_yzzzz, tr_yyyz_zzz, tr_yyyz_zzzzz, tr_yyyzz_xxxx, tr_yyyzz_xxxy, tr_yyyzz_xxxz, tr_yyyzz_xxyy, tr_yyyzz_xxyz, tr_yyyzz_xxzz, tr_yyyzz_xyyy, tr_yyyzz_xyyz, tr_yyyzz_xyzz, tr_yyyzz_xzzz, tr_yyyzz_yyyy, tr_yyyzz_yyyz, tr_yyyzz_yyzz, tr_yyyzz_yzzz, tr_yyyzz_zzzz, tr_yyz_xx, tr_yyz_xxxxyz, tr_yyz_xxxy, tr_yyz_xxxyyz, tr_yyz_xxxyzz, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyyyz, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxyzzz, tr_yyz_xxzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyyyz, tr_yyz_xyyyzz, tr_yyz_xyyz, tr_yyz_xyyzzz, tr_yyz_xyzz, tr_yyz_xyzzzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_yy, tr_yyz_yyyy, tr_yyz_yyyyyz, tr_yyz_yyyyzz, tr_yyz_yyyz, tr_yyz_yyyzzz, tr_yyz_yyzz, tr_yyz_yyzzzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_yzzzzz, tr_yyz_zz, tr_yyz_zzzz, tr_yyzz_xxx, tr_yyzz_xxxxy, tr_yyzz_xxxyy, tr_yyzz_xxxyz, tr_yyzz_xxy, tr_yyzz_xxyyy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xyy, tr_yyzz_xyyyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_yyy, tr_yyzz_yyyyy, tr_yyzz_yyyyz, tr_yyzz_yyyzz, tr_yyzz_yyz, tr_yyzz_yyzzz, tr_yyzz_yzz, tr_yyzz_yzzzz, tr_yyzz_zzz, tr_yz_xxx, tr_yz_xxxxz, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_yz_zzzzz, tr_yzz_xxxx, tr_yzz_xxxy, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyz, tr_yzz_xxzz, tr_yzz_xyyy, tr_yzz_xyyz, tr_yzz_xyzz, tr_yzz_xzzz, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yzzz, tr_yzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_yyz_xxxx[i] = 2.0 * tr_y_xxxx[i] - 4.0 * tr_yz_xxxxz[i] * tke_0 - 4.0 * tr_yzz_xxxx[i] * tbe_0 - 2.0 * tr_yy_xxxxy[i] * tke_0 + 4.0 * tr_yyz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xxxxy[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxxx[i] * tbe_0 + 4.0 * tr_yyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xxxy[i] = 2.0 * tr_y_xxxy[i] - 4.0 * tr_yz_xxxyz[i] * tke_0 - 4.0 * tr_yzz_xxxy[i] * tbe_0 + tr_yy_xxx[i] - 2.0 * tr_yy_xxxyy[i] * tke_0 - 2.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_xxx[i] * tbe_0 + 4.0 * tr_yyzz_xxxyy[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxxy[i] * tbe_0 + 4.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xxxz[i] = 2.0 * tr_y_xxxz[i] + 2.0 * tr_yz_xxx[i] - 4.0 * tr_yz_xxxzz[i] * tke_0 - 4.0 * tr_yzz_xxxz[i] * tbe_0 - 2.0 * tr_yy_xxxyz[i] * tke_0 - 2.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxxz[i] * tbe_0 - 2.0 * tr_yyyz_xxx[i] * tbe_0 + 4.0 * tr_yyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xxyy[i] = 2.0 * tr_y_xxyy[i] - 4.0 * tr_yz_xxyyz[i] * tke_0 - 4.0 * tr_yzz_xxyy[i] * tbe_0 + 2.0 * tr_yy_xxy[i] - 2.0 * tr_yy_xxyyy[i] * tke_0 - 4.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xxy[i] * tbe_0 + 4.0 * tr_yyzz_xxyyy[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxyy[i] * tbe_0 + 4.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xxyz[i] = 2.0 * tr_y_xxyz[i] + 2.0 * tr_yz_xxy[i] - 4.0 * tr_yz_xxyzz[i] * tke_0 - 4.0 * tr_yzz_xxyz[i] * tbe_0 + tr_yy_xxz[i] - 2.0 * tr_yy_xxyyz[i] * tke_0 + tr_yyz_xx[i] - 2.0 * tr_yyz_xxzz[i] * tke_0 - 2.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_xxz[i] * tbe_0 + 4.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxyz[i] * tbe_0 - 2.0 * tr_yyyz_xxy[i] * tbe_0 + 4.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xxzz[i] = 2.0 * tr_y_xxzz[i] + 4.0 * tr_yz_xxz[i] - 4.0 * tr_yz_xxzzz[i] * tke_0 - 4.0 * tr_yzz_xxzz[i] * tbe_0 - 2.0 * tr_yy_xxyzz[i] * tke_0 - 4.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xxzz[i] * tbe_0 - 4.0 * tr_yyyz_xxz[i] * tbe_0 + 4.0 * tr_yyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xyyy[i] = 2.0 * tr_y_xyyy[i] - 4.0 * tr_yz_xyyyz[i] * tke_0 - 4.0 * tr_yzz_xyyy[i] * tbe_0 + 3.0 * tr_yy_xyy[i] - 2.0 * tr_yy_xyyyy[i] * tke_0 - 6.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_xyy[i] * tbe_0 + 4.0 * tr_yyzz_xyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xyyy[i] * tbe_0 + 4.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xyyz[i] = 2.0 * tr_y_xyyz[i] + 2.0 * tr_yz_xyy[i] - 4.0 * tr_yz_xyyzz[i] * tke_0 - 4.0 * tr_yzz_xyyz[i] * tbe_0 + 2.0 * tr_yy_xyz[i] - 2.0 * tr_yy_xyyyz[i] * tke_0 + 2.0 * tr_yyz_xy[i] - 4.0 * tr_yyz_xyzz[i] * tke_0 - 2.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyz[i] * tbe_0 + 4.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xyyz[i] * tbe_0 - 2.0 * tr_yyyz_xyy[i] * tbe_0 + 4.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xyzz[i] = 2.0 * tr_y_xyzz[i] + 4.0 * tr_yz_xyz[i] - 4.0 * tr_yz_xyzzz[i] * tke_0 - 4.0 * tr_yzz_xyzz[i] * tbe_0 + tr_yy_xzz[i] - 2.0 * tr_yy_xyyzz[i] * tke_0 + 2.0 * tr_yyz_xz[i] - 2.0 * tr_yyz_xzzz[i] * tke_0 - 4.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_xzz[i] * tbe_0 + 4.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xyzz[i] * tbe_0 - 4.0 * tr_yyyz_xyz[i] * tbe_0 + 4.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_xzzz[i] = 2.0 * tr_y_xzzz[i] + 6.0 * tr_yz_xzz[i] - 4.0 * tr_yz_xzzzz[i] * tke_0 - 4.0 * tr_yzz_xzzz[i] * tbe_0 - 2.0 * tr_yy_xyzzz[i] * tke_0 - 6.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_xzzz[i] * tbe_0 - 6.0 * tr_yyyz_xzz[i] * tbe_0 + 4.0 * tr_yyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_yyyy[i] = 2.0 * tr_y_yyyy[i] - 4.0 * tr_yz_yyyyz[i] * tke_0 - 4.0 * tr_yzz_yyyy[i] * tbe_0 + 4.0 * tr_yy_yyy[i] - 2.0 * tr_yy_yyyyy[i] * tke_0 - 8.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_yyy[i] * tbe_0 + 4.0 * tr_yyzz_yyyyy[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_yyyy[i] * tbe_0 + 4.0 * tr_yyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_yyyz[i] = 2.0 * tr_y_yyyz[i] + 2.0 * tr_yz_yyy[i] - 4.0 * tr_yz_yyyzz[i] * tke_0 - 4.0 * tr_yzz_yyyz[i] * tbe_0 + 3.0 * tr_yy_yyz[i] - 2.0 * tr_yy_yyyyz[i] * tke_0 + 3.0 * tr_yyz_yy[i] - 6.0 * tr_yyz_yyzz[i] * tke_0 - 2.0 * tr_yyz_yyyy[i] * tke_0 + 4.0 * tr_yyz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_yyzz_yyz[i] * tbe_0 + 4.0 * tr_yyzz_yyyyz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_yyyz[i] * tbe_0 - 2.0 * tr_yyyz_yyy[i] * tbe_0 + 4.0 * tr_yyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_yyzz[i] = 2.0 * tr_y_yyzz[i] + 4.0 * tr_yz_yyz[i] - 4.0 * tr_yz_yyzzz[i] * tke_0 - 4.0 * tr_yzz_yyzz[i] * tbe_0 + 2.0 * tr_yy_yzz[i] - 2.0 * tr_yy_yyyzz[i] * tke_0 + 4.0 * tr_yyz_yz[i] - 4.0 * tr_yyz_yzzz[i] * tke_0 - 4.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_yzz[i] * tbe_0 + 4.0 * tr_yyzz_yyyzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_yyzz[i] * tbe_0 - 4.0 * tr_yyyz_yyz[i] * tbe_0 + 4.0 * tr_yyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_yzzz[i] = 2.0 * tr_y_yzzz[i] + 6.0 * tr_yz_yzz[i] - 4.0 * tr_yz_yzzzz[i] * tke_0 - 4.0 * tr_yzz_yzzz[i] * tbe_0 + tr_yy_zzz[i] - 2.0 * tr_yy_yyzzz[i] * tke_0 + 3.0 * tr_yyz_zz[i] - 2.0 * tr_yyz_zzzz[i] * tke_0 - 6.0 * tr_yyz_yyzz[i] * tke_0 + 4.0 * tr_yyz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yyzz_zzz[i] * tbe_0 + 4.0 * tr_yyzz_yyzzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_yzzz[i] * tbe_0 - 6.0 * tr_yyyz_yzz[i] * tbe_0 + 4.0 * tr_yyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yyz_zzzz[i] = 2.0 * tr_y_zzzz[i] + 8.0 * tr_yz_zzz[i] - 4.0 * tr_yz_zzzzz[i] * tke_0 - 4.0 * tr_yzz_zzzz[i] * tbe_0 - 2.0 * tr_yy_yzzzz[i] * tke_0 - 8.0 * tr_yyz_yzzz[i] * tke_0 + 4.0 * tr_yyz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yyzz_yzzzz[i] * tbe_0 * tke_0 - 2.0 * tr_yyy_zzzz[i] * tbe_0 - 8.0 * tr_yyyz_zzz[i] * tbe_0 + 4.0 * tr_yyyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 720-735 components of targeted buffer : FG

    auto tr_0_0_yz_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 720);

    auto tr_0_0_yz_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 721);

    auto tr_0_0_yz_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 722);

    auto tr_0_0_yz_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 723);

    auto tr_0_0_yz_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 724);

    auto tr_0_0_yz_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 725);

    auto tr_0_0_yz_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 726);

    auto tr_0_0_yz_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 727);

    auto tr_0_0_yz_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 728);

    auto tr_0_0_yz_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 729);

    auto tr_0_0_yz_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 730);

    auto tr_0_0_yz_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 731);

    auto tr_0_0_yz_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 732);

    auto tr_0_0_yz_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 733);

    auto tr_0_0_yz_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 734);

    #pragma omp simd aligned(tr_0_0_yz_yzz_xxxx, tr_0_0_yz_yzz_xxxy, tr_0_0_yz_yzz_xxxz, tr_0_0_yz_yzz_xxyy, tr_0_0_yz_yzz_xxyz, tr_0_0_yz_yzz_xxzz, tr_0_0_yz_yzz_xyyy, tr_0_0_yz_yzz_xyyz, tr_0_0_yz_yzz_xyzz, tr_0_0_yz_yzz_xzzz, tr_0_0_yz_yzz_yyyy, tr_0_0_yz_yzz_yyyz, tr_0_0_yz_yzz_yyzz, tr_0_0_yz_yzz_yzzz, tr_0_0_yz_yzz_zzzz, tr_yyz_xxxx, tr_yyz_xxxy, tr_yyz_xxxz, tr_yyz_xxyy, tr_yyz_xxyz, tr_yyz_xxzz, tr_yyz_xyyy, tr_yyz_xyyz, tr_yyz_xyzz, tr_yyz_xzzz, tr_yyz_yyyy, tr_yyz_yyyz, tr_yyz_yyzz, tr_yyz_yzzz, tr_yyz_zzzz, tr_yyzz_xxx, tr_yyzz_xxxxz, tr_yyzz_xxxyz, tr_yyzz_xxxzz, tr_yyzz_xxy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xxzzz, tr_yyzz_xyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_xzzzz, tr_yyzz_yyy, tr_yyzz_yyyyz, tr_yyzz_yyyzz, tr_yyzz_yyz, tr_yyzz_yyzzz, tr_yyzz_yzz, tr_yyzz_yzzzz, tr_yyzz_zzz, tr_yyzz_zzzzz, tr_yyzzz_xxxx, tr_yyzzz_xxxy, tr_yyzzz_xxxz, tr_yyzzz_xxyy, tr_yyzzz_xxyz, tr_yyzzz_xxzz, tr_yyzzz_xyyy, tr_yyzzz_xyyz, tr_yyzzz_xyzz, tr_yyzzz_xzzz, tr_yyzzz_yyyy, tr_yyzzz_yyyz, tr_yyzzz_yyzz, tr_yyzzz_yzzz, tr_yyzzz_zzzz, tr_yz_xxx, tr_yz_xxxxy, tr_yz_xxxyy, tr_yz_xxxyz, tr_yz_xxy, tr_yz_xxyyy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xyy, tr_yz_xyyyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_yyy, tr_yz_yyyyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_yzz_xx, tr_yzz_xxxxyz, tr_yzz_xxxy, tr_yzz_xxxyyz, tr_yzz_xxxyzz, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyyyz, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxyzzz, tr_yzz_xxzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyyyz, tr_yzz_xyyyzz, tr_yzz_xyyz, tr_yzz_xyyzzz, tr_yzz_xyzz, tr_yzz_xyzzzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_yy, tr_yzz_yyyy, tr_yzz_yyyyyz, tr_yzz_yyyyzz, tr_yzz_yyyz, tr_yzz_yyyzzz, tr_yzz_yyzz, tr_yzz_yyzzzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_yzzzzz, tr_yzz_zz, tr_yzz_zzzz, tr_yzzz_xxx, tr_yzzz_xxxxy, tr_yzzz_xxxyy, tr_yzzz_xxxyz, tr_yzzz_xxy, tr_yzzz_xxyyy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xyy, tr_yzzz_xyyyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_yyy, tr_yzzz_yyyyy, tr_yzzz_yyyyz, tr_yzzz_yyyzz, tr_yzzz_yyz, tr_yzzz_yyzzz, tr_yzzz_yzz, tr_yzzz_yzzzz, tr_yzzz_zzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, tr_zz_xxx, tr_zz_xxxxz, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, tr_zz_zzzzz, tr_zzz_xxxx, tr_zzz_xxxy, tr_zzz_xxxz, tr_zzz_xxyy, tr_zzz_xxyz, tr_zzz_xxzz, tr_zzz_xyyy, tr_zzz_xyyz, tr_zzz_xyzz, tr_zzz_xzzz, tr_zzz_yyyy, tr_zzz_yyyz, tr_zzz_yyzz, tr_zzz_yzzz, tr_zzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_yzz_xxxx[i] = 2.0 * tr_z_xxxx[i] - 2.0 * tr_zz_xxxxz[i] * tke_0 - 2.0 * tr_zzz_xxxx[i] * tbe_0 - 4.0 * tr_yz_xxxxy[i] * tke_0 + 4.0 * tr_yzz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xxxxy[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxxx[i] * tbe_0 + 4.0 * tr_yyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xxxy[i] = 2.0 * tr_z_xxxy[i] - 2.0 * tr_zz_xxxyz[i] * tke_0 - 2.0 * tr_zzz_xxxy[i] * tbe_0 + 2.0 * tr_yz_xxx[i] - 4.0 * tr_yz_xxxyy[i] * tke_0 - 2.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_xxx[i] * tbe_0 + 4.0 * tr_yzzz_xxxyy[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxxy[i] * tbe_0 + 4.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xxxz[i] = 2.0 * tr_z_xxxz[i] + tr_zz_xxx[i] - 2.0 * tr_zz_xxxzz[i] * tke_0 - 2.0 * tr_zzz_xxxz[i] * tbe_0 - 4.0 * tr_yz_xxxyz[i] * tke_0 - 2.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxxz[i] * tbe_0 - 2.0 * tr_yyzz_xxx[i] * tbe_0 + 4.0 * tr_yyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xxyy[i] = 2.0 * tr_z_xxyy[i] - 2.0 * tr_zz_xxyyz[i] * tke_0 - 2.0 * tr_zzz_xxyy[i] * tbe_0 + 4.0 * tr_yz_xxy[i] - 4.0 * tr_yz_xxyyy[i] * tke_0 - 4.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xxy[i] * tbe_0 + 4.0 * tr_yzzz_xxyyy[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxyy[i] * tbe_0 + 4.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xxyz[i] = 2.0 * tr_z_xxyz[i] + tr_zz_xxy[i] - 2.0 * tr_zz_xxyzz[i] * tke_0 - 2.0 * tr_zzz_xxyz[i] * tbe_0 + 2.0 * tr_yz_xxz[i] - 4.0 * tr_yz_xxyyz[i] * tke_0 + tr_yzz_xx[i] - 2.0 * tr_yzz_xxzz[i] * tke_0 - 2.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_xxz[i] * tbe_0 + 4.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxyz[i] * tbe_0 - 2.0 * tr_yyzz_xxy[i] * tbe_0 + 4.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xxzz[i] = 2.0 * tr_z_xxzz[i] + 2.0 * tr_zz_xxz[i] - 2.0 * tr_zz_xxzzz[i] * tke_0 - 2.0 * tr_zzz_xxzz[i] * tbe_0 - 4.0 * tr_yz_xxyzz[i] * tke_0 - 4.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xxzz[i] * tbe_0 - 4.0 * tr_yyzz_xxz[i] * tbe_0 + 4.0 * tr_yyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xyyy[i] = 2.0 * tr_z_xyyy[i] - 2.0 * tr_zz_xyyyz[i] * tke_0 - 2.0 * tr_zzz_xyyy[i] * tbe_0 + 6.0 * tr_yz_xyy[i] - 4.0 * tr_yz_xyyyy[i] * tke_0 - 6.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_xyy[i] * tbe_0 + 4.0 * tr_yzzz_xyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xyyy[i] * tbe_0 + 4.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xyyz[i] = 2.0 * tr_z_xyyz[i] + tr_zz_xyy[i] - 2.0 * tr_zz_xyyzz[i] * tke_0 - 2.0 * tr_zzz_xyyz[i] * tbe_0 + 4.0 * tr_yz_xyz[i] - 4.0 * tr_yz_xyyyz[i] * tke_0 + 2.0 * tr_yzz_xy[i] - 4.0 * tr_yzz_xyzz[i] * tke_0 - 2.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyz[i] * tbe_0 + 4.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xyyz[i] * tbe_0 - 2.0 * tr_yyzz_xyy[i] * tbe_0 + 4.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xyzz[i] = 2.0 * tr_z_xyzz[i] + 2.0 * tr_zz_xyz[i] - 2.0 * tr_zz_xyzzz[i] * tke_0 - 2.0 * tr_zzz_xyzz[i] * tbe_0 + 2.0 * tr_yz_xzz[i] - 4.0 * tr_yz_xyyzz[i] * tke_0 + 2.0 * tr_yzz_xz[i] - 2.0 * tr_yzz_xzzz[i] * tke_0 - 4.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_xzz[i] * tbe_0 + 4.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xyzz[i] * tbe_0 - 4.0 * tr_yyzz_xyz[i] * tbe_0 + 4.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_xzzz[i] = 2.0 * tr_z_xzzz[i] + 3.0 * tr_zz_xzz[i] - 2.0 * tr_zz_xzzzz[i] * tke_0 - 2.0 * tr_zzz_xzzz[i] * tbe_0 - 4.0 * tr_yz_xyzzz[i] * tke_0 - 6.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_xzzz[i] * tbe_0 - 6.0 * tr_yyzz_xzz[i] * tbe_0 + 4.0 * tr_yyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_yyyy[i] = 2.0 * tr_z_yyyy[i] - 2.0 * tr_zz_yyyyz[i] * tke_0 - 2.0 * tr_zzz_yyyy[i] * tbe_0 + 8.0 * tr_yz_yyy[i] - 4.0 * tr_yz_yyyyy[i] * tke_0 - 8.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_yyy[i] * tbe_0 + 4.0 * tr_yzzz_yyyyy[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_yyyy[i] * tbe_0 + 4.0 * tr_yyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_yyyz[i] = 2.0 * tr_z_yyyz[i] + tr_zz_yyy[i] - 2.0 * tr_zz_yyyzz[i] * tke_0 - 2.0 * tr_zzz_yyyz[i] * tbe_0 + 6.0 * tr_yz_yyz[i] - 4.0 * tr_yz_yyyyz[i] * tke_0 + 3.0 * tr_yzz_yy[i] - 6.0 * tr_yzz_yyzz[i] * tke_0 - 2.0 * tr_yzz_yyyy[i] * tke_0 + 4.0 * tr_yzz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_yzzz_yyz[i] * tbe_0 + 4.0 * tr_yzzz_yyyyz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_yyyz[i] * tbe_0 - 2.0 * tr_yyzz_yyy[i] * tbe_0 + 4.0 * tr_yyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_yyzz[i] = 2.0 * tr_z_yyzz[i] + 2.0 * tr_zz_yyz[i] - 2.0 * tr_zz_yyzzz[i] * tke_0 - 2.0 * tr_zzz_yyzz[i] * tbe_0 + 4.0 * tr_yz_yzz[i] - 4.0 * tr_yz_yyyzz[i] * tke_0 + 4.0 * tr_yzz_yz[i] - 4.0 * tr_yzz_yzzz[i] * tke_0 - 4.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_yzz[i] * tbe_0 + 4.0 * tr_yzzz_yyyzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_yyzz[i] * tbe_0 - 4.0 * tr_yyzz_yyz[i] * tbe_0 + 4.0 * tr_yyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_yzzz[i] = 2.0 * tr_z_yzzz[i] + 3.0 * tr_zz_yzz[i] - 2.0 * tr_zz_yzzzz[i] * tke_0 - 2.0 * tr_zzz_yzzz[i] * tbe_0 + 2.0 * tr_yz_zzz[i] - 4.0 * tr_yz_yyzzz[i] * tke_0 + 3.0 * tr_yzz_zz[i] - 2.0 * tr_yzz_zzzz[i] * tke_0 - 6.0 * tr_yzz_yyzz[i] * tke_0 + 4.0 * tr_yzz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_yzzz_zzz[i] * tbe_0 + 4.0 * tr_yzzz_yyzzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_yzzz[i] * tbe_0 - 6.0 * tr_yyzz_yzz[i] * tbe_0 + 4.0 * tr_yyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_yzz_zzzz[i] = 2.0 * tr_z_zzzz[i] + 4.0 * tr_zz_zzz[i] - 2.0 * tr_zz_zzzzz[i] * tke_0 - 2.0 * tr_zzz_zzzz[i] * tbe_0 - 4.0 * tr_yz_yzzzz[i] * tke_0 - 8.0 * tr_yzz_yzzz[i] * tke_0 + 4.0 * tr_yzz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_yzzz_yzzzz[i] * tbe_0 * tke_0 - 4.0 * tr_yyz_zzzz[i] * tbe_0 - 8.0 * tr_yyzz_zzz[i] * tbe_0 + 4.0 * tr_yyzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 735-750 components of targeted buffer : FG

    auto tr_0_0_yz_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 735);

    auto tr_0_0_yz_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 736);

    auto tr_0_0_yz_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 737);

    auto tr_0_0_yz_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 738);

    auto tr_0_0_yz_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 739);

    auto tr_0_0_yz_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 740);

    auto tr_0_0_yz_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 741);

    auto tr_0_0_yz_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 742);

    auto tr_0_0_yz_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 743);

    auto tr_0_0_yz_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 744);

    auto tr_0_0_yz_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 745);

    auto tr_0_0_yz_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 746);

    auto tr_0_0_yz_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 747);

    auto tr_0_0_yz_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 748);

    auto tr_0_0_yz_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 749);

    #pragma omp simd aligned(tr_0_0_yz_zzz_xxxx, tr_0_0_yz_zzz_xxxy, tr_0_0_yz_zzz_xxxz, tr_0_0_yz_zzz_xxyy, tr_0_0_yz_zzz_xxyz, tr_0_0_yz_zzz_xxzz, tr_0_0_yz_zzz_xyyy, tr_0_0_yz_zzz_xyyz, tr_0_0_yz_zzz_xyzz, tr_0_0_yz_zzz_xzzz, tr_0_0_yz_zzz_yyyy, tr_0_0_yz_zzz_yyyz, tr_0_0_yz_zzz_yyzz, tr_0_0_yz_zzz_yzzz, tr_0_0_yz_zzz_zzzz, tr_yzz_xxxx, tr_yzz_xxxy, tr_yzz_xxxz, tr_yzz_xxyy, tr_yzz_xxyz, tr_yzz_xxzz, tr_yzz_xyyy, tr_yzz_xyyz, tr_yzz_xyzz, tr_yzz_xzzz, tr_yzz_yyyy, tr_yzz_yyyz, tr_yzz_yyzz, tr_yzz_yzzz, tr_yzz_zzzz, tr_yzzz_xxx, tr_yzzz_xxxxz, tr_yzzz_xxxyz, tr_yzzz_xxxzz, tr_yzzz_xxy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xxzzz, tr_yzzz_xyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_xzzzz, tr_yzzz_yyy, tr_yzzz_yyyyz, tr_yzzz_yyyzz, tr_yzzz_yyz, tr_yzzz_yyzzz, tr_yzzz_yzz, tr_yzzz_yzzzz, tr_yzzz_zzz, tr_yzzz_zzzzz, tr_yzzzz_xxxx, tr_yzzzz_xxxy, tr_yzzzz_xxxz, tr_yzzzz_xxyy, tr_yzzzz_xxyz, tr_yzzzz_xxzz, tr_yzzzz_xyyy, tr_yzzzz_xyyz, tr_yzzzz_xyzz, tr_yzzzz_xzzz, tr_yzzzz_yyyy, tr_yzzzz_yyyz, tr_yzzzz_yyzz, tr_yzzzz_yzzz, tr_yzzzz_zzzz, tr_zz_xxx, tr_zz_xxxxy, tr_zz_xxxyy, tr_zz_xxxyz, tr_zz_xxy, tr_zz_xxyyy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xyy, tr_zz_xyyyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_yyy, tr_zz_yyyyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, tr_zzz_xx, tr_zzz_xxxxyz, tr_zzz_xxxy, tr_zzz_xxxyyz, tr_zzz_xxxyzz, tr_zzz_xxxz, tr_zzz_xxyy, tr_zzz_xxyyyz, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxyzzz, tr_zzz_xxzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyyyz, tr_zzz_xyyyzz, tr_zzz_xyyz, tr_zzz_xyyzzz, tr_zzz_xyzz, tr_zzz_xyzzzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_yy, tr_zzz_yyyy, tr_zzz_yyyyyz, tr_zzz_yyyyzz, tr_zzz_yyyz, tr_zzz_yyyzzz, tr_zzz_yyzz, tr_zzz_yyzzzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_yzzzzz, tr_zzz_zz, tr_zzz_zzzz, tr_zzzz_xxx, tr_zzzz_xxxxy, tr_zzzz_xxxyy, tr_zzzz_xxxyz, tr_zzzz_xxy, tr_zzzz_xxyyy, tr_zzzz_xxyyz, tr_zzzz_xxyzz, tr_zzzz_xxz, tr_zzzz_xyy, tr_zzzz_xyyyy, tr_zzzz_xyyyz, tr_zzzz_xyyzz, tr_zzzz_xyz, tr_zzzz_xyzzz, tr_zzzz_xzz, tr_zzzz_yyy, tr_zzzz_yyyyy, tr_zzzz_yyyyz, tr_zzzz_yyyzz, tr_zzzz_yyz, tr_zzzz_yyzzz, tr_zzzz_yzz, tr_zzzz_yzzzz, tr_zzzz_zzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_yz_zzz_xxxx[i] = -6.0 * tr_zz_xxxxy[i] * tke_0 + 4.0 * tr_zzz_xxxxyz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xxxxy[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxxx[i] * tbe_0 + 4.0 * tr_yzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xxxy[i] = 3.0 * tr_zz_xxx[i] - 6.0 * tr_zz_xxxyy[i] * tke_0 - 2.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxyyz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_xxx[i] * tbe_0 + 4.0 * tr_zzzz_xxxyy[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxxy[i] * tbe_0 + 4.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xxxz[i] = -6.0 * tr_zz_xxxyz[i] * tke_0 - 2.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxyzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xxxyz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxxz[i] * tbe_0 - 2.0 * tr_yzzz_xxx[i] * tbe_0 + 4.0 * tr_yzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xxyy[i] = 6.0 * tr_zz_xxy[i] - 6.0 * tr_zz_xxyyy[i] * tke_0 - 4.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyyyz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xxy[i] * tbe_0 + 4.0 * tr_zzzz_xxyyy[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxyy[i] * tbe_0 + 4.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xxyz[i] = 3.0 * tr_zz_xxz[i] - 6.0 * tr_zz_xxyyz[i] * tke_0 + tr_zzz_xx[i] - 2.0 * tr_zzz_xxzz[i] * tke_0 - 2.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_xxz[i] * tbe_0 + 4.0 * tr_zzzz_xxyyz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxyz[i] * tbe_0 - 2.0 * tr_yzzz_xxy[i] * tbe_0 + 4.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xxzz[i] = -6.0 * tr_zz_xxyzz[i] * tke_0 - 4.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xxyzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xxzz[i] * tbe_0 - 4.0 * tr_yzzz_xxz[i] * tbe_0 + 4.0 * tr_yzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xyyy[i] = 9.0 * tr_zz_xyy[i] - 6.0 * tr_zz_xyyyy[i] * tke_0 - 6.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyyyz[i] * tke_0 * tke_0 - 6.0 * tr_zzzz_xyy[i] * tbe_0 + 4.0 * tr_zzzz_xyyyy[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xyyy[i] * tbe_0 + 4.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xyyz[i] = 6.0 * tr_zz_xyz[i] - 6.0 * tr_zz_xyyyz[i] * tke_0 + 2.0 * tr_zzz_xy[i] - 4.0 * tr_zzz_xyzz[i] * tke_0 - 2.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xyz[i] * tbe_0 + 4.0 * tr_zzzz_xyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xyyz[i] * tbe_0 - 2.0 * tr_yzzz_xyy[i] * tbe_0 + 4.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xyzz[i] = 3.0 * tr_zz_xzz[i] - 6.0 * tr_zz_xyyzz[i] * tke_0 + 2.0 * tr_zzz_xz[i] - 2.0 * tr_zzz_xzzz[i] * tke_0 - 4.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyzzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_xzz[i] * tbe_0 + 4.0 * tr_zzzz_xyyzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xyzz[i] * tbe_0 - 4.0 * tr_yzzz_xyz[i] * tbe_0 + 4.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_xzzz[i] = -6.0 * tr_zz_xyzzz[i] * tke_0 - 6.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xyzzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_xyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_xzzz[i] * tbe_0 - 6.0 * tr_yzzz_xzz[i] * tbe_0 + 4.0 * tr_yzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_yyyy[i] = 12.0 * tr_zz_yyy[i] - 6.0 * tr_zz_yyyyy[i] * tke_0 - 8.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_yyyyyz[i] * tke_0 * tke_0 - 8.0 * tr_zzzz_yyy[i] * tbe_0 + 4.0 * tr_zzzz_yyyyy[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_yyyy[i] * tbe_0 + 4.0 * tr_yzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_yyyz[i] = 9.0 * tr_zz_yyz[i] - 6.0 * tr_zz_yyyyz[i] * tke_0 + 3.0 * tr_zzz_yy[i] - 6.0 * tr_zzz_yyzz[i] * tke_0 - 2.0 * tr_zzz_yyyy[i] * tke_0 + 4.0 * tr_zzz_yyyyzz[i] * tke_0 * tke_0 - 6.0 * tr_zzzz_yyz[i] * tbe_0 + 4.0 * tr_zzzz_yyyyz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_yyyz[i] * tbe_0 - 2.0 * tr_yzzz_yyy[i] * tbe_0 + 4.0 * tr_yzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_yyzz[i] = 6.0 * tr_zz_yzz[i] - 6.0 * tr_zz_yyyzz[i] * tke_0 + 4.0 * tr_zzz_yz[i] - 4.0 * tr_zzz_yzzz[i] * tke_0 - 4.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_yzz[i] * tbe_0 + 4.0 * tr_zzzz_yyyzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_yyzz[i] * tbe_0 - 4.0 * tr_yzzz_yyz[i] * tbe_0 + 4.0 * tr_yzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_yzzz[i] = 3.0 * tr_zz_zzz[i] - 6.0 * tr_zz_yyzzz[i] * tke_0 + 3.0 * tr_zzz_zz[i] - 2.0 * tr_zzz_zzzz[i] * tke_0 - 6.0 * tr_zzz_yyzz[i] * tke_0 + 4.0 * tr_zzz_yyzzzz[i] * tke_0 * tke_0 - 2.0 * tr_zzzz_zzz[i] * tbe_0 + 4.0 * tr_zzzz_yyzzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_yzzz[i] * tbe_0 - 6.0 * tr_yzzz_yzz[i] * tbe_0 + 4.0 * tr_yzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_yz_zzz_zzzz[i] = -6.0 * tr_zz_yzzzz[i] * tke_0 - 8.0 * tr_zzz_yzzz[i] * tke_0 + 4.0 * tr_zzz_yzzzzz[i] * tke_0 * tke_0 + 4.0 * tr_zzzz_yzzzz[i] * tbe_0 * tke_0 - 6.0 * tr_yzz_zzzz[i] * tbe_0 - 8.0 * tr_yzzz_zzz[i] * tbe_0 + 4.0 * tr_yzzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 750-765 components of targeted buffer : FG

    auto tr_0_0_zz_xxx_xxxx = pbuffer.data(idx_op_geom_020_fg + 750);

    auto tr_0_0_zz_xxx_xxxy = pbuffer.data(idx_op_geom_020_fg + 751);

    auto tr_0_0_zz_xxx_xxxz = pbuffer.data(idx_op_geom_020_fg + 752);

    auto tr_0_0_zz_xxx_xxyy = pbuffer.data(idx_op_geom_020_fg + 753);

    auto tr_0_0_zz_xxx_xxyz = pbuffer.data(idx_op_geom_020_fg + 754);

    auto tr_0_0_zz_xxx_xxzz = pbuffer.data(idx_op_geom_020_fg + 755);

    auto tr_0_0_zz_xxx_xyyy = pbuffer.data(idx_op_geom_020_fg + 756);

    auto tr_0_0_zz_xxx_xyyz = pbuffer.data(idx_op_geom_020_fg + 757);

    auto tr_0_0_zz_xxx_xyzz = pbuffer.data(idx_op_geom_020_fg + 758);

    auto tr_0_0_zz_xxx_xzzz = pbuffer.data(idx_op_geom_020_fg + 759);

    auto tr_0_0_zz_xxx_yyyy = pbuffer.data(idx_op_geom_020_fg + 760);

    auto tr_0_0_zz_xxx_yyyz = pbuffer.data(idx_op_geom_020_fg + 761);

    auto tr_0_0_zz_xxx_yyzz = pbuffer.data(idx_op_geom_020_fg + 762);

    auto tr_0_0_zz_xxx_yzzz = pbuffer.data(idx_op_geom_020_fg + 763);

    auto tr_0_0_zz_xxx_zzzz = pbuffer.data(idx_op_geom_020_fg + 764);

    #pragma omp simd aligned(tr_0_0_zz_xxx_xxxx, tr_0_0_zz_xxx_xxxy, tr_0_0_zz_xxx_xxxz, tr_0_0_zz_xxx_xxyy, tr_0_0_zz_xxx_xxyz, tr_0_0_zz_xxx_xxzz, tr_0_0_zz_xxx_xyyy, tr_0_0_zz_xxx_xyyz, tr_0_0_zz_xxx_xyzz, tr_0_0_zz_xxx_xzzz, tr_0_0_zz_xxx_yyyy, tr_0_0_zz_xxx_yyyz, tr_0_0_zz_xxx_yyzz, tr_0_0_zz_xxx_yzzz, tr_0_0_zz_xxx_zzzz, tr_xxx_xx, tr_xxx_xxxx, tr_xxx_xxxxzz, tr_xxx_xxxy, tr_xxx_xxxyzz, tr_xxx_xxxz, tr_xxx_xxxzzz, tr_xxx_xxyy, tr_xxx_xxyyzz, tr_xxx_xxyz, tr_xxx_xxyzzz, tr_xxx_xxzz, tr_xxx_xxzzzz, tr_xxx_xy, tr_xxx_xyyy, tr_xxx_xyyyzz, tr_xxx_xyyz, tr_xxx_xyyzzz, tr_xxx_xyzz, tr_xxx_xyzzzz, tr_xxx_xz, tr_xxx_xzzz, tr_xxx_xzzzzz, tr_xxx_yy, tr_xxx_yyyy, tr_xxx_yyyyzz, tr_xxx_yyyz, tr_xxx_yyyzzz, tr_xxx_yyzz, tr_xxx_yyzzzz, tr_xxx_yz, tr_xxx_yzzz, tr_xxx_yzzzzz, tr_xxx_zz, tr_xxx_zzzz, tr_xxx_zzzzzz, tr_xxxz_xxx, tr_xxxz_xxxxz, tr_xxxz_xxxyz, tr_xxxz_xxxzz, tr_xxxz_xxy, tr_xxxz_xxyyz, tr_xxxz_xxyzz, tr_xxxz_xxz, tr_xxxz_xxzzz, tr_xxxz_xyy, tr_xxxz_xyyyz, tr_xxxz_xyyzz, tr_xxxz_xyz, tr_xxxz_xyzzz, tr_xxxz_xzz, tr_xxxz_xzzzz, tr_xxxz_yyy, tr_xxxz_yyyyz, tr_xxxz_yyyzz, tr_xxxz_yyz, tr_xxxz_yyzzz, tr_xxxz_yzz, tr_xxxz_yzzzz, tr_xxxz_zzz, tr_xxxz_zzzzz, tr_xxxzz_xxxx, tr_xxxzz_xxxy, tr_xxxzz_xxxz, tr_xxxzz_xxyy, tr_xxxzz_xxyz, tr_xxxzz_xxzz, tr_xxxzz_xyyy, tr_xxxzz_xyyz, tr_xxxzz_xyzz, tr_xxxzz_xzzz, tr_xxxzz_yyyy, tr_xxxzz_yyyz, tr_xxxzz_yyzz, tr_xxxzz_yzzz, tr_xxxzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xxx_xxxx[i] = -2.0 * tr_xxx_xxxx[i] * tbe_0 - 2.0 * tr_xxx_xxxx[i] * tke_0 + 4.0 * tr_xxx_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xxxy[i] = -2.0 * tr_xxx_xxxy[i] * tbe_0 - 2.0 * tr_xxx_xxxy[i] * tke_0 + 4.0 * tr_xxx_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xxxz[i] = -2.0 * tr_xxx_xxxz[i] * tbe_0 - 6.0 * tr_xxx_xxxz[i] * tke_0 + 4.0 * tr_xxx_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xxx[i] * tbe_0 + 8.0 * tr_xxxz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xxyy[i] = -2.0 * tr_xxx_xxyy[i] * tbe_0 - 2.0 * tr_xxx_xxyy[i] * tke_0 + 4.0 * tr_xxx_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xxyz[i] = -2.0 * tr_xxx_xxyz[i] * tbe_0 - 6.0 * tr_xxx_xxyz[i] * tke_0 + 4.0 * tr_xxx_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xxy[i] * tbe_0 + 8.0 * tr_xxxz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xxzz[i] = 2.0 * tr_xxx_xx[i] - 2.0 * tr_xxx_xxzz[i] * tbe_0 - 10.0 * tr_xxx_xxzz[i] * tke_0 + 4.0 * tr_xxx_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xxz[i] * tbe_0 + 8.0 * tr_xxxz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xyyy[i] = -2.0 * tr_xxx_xyyy[i] * tbe_0 - 2.0 * tr_xxx_xyyy[i] * tke_0 + 4.0 * tr_xxx_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xyyz[i] = -2.0 * tr_xxx_xyyz[i] * tbe_0 - 6.0 * tr_xxx_xyyz[i] * tke_0 + 4.0 * tr_xxx_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_xyy[i] * tbe_0 + 8.0 * tr_xxxz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xyzz[i] = 2.0 * tr_xxx_xy[i] - 2.0 * tr_xxx_xyzz[i] * tbe_0 - 10.0 * tr_xxx_xyzz[i] * tke_0 + 4.0 * tr_xxx_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_xyz[i] * tbe_0 + 8.0 * tr_xxxz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_xzzz[i] = 6.0 * tr_xxx_xz[i] - 2.0 * tr_xxx_xzzz[i] * tbe_0 - 14.0 * tr_xxx_xzzz[i] * tke_0 + 4.0 * tr_xxx_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxxz_xzz[i] * tbe_0 + 8.0 * tr_xxxz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_yyyy[i] = -2.0 * tr_xxx_yyyy[i] * tbe_0 - 2.0 * tr_xxx_yyyy[i] * tke_0 + 4.0 * tr_xxx_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxxz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_yyyz[i] = -2.0 * tr_xxx_yyyz[i] * tbe_0 - 6.0 * tr_xxx_yyyz[i] * tke_0 + 4.0 * tr_xxx_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxxz_yyy[i] * tbe_0 + 8.0 * tr_xxxz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_yyzz[i] = 2.0 * tr_xxx_yy[i] - 2.0 * tr_xxx_yyzz[i] * tbe_0 - 10.0 * tr_xxx_yyzz[i] * tke_0 + 4.0 * tr_xxx_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxxz_yyz[i] * tbe_0 + 8.0 * tr_xxxz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_yzzz[i] = 6.0 * tr_xxx_yz[i] - 2.0 * tr_xxx_yzzz[i] * tbe_0 - 14.0 * tr_xxx_yzzz[i] * tke_0 + 4.0 * tr_xxx_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxxz_yzz[i] * tbe_0 + 8.0 * tr_xxxz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxx_zzzz[i] = 12.0 * tr_xxx_zz[i] - 2.0 * tr_xxx_zzzz[i] * tbe_0 - 18.0 * tr_xxx_zzzz[i] * tke_0 + 4.0 * tr_xxx_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xxxz_zzz[i] * tbe_0 + 8.0 * tr_xxxz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxxzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 765-780 components of targeted buffer : FG

    auto tr_0_0_zz_xxy_xxxx = pbuffer.data(idx_op_geom_020_fg + 765);

    auto tr_0_0_zz_xxy_xxxy = pbuffer.data(idx_op_geom_020_fg + 766);

    auto tr_0_0_zz_xxy_xxxz = pbuffer.data(idx_op_geom_020_fg + 767);

    auto tr_0_0_zz_xxy_xxyy = pbuffer.data(idx_op_geom_020_fg + 768);

    auto tr_0_0_zz_xxy_xxyz = pbuffer.data(idx_op_geom_020_fg + 769);

    auto tr_0_0_zz_xxy_xxzz = pbuffer.data(idx_op_geom_020_fg + 770);

    auto tr_0_0_zz_xxy_xyyy = pbuffer.data(idx_op_geom_020_fg + 771);

    auto tr_0_0_zz_xxy_xyyz = pbuffer.data(idx_op_geom_020_fg + 772);

    auto tr_0_0_zz_xxy_xyzz = pbuffer.data(idx_op_geom_020_fg + 773);

    auto tr_0_0_zz_xxy_xzzz = pbuffer.data(idx_op_geom_020_fg + 774);

    auto tr_0_0_zz_xxy_yyyy = pbuffer.data(idx_op_geom_020_fg + 775);

    auto tr_0_0_zz_xxy_yyyz = pbuffer.data(idx_op_geom_020_fg + 776);

    auto tr_0_0_zz_xxy_yyzz = pbuffer.data(idx_op_geom_020_fg + 777);

    auto tr_0_0_zz_xxy_yzzz = pbuffer.data(idx_op_geom_020_fg + 778);

    auto tr_0_0_zz_xxy_zzzz = pbuffer.data(idx_op_geom_020_fg + 779);

    #pragma omp simd aligned(tr_0_0_zz_xxy_xxxx, tr_0_0_zz_xxy_xxxy, tr_0_0_zz_xxy_xxxz, tr_0_0_zz_xxy_xxyy, tr_0_0_zz_xxy_xxyz, tr_0_0_zz_xxy_xxzz, tr_0_0_zz_xxy_xyyy, tr_0_0_zz_xxy_xyyz, tr_0_0_zz_xxy_xyzz, tr_0_0_zz_xxy_xzzz, tr_0_0_zz_xxy_yyyy, tr_0_0_zz_xxy_yyyz, tr_0_0_zz_xxy_yyzz, tr_0_0_zz_xxy_yzzz, tr_0_0_zz_xxy_zzzz, tr_xxy_xx, tr_xxy_xxxx, tr_xxy_xxxxzz, tr_xxy_xxxy, tr_xxy_xxxyzz, tr_xxy_xxxz, tr_xxy_xxxzzz, tr_xxy_xxyy, tr_xxy_xxyyzz, tr_xxy_xxyz, tr_xxy_xxyzzz, tr_xxy_xxzz, tr_xxy_xxzzzz, tr_xxy_xy, tr_xxy_xyyy, tr_xxy_xyyyzz, tr_xxy_xyyz, tr_xxy_xyyzzz, tr_xxy_xyzz, tr_xxy_xyzzzz, tr_xxy_xz, tr_xxy_xzzz, tr_xxy_xzzzzz, tr_xxy_yy, tr_xxy_yyyy, tr_xxy_yyyyzz, tr_xxy_yyyz, tr_xxy_yyyzzz, tr_xxy_yyzz, tr_xxy_yyzzzz, tr_xxy_yz, tr_xxy_yzzz, tr_xxy_yzzzzz, tr_xxy_zz, tr_xxy_zzzz, tr_xxy_zzzzzz, tr_xxyz_xxx, tr_xxyz_xxxxz, tr_xxyz_xxxyz, tr_xxyz_xxxzz, tr_xxyz_xxy, tr_xxyz_xxyyz, tr_xxyz_xxyzz, tr_xxyz_xxz, tr_xxyz_xxzzz, tr_xxyz_xyy, tr_xxyz_xyyyz, tr_xxyz_xyyzz, tr_xxyz_xyz, tr_xxyz_xyzzz, tr_xxyz_xzz, tr_xxyz_xzzzz, tr_xxyz_yyy, tr_xxyz_yyyyz, tr_xxyz_yyyzz, tr_xxyz_yyz, tr_xxyz_yyzzz, tr_xxyz_yzz, tr_xxyz_yzzzz, tr_xxyz_zzz, tr_xxyz_zzzzz, tr_xxyzz_xxxx, tr_xxyzz_xxxy, tr_xxyzz_xxxz, tr_xxyzz_xxyy, tr_xxyzz_xxyz, tr_xxyzz_xxzz, tr_xxyzz_xyyy, tr_xxyzz_xyyz, tr_xxyzz_xyzz, tr_xxyzz_xzzz, tr_xxyzz_yyyy, tr_xxyzz_yyyz, tr_xxyzz_yyzz, tr_xxyzz_yzzz, tr_xxyzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xxy_xxxx[i] = -2.0 * tr_xxy_xxxx[i] * tbe_0 - 2.0 * tr_xxy_xxxx[i] * tke_0 + 4.0 * tr_xxy_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xxxy[i] = -2.0 * tr_xxy_xxxy[i] * tbe_0 - 2.0 * tr_xxy_xxxy[i] * tke_0 + 4.0 * tr_xxy_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xxxz[i] = -2.0 * tr_xxy_xxxz[i] * tbe_0 - 6.0 * tr_xxy_xxxz[i] * tke_0 + 4.0 * tr_xxy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xxx[i] * tbe_0 + 8.0 * tr_xxyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xxyy[i] = -2.0 * tr_xxy_xxyy[i] * tbe_0 - 2.0 * tr_xxy_xxyy[i] * tke_0 + 4.0 * tr_xxy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xxyz[i] = -2.0 * tr_xxy_xxyz[i] * tbe_0 - 6.0 * tr_xxy_xxyz[i] * tke_0 + 4.0 * tr_xxy_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xxy[i] * tbe_0 + 8.0 * tr_xxyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xxzz[i] = 2.0 * tr_xxy_xx[i] - 2.0 * tr_xxy_xxzz[i] * tbe_0 - 10.0 * tr_xxy_xxzz[i] * tke_0 + 4.0 * tr_xxy_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xxz[i] * tbe_0 + 8.0 * tr_xxyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xyyy[i] = -2.0 * tr_xxy_xyyy[i] * tbe_0 - 2.0 * tr_xxy_xyyy[i] * tke_0 + 4.0 * tr_xxy_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xyyz[i] = -2.0 * tr_xxy_xyyz[i] * tbe_0 - 6.0 * tr_xxy_xyyz[i] * tke_0 + 4.0 * tr_xxy_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_xyy[i] * tbe_0 + 8.0 * tr_xxyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xyzz[i] = 2.0 * tr_xxy_xy[i] - 2.0 * tr_xxy_xyzz[i] * tbe_0 - 10.0 * tr_xxy_xyzz[i] * tke_0 + 4.0 * tr_xxy_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_xyz[i] * tbe_0 + 8.0 * tr_xxyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_xzzz[i] = 6.0 * tr_xxy_xz[i] - 2.0 * tr_xxy_xzzz[i] * tbe_0 - 14.0 * tr_xxy_xzzz[i] * tke_0 + 4.0 * tr_xxy_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_xzz[i] * tbe_0 + 8.0 * tr_xxyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_yyyy[i] = -2.0 * tr_xxy_yyyy[i] * tbe_0 - 2.0 * tr_xxy_yyyy[i] * tke_0 + 4.0 * tr_xxy_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_yyyz[i] = -2.0 * tr_xxy_yyyz[i] * tbe_0 - 6.0 * tr_xxy_yyyz[i] * tke_0 + 4.0 * tr_xxy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxyz_yyy[i] * tbe_0 + 8.0 * tr_xxyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_yyzz[i] = 2.0 * tr_xxy_yy[i] - 2.0 * tr_xxy_yyzz[i] * tbe_0 - 10.0 * tr_xxy_yyzz[i] * tke_0 + 4.0 * tr_xxy_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxyz_yyz[i] * tbe_0 + 8.0 * tr_xxyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_yzzz[i] = 6.0 * tr_xxy_yz[i] - 2.0 * tr_xxy_yzzz[i] * tbe_0 - 14.0 * tr_xxy_yzzz[i] * tke_0 + 4.0 * tr_xxy_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxyz_yzz[i] * tbe_0 + 8.0 * tr_xxyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxy_zzzz[i] = 12.0 * tr_xxy_zz[i] - 2.0 * tr_xxy_zzzz[i] * tbe_0 - 18.0 * tr_xxy_zzzz[i] * tke_0 + 4.0 * tr_xxy_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xxyz_zzz[i] * tbe_0 + 8.0 * tr_xxyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 780-795 components of targeted buffer : FG

    auto tr_0_0_zz_xxz_xxxx = pbuffer.data(idx_op_geom_020_fg + 780);

    auto tr_0_0_zz_xxz_xxxy = pbuffer.data(idx_op_geom_020_fg + 781);

    auto tr_0_0_zz_xxz_xxxz = pbuffer.data(idx_op_geom_020_fg + 782);

    auto tr_0_0_zz_xxz_xxyy = pbuffer.data(idx_op_geom_020_fg + 783);

    auto tr_0_0_zz_xxz_xxyz = pbuffer.data(idx_op_geom_020_fg + 784);

    auto tr_0_0_zz_xxz_xxzz = pbuffer.data(idx_op_geom_020_fg + 785);

    auto tr_0_0_zz_xxz_xyyy = pbuffer.data(idx_op_geom_020_fg + 786);

    auto tr_0_0_zz_xxz_xyyz = pbuffer.data(idx_op_geom_020_fg + 787);

    auto tr_0_0_zz_xxz_xyzz = pbuffer.data(idx_op_geom_020_fg + 788);

    auto tr_0_0_zz_xxz_xzzz = pbuffer.data(idx_op_geom_020_fg + 789);

    auto tr_0_0_zz_xxz_yyyy = pbuffer.data(idx_op_geom_020_fg + 790);

    auto tr_0_0_zz_xxz_yyyz = pbuffer.data(idx_op_geom_020_fg + 791);

    auto tr_0_0_zz_xxz_yyzz = pbuffer.data(idx_op_geom_020_fg + 792);

    auto tr_0_0_zz_xxz_yzzz = pbuffer.data(idx_op_geom_020_fg + 793);

    auto tr_0_0_zz_xxz_zzzz = pbuffer.data(idx_op_geom_020_fg + 794);

    #pragma omp simd aligned(tr_0_0_zz_xxz_xxxx, tr_0_0_zz_xxz_xxxy, tr_0_0_zz_xxz_xxxz, tr_0_0_zz_xxz_xxyy, tr_0_0_zz_xxz_xxyz, tr_0_0_zz_xxz_xxzz, tr_0_0_zz_xxz_xyyy, tr_0_0_zz_xxz_xyyz, tr_0_0_zz_xxz_xyzz, tr_0_0_zz_xxz_xzzz, tr_0_0_zz_xxz_yyyy, tr_0_0_zz_xxz_yyyz, tr_0_0_zz_xxz_yyzz, tr_0_0_zz_xxz_yzzz, tr_0_0_zz_xxz_zzzz, tr_xx_xxx, tr_xx_xxxxz, tr_xx_xxxyz, tr_xx_xxxzz, tr_xx_xxy, tr_xx_xxyyz, tr_xx_xxyzz, tr_xx_xxz, tr_xx_xxzzz, tr_xx_xyy, tr_xx_xyyyz, tr_xx_xyyzz, tr_xx_xyz, tr_xx_xyzzz, tr_xx_xzz, tr_xx_xzzzz, tr_xx_yyy, tr_xx_yyyyz, tr_xx_yyyzz, tr_xx_yyz, tr_xx_yyzzz, tr_xx_yzz, tr_xx_yzzzz, tr_xx_zzz, tr_xx_zzzzz, tr_xxz_xx, tr_xxz_xxxx, tr_xxz_xxxxzz, tr_xxz_xxxy, tr_xxz_xxxyzz, tr_xxz_xxxz, tr_xxz_xxxzzz, tr_xxz_xxyy, tr_xxz_xxyyzz, tr_xxz_xxyz, tr_xxz_xxyzzz, tr_xxz_xxzz, tr_xxz_xxzzzz, tr_xxz_xy, tr_xxz_xyyy, tr_xxz_xyyyzz, tr_xxz_xyyz, tr_xxz_xyyzzz, tr_xxz_xyzz, tr_xxz_xyzzzz, tr_xxz_xz, tr_xxz_xzzz, tr_xxz_xzzzzz, tr_xxz_yy, tr_xxz_yyyy, tr_xxz_yyyyzz, tr_xxz_yyyz, tr_xxz_yyyzzz, tr_xxz_yyzz, tr_xxz_yyzzzz, tr_xxz_yz, tr_xxz_yzzz, tr_xxz_yzzzzz, tr_xxz_zz, tr_xxz_zzzz, tr_xxz_zzzzzz, tr_xxzz_xxx, tr_xxzz_xxxxz, tr_xxzz_xxxyz, tr_xxzz_xxxzz, tr_xxzz_xxy, tr_xxzz_xxyyz, tr_xxzz_xxyzz, tr_xxzz_xxz, tr_xxzz_xxzzz, tr_xxzz_xyy, tr_xxzz_xyyyz, tr_xxzz_xyyzz, tr_xxzz_xyz, tr_xxzz_xyzzz, tr_xxzz_xzz, tr_xxzz_xzzzz, tr_xxzz_yyy, tr_xxzz_yyyyz, tr_xxzz_yyyzz, tr_xxzz_yyz, tr_xxzz_yyzzz, tr_xxzz_yzz, tr_xxzz_yzzzz, tr_xxzz_zzz, tr_xxzz_zzzzz, tr_xxzzz_xxxx, tr_xxzzz_xxxy, tr_xxzzz_xxxz, tr_xxzzz_xxyy, tr_xxzzz_xxyz, tr_xxzzz_xxzz, tr_xxzzz_xyyy, tr_xxzzz_xyyz, tr_xxzzz_xyzz, tr_xxzzz_xzzz, tr_xxzzz_yyyy, tr_xxzzz_yyyz, tr_xxzzz_yyzz, tr_xxzzz_yzzz, tr_xxzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xxz_xxxx[i] = -4.0 * tr_xx_xxxxz[i] * tke_0 - 6.0 * tr_xxz_xxxx[i] * tbe_0 - 2.0 * tr_xxz_xxxx[i] * tke_0 + 4.0 * tr_xxz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xxxy[i] = -4.0 * tr_xx_xxxyz[i] * tke_0 - 6.0 * tr_xxz_xxxy[i] * tbe_0 - 2.0 * tr_xxz_xxxy[i] * tke_0 + 4.0 * tr_xxz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xxxz[i] = 2.0 * tr_xx_xxx[i] - 4.0 * tr_xx_xxxzz[i] * tke_0 - 6.0 * tr_xxz_xxxz[i] * tbe_0 - 6.0 * tr_xxz_xxxz[i] * tke_0 + 4.0 * tr_xxz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xxx[i] * tbe_0 + 8.0 * tr_xxzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xxyy[i] = -4.0 * tr_xx_xxyyz[i] * tke_0 - 6.0 * tr_xxz_xxyy[i] * tbe_0 - 2.0 * tr_xxz_xxyy[i] * tke_0 + 4.0 * tr_xxz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xxyz[i] = 2.0 * tr_xx_xxy[i] - 4.0 * tr_xx_xxyzz[i] * tke_0 - 6.0 * tr_xxz_xxyz[i] * tbe_0 - 6.0 * tr_xxz_xxyz[i] * tke_0 + 4.0 * tr_xxz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xxy[i] * tbe_0 + 8.0 * tr_xxzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xxzz[i] = 4.0 * tr_xx_xxz[i] - 4.0 * tr_xx_xxzzz[i] * tke_0 + 2.0 * tr_xxz_xx[i] - 6.0 * tr_xxz_xxzz[i] * tbe_0 - 10.0 * tr_xxz_xxzz[i] * tke_0 + 4.0 * tr_xxz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xxz[i] * tbe_0 + 8.0 * tr_xxzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xyyy[i] = -4.0 * tr_xx_xyyyz[i] * tke_0 - 6.0 * tr_xxz_xyyy[i] * tbe_0 - 2.0 * tr_xxz_xyyy[i] * tke_0 + 4.0 * tr_xxz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xyyz[i] = 2.0 * tr_xx_xyy[i] - 4.0 * tr_xx_xyyzz[i] * tke_0 - 6.0 * tr_xxz_xyyz[i] * tbe_0 - 6.0 * tr_xxz_xyyz[i] * tke_0 + 4.0 * tr_xxz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_xyy[i] * tbe_0 + 8.0 * tr_xxzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xyzz[i] = 4.0 * tr_xx_xyz[i] - 4.0 * tr_xx_xyzzz[i] * tke_0 + 2.0 * tr_xxz_xy[i] - 6.0 * tr_xxz_xyzz[i] * tbe_0 - 10.0 * tr_xxz_xyzz[i] * tke_0 + 4.0 * tr_xxz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_xyz[i] * tbe_0 + 8.0 * tr_xxzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_xzzz[i] = 6.0 * tr_xx_xzz[i] - 4.0 * tr_xx_xzzzz[i] * tke_0 + 6.0 * tr_xxz_xz[i] - 6.0 * tr_xxz_xzzz[i] * tbe_0 - 14.0 * tr_xxz_xzzz[i] * tke_0 + 4.0 * tr_xxz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxzz_xzz[i] * tbe_0 + 8.0 * tr_xxzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_yyyy[i] = -4.0 * tr_xx_yyyyz[i] * tke_0 - 6.0 * tr_xxz_yyyy[i] * tbe_0 - 2.0 * tr_xxz_yyyy[i] * tke_0 + 4.0 * tr_xxz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xxzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_yyyz[i] = 2.0 * tr_xx_yyy[i] - 4.0 * tr_xx_yyyzz[i] * tke_0 - 6.0 * tr_xxz_yyyz[i] * tbe_0 - 6.0 * tr_xxz_yyyz[i] * tke_0 + 4.0 * tr_xxz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xxzz_yyy[i] * tbe_0 + 8.0 * tr_xxzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_yyzz[i] = 4.0 * tr_xx_yyz[i] - 4.0 * tr_xx_yyzzz[i] * tke_0 + 2.0 * tr_xxz_yy[i] - 6.0 * tr_xxz_yyzz[i] * tbe_0 - 10.0 * tr_xxz_yyzz[i] * tke_0 + 4.0 * tr_xxz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xxzz_yyz[i] * tbe_0 + 8.0 * tr_xxzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_yzzz[i] = 6.0 * tr_xx_yzz[i] - 4.0 * tr_xx_yzzzz[i] * tke_0 + 6.0 * tr_xxz_yz[i] - 6.0 * tr_xxz_yzzz[i] * tbe_0 - 14.0 * tr_xxz_yzzz[i] * tke_0 + 4.0 * tr_xxz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xxzz_yzz[i] * tbe_0 + 8.0 * tr_xxzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xxz_zzzz[i] = 8.0 * tr_xx_zzz[i] - 4.0 * tr_xx_zzzzz[i] * tke_0 + 12.0 * tr_xxz_zz[i] - 6.0 * tr_xxz_zzzz[i] * tbe_0 - 18.0 * tr_xxz_zzzz[i] * tke_0 + 4.0 * tr_xxz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xxzz_zzz[i] * tbe_0 + 8.0 * tr_xxzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xxzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 795-810 components of targeted buffer : FG

    auto tr_0_0_zz_xyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 795);

    auto tr_0_0_zz_xyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 796);

    auto tr_0_0_zz_xyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 797);

    auto tr_0_0_zz_xyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 798);

    auto tr_0_0_zz_xyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 799);

    auto tr_0_0_zz_xyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 800);

    auto tr_0_0_zz_xyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 801);

    auto tr_0_0_zz_xyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 802);

    auto tr_0_0_zz_xyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 803);

    auto tr_0_0_zz_xyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 804);

    auto tr_0_0_zz_xyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 805);

    auto tr_0_0_zz_xyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 806);

    auto tr_0_0_zz_xyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 807);

    auto tr_0_0_zz_xyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 808);

    auto tr_0_0_zz_xyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 809);

    #pragma omp simd aligned(tr_0_0_zz_xyy_xxxx, tr_0_0_zz_xyy_xxxy, tr_0_0_zz_xyy_xxxz, tr_0_0_zz_xyy_xxyy, tr_0_0_zz_xyy_xxyz, tr_0_0_zz_xyy_xxzz, tr_0_0_zz_xyy_xyyy, tr_0_0_zz_xyy_xyyz, tr_0_0_zz_xyy_xyzz, tr_0_0_zz_xyy_xzzz, tr_0_0_zz_xyy_yyyy, tr_0_0_zz_xyy_yyyz, tr_0_0_zz_xyy_yyzz, tr_0_0_zz_xyy_yzzz, tr_0_0_zz_xyy_zzzz, tr_xyy_xx, tr_xyy_xxxx, tr_xyy_xxxxzz, tr_xyy_xxxy, tr_xyy_xxxyzz, tr_xyy_xxxz, tr_xyy_xxxzzz, tr_xyy_xxyy, tr_xyy_xxyyzz, tr_xyy_xxyz, tr_xyy_xxyzzz, tr_xyy_xxzz, tr_xyy_xxzzzz, tr_xyy_xy, tr_xyy_xyyy, tr_xyy_xyyyzz, tr_xyy_xyyz, tr_xyy_xyyzzz, tr_xyy_xyzz, tr_xyy_xyzzzz, tr_xyy_xz, tr_xyy_xzzz, tr_xyy_xzzzzz, tr_xyy_yy, tr_xyy_yyyy, tr_xyy_yyyyzz, tr_xyy_yyyz, tr_xyy_yyyzzz, tr_xyy_yyzz, tr_xyy_yyzzzz, tr_xyy_yz, tr_xyy_yzzz, tr_xyy_yzzzzz, tr_xyy_zz, tr_xyy_zzzz, tr_xyy_zzzzzz, tr_xyyz_xxx, tr_xyyz_xxxxz, tr_xyyz_xxxyz, tr_xyyz_xxxzz, tr_xyyz_xxy, tr_xyyz_xxyyz, tr_xyyz_xxyzz, tr_xyyz_xxz, tr_xyyz_xxzzz, tr_xyyz_xyy, tr_xyyz_xyyyz, tr_xyyz_xyyzz, tr_xyyz_xyz, tr_xyyz_xyzzz, tr_xyyz_xzz, tr_xyyz_xzzzz, tr_xyyz_yyy, tr_xyyz_yyyyz, tr_xyyz_yyyzz, tr_xyyz_yyz, tr_xyyz_yyzzz, tr_xyyz_yzz, tr_xyyz_yzzzz, tr_xyyz_zzz, tr_xyyz_zzzzz, tr_xyyzz_xxxx, tr_xyyzz_xxxy, tr_xyyzz_xxxz, tr_xyyzz_xxyy, tr_xyyzz_xxyz, tr_xyyzz_xxzz, tr_xyyzz_xyyy, tr_xyyzz_xyyz, tr_xyyzz_xyzz, tr_xyyzz_xzzz, tr_xyyzz_yyyy, tr_xyyzz_yyyz, tr_xyyzz_yyzz, tr_xyyzz_yzzz, tr_xyyzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xyy_xxxx[i] = -2.0 * tr_xyy_xxxx[i] * tbe_0 - 2.0 * tr_xyy_xxxx[i] * tke_0 + 4.0 * tr_xyy_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xxxy[i] = -2.0 * tr_xyy_xxxy[i] * tbe_0 - 2.0 * tr_xyy_xxxy[i] * tke_0 + 4.0 * tr_xyy_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xxxz[i] = -2.0 * tr_xyy_xxxz[i] * tbe_0 - 6.0 * tr_xyy_xxxz[i] * tke_0 + 4.0 * tr_xyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xxx[i] * tbe_0 + 8.0 * tr_xyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xxyy[i] = -2.0 * tr_xyy_xxyy[i] * tbe_0 - 2.0 * tr_xyy_xxyy[i] * tke_0 + 4.0 * tr_xyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xxyz[i] = -2.0 * tr_xyy_xxyz[i] * tbe_0 - 6.0 * tr_xyy_xxyz[i] * tke_0 + 4.0 * tr_xyy_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xxy[i] * tbe_0 + 8.0 * tr_xyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xxzz[i] = 2.0 * tr_xyy_xx[i] - 2.0 * tr_xyy_xxzz[i] * tbe_0 - 10.0 * tr_xyy_xxzz[i] * tke_0 + 4.0 * tr_xyy_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xxz[i] * tbe_0 + 8.0 * tr_xyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xyyy[i] = -2.0 * tr_xyy_xyyy[i] * tbe_0 - 2.0 * tr_xyy_xyyy[i] * tke_0 + 4.0 * tr_xyy_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xyyz[i] = -2.0 * tr_xyy_xyyz[i] * tbe_0 - 6.0 * tr_xyy_xyyz[i] * tke_0 + 4.0 * tr_xyy_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_xyy[i] * tbe_0 + 8.0 * tr_xyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xyzz[i] = 2.0 * tr_xyy_xy[i] - 2.0 * tr_xyy_xyzz[i] * tbe_0 - 10.0 * tr_xyy_xyzz[i] * tke_0 + 4.0 * tr_xyy_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_xyz[i] * tbe_0 + 8.0 * tr_xyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_xzzz[i] = 6.0 * tr_xyy_xz[i] - 2.0 * tr_xyy_xzzz[i] * tbe_0 - 14.0 * tr_xyy_xzzz[i] * tke_0 + 4.0 * tr_xyy_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_xzz[i] * tbe_0 + 8.0 * tr_xyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_yyyy[i] = -2.0 * tr_xyy_yyyy[i] * tbe_0 - 2.0 * tr_xyy_yyyy[i] * tke_0 + 4.0 * tr_xyy_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_yyyz[i] = -2.0 * tr_xyy_yyyz[i] * tbe_0 - 6.0 * tr_xyy_yyyz[i] * tke_0 + 4.0 * tr_xyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyyz_yyy[i] * tbe_0 + 8.0 * tr_xyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_yyzz[i] = 2.0 * tr_xyy_yy[i] - 2.0 * tr_xyy_yyzz[i] * tbe_0 - 10.0 * tr_xyy_yyzz[i] * tke_0 + 4.0 * tr_xyy_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyyz_yyz[i] * tbe_0 + 8.0 * tr_xyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_yzzz[i] = 6.0 * tr_xyy_yz[i] - 2.0 * tr_xyy_yzzz[i] * tbe_0 - 14.0 * tr_xyy_yzzz[i] * tke_0 + 4.0 * tr_xyy_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xyyz_yzz[i] * tbe_0 + 8.0 * tr_xyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyy_zzzz[i] = 12.0 * tr_xyy_zz[i] - 2.0 * tr_xyy_zzzz[i] * tbe_0 - 18.0 * tr_xyy_zzzz[i] * tke_0 + 4.0 * tr_xyy_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xyyz_zzz[i] * tbe_0 + 8.0 * tr_xyyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 810-825 components of targeted buffer : FG

    auto tr_0_0_zz_xyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 810);

    auto tr_0_0_zz_xyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 811);

    auto tr_0_0_zz_xyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 812);

    auto tr_0_0_zz_xyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 813);

    auto tr_0_0_zz_xyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 814);

    auto tr_0_0_zz_xyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 815);

    auto tr_0_0_zz_xyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 816);

    auto tr_0_0_zz_xyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 817);

    auto tr_0_0_zz_xyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 818);

    auto tr_0_0_zz_xyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 819);

    auto tr_0_0_zz_xyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 820);

    auto tr_0_0_zz_xyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 821);

    auto tr_0_0_zz_xyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 822);

    auto tr_0_0_zz_xyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 823);

    auto tr_0_0_zz_xyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 824);

    #pragma omp simd aligned(tr_0_0_zz_xyz_xxxx, tr_0_0_zz_xyz_xxxy, tr_0_0_zz_xyz_xxxz, tr_0_0_zz_xyz_xxyy, tr_0_0_zz_xyz_xxyz, tr_0_0_zz_xyz_xxzz, tr_0_0_zz_xyz_xyyy, tr_0_0_zz_xyz_xyyz, tr_0_0_zz_xyz_xyzz, tr_0_0_zz_xyz_xzzz, tr_0_0_zz_xyz_yyyy, tr_0_0_zz_xyz_yyyz, tr_0_0_zz_xyz_yyzz, tr_0_0_zz_xyz_yzzz, tr_0_0_zz_xyz_zzzz, tr_xy_xxx, tr_xy_xxxxz, tr_xy_xxxyz, tr_xy_xxxzz, tr_xy_xxy, tr_xy_xxyyz, tr_xy_xxyzz, tr_xy_xxz, tr_xy_xxzzz, tr_xy_xyy, tr_xy_xyyyz, tr_xy_xyyzz, tr_xy_xyz, tr_xy_xyzzz, tr_xy_xzz, tr_xy_xzzzz, tr_xy_yyy, tr_xy_yyyyz, tr_xy_yyyzz, tr_xy_yyz, tr_xy_yyzzz, tr_xy_yzz, tr_xy_yzzzz, tr_xy_zzz, tr_xy_zzzzz, tr_xyz_xx, tr_xyz_xxxx, tr_xyz_xxxxzz, tr_xyz_xxxy, tr_xyz_xxxyzz, tr_xyz_xxxz, tr_xyz_xxxzzz, tr_xyz_xxyy, tr_xyz_xxyyzz, tr_xyz_xxyz, tr_xyz_xxyzzz, tr_xyz_xxzz, tr_xyz_xxzzzz, tr_xyz_xy, tr_xyz_xyyy, tr_xyz_xyyyzz, tr_xyz_xyyz, tr_xyz_xyyzzz, tr_xyz_xyzz, tr_xyz_xyzzzz, tr_xyz_xz, tr_xyz_xzzz, tr_xyz_xzzzzz, tr_xyz_yy, tr_xyz_yyyy, tr_xyz_yyyyzz, tr_xyz_yyyz, tr_xyz_yyyzzz, tr_xyz_yyzz, tr_xyz_yyzzzz, tr_xyz_yz, tr_xyz_yzzz, tr_xyz_yzzzzz, tr_xyz_zz, tr_xyz_zzzz, tr_xyz_zzzzzz, tr_xyzz_xxx, tr_xyzz_xxxxz, tr_xyzz_xxxyz, tr_xyzz_xxxzz, tr_xyzz_xxy, tr_xyzz_xxyyz, tr_xyzz_xxyzz, tr_xyzz_xxz, tr_xyzz_xxzzz, tr_xyzz_xyy, tr_xyzz_xyyyz, tr_xyzz_xyyzz, tr_xyzz_xyz, tr_xyzz_xyzzz, tr_xyzz_xzz, tr_xyzz_xzzzz, tr_xyzz_yyy, tr_xyzz_yyyyz, tr_xyzz_yyyzz, tr_xyzz_yyz, tr_xyzz_yyzzz, tr_xyzz_yzz, tr_xyzz_yzzzz, tr_xyzz_zzz, tr_xyzz_zzzzz, tr_xyzzz_xxxx, tr_xyzzz_xxxy, tr_xyzzz_xxxz, tr_xyzzz_xxyy, tr_xyzzz_xxyz, tr_xyzzz_xxzz, tr_xyzzz_xyyy, tr_xyzzz_xyyz, tr_xyzzz_xyzz, tr_xyzzz_xzzz, tr_xyzzz_yyyy, tr_xyzzz_yyyz, tr_xyzzz_yyzz, tr_xyzzz_yzzz, tr_xyzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xyz_xxxx[i] = -4.0 * tr_xy_xxxxz[i] * tke_0 - 6.0 * tr_xyz_xxxx[i] * tbe_0 - 2.0 * tr_xyz_xxxx[i] * tke_0 + 4.0 * tr_xyz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xxxy[i] = -4.0 * tr_xy_xxxyz[i] * tke_0 - 6.0 * tr_xyz_xxxy[i] * tbe_0 - 2.0 * tr_xyz_xxxy[i] * tke_0 + 4.0 * tr_xyz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xxxz[i] = 2.0 * tr_xy_xxx[i] - 4.0 * tr_xy_xxxzz[i] * tke_0 - 6.0 * tr_xyz_xxxz[i] * tbe_0 - 6.0 * tr_xyz_xxxz[i] * tke_0 + 4.0 * tr_xyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xxx[i] * tbe_0 + 8.0 * tr_xyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xxyy[i] = -4.0 * tr_xy_xxyyz[i] * tke_0 - 6.0 * tr_xyz_xxyy[i] * tbe_0 - 2.0 * tr_xyz_xxyy[i] * tke_0 + 4.0 * tr_xyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xxyz[i] = 2.0 * tr_xy_xxy[i] - 4.0 * tr_xy_xxyzz[i] * tke_0 - 6.0 * tr_xyz_xxyz[i] * tbe_0 - 6.0 * tr_xyz_xxyz[i] * tke_0 + 4.0 * tr_xyz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xxy[i] * tbe_0 + 8.0 * tr_xyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xxzz[i] = 4.0 * tr_xy_xxz[i] - 4.0 * tr_xy_xxzzz[i] * tke_0 + 2.0 * tr_xyz_xx[i] - 6.0 * tr_xyz_xxzz[i] * tbe_0 - 10.0 * tr_xyz_xxzz[i] * tke_0 + 4.0 * tr_xyz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xxz[i] * tbe_0 + 8.0 * tr_xyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xyyy[i] = -4.0 * tr_xy_xyyyz[i] * tke_0 - 6.0 * tr_xyz_xyyy[i] * tbe_0 - 2.0 * tr_xyz_xyyy[i] * tke_0 + 4.0 * tr_xyz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xyyz[i] = 2.0 * tr_xy_xyy[i] - 4.0 * tr_xy_xyyzz[i] * tke_0 - 6.0 * tr_xyz_xyyz[i] * tbe_0 - 6.0 * tr_xyz_xyyz[i] * tke_0 + 4.0 * tr_xyz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_xyy[i] * tbe_0 + 8.0 * tr_xyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xyzz[i] = 4.0 * tr_xy_xyz[i] - 4.0 * tr_xy_xyzzz[i] * tke_0 + 2.0 * tr_xyz_xy[i] - 6.0 * tr_xyz_xyzz[i] * tbe_0 - 10.0 * tr_xyz_xyzz[i] * tke_0 + 4.0 * tr_xyz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_xyz[i] * tbe_0 + 8.0 * tr_xyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_xzzz[i] = 6.0 * tr_xy_xzz[i] - 4.0 * tr_xy_xzzzz[i] * tke_0 + 6.0 * tr_xyz_xz[i] - 6.0 * tr_xyz_xzzz[i] * tbe_0 - 14.0 * tr_xyz_xzzz[i] * tke_0 + 4.0 * tr_xyz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_xzz[i] * tbe_0 + 8.0 * tr_xyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_yyyy[i] = -4.0 * tr_xy_yyyyz[i] * tke_0 - 6.0 * tr_xyz_yyyy[i] * tbe_0 - 2.0 * tr_xyz_yyyy[i] * tke_0 + 4.0 * tr_xyz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_yyyz[i] = 2.0 * tr_xy_yyy[i] - 4.0 * tr_xy_yyyzz[i] * tke_0 - 6.0 * tr_xyz_yyyz[i] * tbe_0 - 6.0 * tr_xyz_yyyz[i] * tke_0 + 4.0 * tr_xyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xyzz_yyy[i] * tbe_0 + 8.0 * tr_xyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_yyzz[i] = 4.0 * tr_xy_yyz[i] - 4.0 * tr_xy_yyzzz[i] * tke_0 + 2.0 * tr_xyz_yy[i] - 6.0 * tr_xyz_yyzz[i] * tbe_0 - 10.0 * tr_xyz_yyzz[i] * tke_0 + 4.0 * tr_xyz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xyzz_yyz[i] * tbe_0 + 8.0 * tr_xyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_yzzz[i] = 6.0 * tr_xy_yzz[i] - 4.0 * tr_xy_yzzzz[i] * tke_0 + 6.0 * tr_xyz_yz[i] - 6.0 * tr_xyz_yzzz[i] * tbe_0 - 14.0 * tr_xyz_yzzz[i] * tke_0 + 4.0 * tr_xyz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xyzz_yzz[i] * tbe_0 + 8.0 * tr_xyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xyz_zzzz[i] = 8.0 * tr_xy_zzz[i] - 4.0 * tr_xy_zzzzz[i] * tke_0 + 12.0 * tr_xyz_zz[i] - 6.0 * tr_xyz_zzzz[i] * tbe_0 - 18.0 * tr_xyz_zzzz[i] * tke_0 + 4.0 * tr_xyz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xyzz_zzz[i] * tbe_0 + 8.0 * tr_xyzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 825-840 components of targeted buffer : FG

    auto tr_0_0_zz_xzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 825);

    auto tr_0_0_zz_xzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 826);

    auto tr_0_0_zz_xzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 827);

    auto tr_0_0_zz_xzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 828);

    auto tr_0_0_zz_xzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 829);

    auto tr_0_0_zz_xzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 830);

    auto tr_0_0_zz_xzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 831);

    auto tr_0_0_zz_xzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 832);

    auto tr_0_0_zz_xzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 833);

    auto tr_0_0_zz_xzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 834);

    auto tr_0_0_zz_xzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 835);

    auto tr_0_0_zz_xzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 836);

    auto tr_0_0_zz_xzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 837);

    auto tr_0_0_zz_xzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 838);

    auto tr_0_0_zz_xzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 839);

    #pragma omp simd aligned(tr_0_0_zz_xzz_xxxx, tr_0_0_zz_xzz_xxxy, tr_0_0_zz_xzz_xxxz, tr_0_0_zz_xzz_xxyy, tr_0_0_zz_xzz_xxyz, tr_0_0_zz_xzz_xxzz, tr_0_0_zz_xzz_xyyy, tr_0_0_zz_xzz_xyyz, tr_0_0_zz_xzz_xyzz, tr_0_0_zz_xzz_xzzz, tr_0_0_zz_xzz_yyyy, tr_0_0_zz_xzz_yyyz, tr_0_0_zz_xzz_yyzz, tr_0_0_zz_xzz_yzzz, tr_0_0_zz_xzz_zzzz, tr_x_xxxx, tr_x_xxxy, tr_x_xxxz, tr_x_xxyy, tr_x_xxyz, tr_x_xxzz, tr_x_xyyy, tr_x_xyyz, tr_x_xyzz, tr_x_xzzz, tr_x_yyyy, tr_x_yyyz, tr_x_yyzz, tr_x_yzzz, tr_x_zzzz, tr_xz_xxx, tr_xz_xxxxz, tr_xz_xxxyz, tr_xz_xxxzz, tr_xz_xxy, tr_xz_xxyyz, tr_xz_xxyzz, tr_xz_xxz, tr_xz_xxzzz, tr_xz_xyy, tr_xz_xyyyz, tr_xz_xyyzz, tr_xz_xyz, tr_xz_xyzzz, tr_xz_xzz, tr_xz_xzzzz, tr_xz_yyy, tr_xz_yyyyz, tr_xz_yyyzz, tr_xz_yyz, tr_xz_yyzzz, tr_xz_yzz, tr_xz_yzzzz, tr_xz_zzz, tr_xz_zzzzz, tr_xzz_xx, tr_xzz_xxxx, tr_xzz_xxxxzz, tr_xzz_xxxy, tr_xzz_xxxyzz, tr_xzz_xxxz, tr_xzz_xxxzzz, tr_xzz_xxyy, tr_xzz_xxyyzz, tr_xzz_xxyz, tr_xzz_xxyzzz, tr_xzz_xxzz, tr_xzz_xxzzzz, tr_xzz_xy, tr_xzz_xyyy, tr_xzz_xyyyzz, tr_xzz_xyyz, tr_xzz_xyyzzz, tr_xzz_xyzz, tr_xzz_xyzzzz, tr_xzz_xz, tr_xzz_xzzz, tr_xzz_xzzzzz, tr_xzz_yy, tr_xzz_yyyy, tr_xzz_yyyyzz, tr_xzz_yyyz, tr_xzz_yyyzzz, tr_xzz_yyzz, tr_xzz_yyzzzz, tr_xzz_yz, tr_xzz_yzzz, tr_xzz_yzzzzz, tr_xzz_zz, tr_xzz_zzzz, tr_xzz_zzzzzz, tr_xzzz_xxx, tr_xzzz_xxxxz, tr_xzzz_xxxyz, tr_xzzz_xxxzz, tr_xzzz_xxy, tr_xzzz_xxyyz, tr_xzzz_xxyzz, tr_xzzz_xxz, tr_xzzz_xxzzz, tr_xzzz_xyy, tr_xzzz_xyyyz, tr_xzzz_xyyzz, tr_xzzz_xyz, tr_xzzz_xyzzz, tr_xzzz_xzz, tr_xzzz_xzzzz, tr_xzzz_yyy, tr_xzzz_yyyyz, tr_xzzz_yyyzz, tr_xzzz_yyz, tr_xzzz_yyzzz, tr_xzzz_yzz, tr_xzzz_yzzzz, tr_xzzz_zzz, tr_xzzz_zzzzz, tr_xzzzz_xxxx, tr_xzzzz_xxxy, tr_xzzzz_xxxz, tr_xzzzz_xxyy, tr_xzzzz_xxyz, tr_xzzzz_xxzz, tr_xzzzz_xyyy, tr_xzzzz_xyyz, tr_xzzzz_xyzz, tr_xzzzz_xzzz, tr_xzzzz_yyyy, tr_xzzzz_yyyz, tr_xzzzz_yyzz, tr_xzzzz_yzzz, tr_xzzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_xzz_xxxx[i] = 2.0 * tr_x_xxxx[i] - 8.0 * tr_xz_xxxxz[i] * tke_0 - 10.0 * tr_xzz_xxxx[i] * tbe_0 - 2.0 * tr_xzz_xxxx[i] * tke_0 + 4.0 * tr_xzz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xxxy[i] = 2.0 * tr_x_xxxy[i] - 8.0 * tr_xz_xxxyz[i] * tke_0 - 10.0 * tr_xzz_xxxy[i] * tbe_0 - 2.0 * tr_xzz_xxxy[i] * tke_0 + 4.0 * tr_xzz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xxxz[i] = 2.0 * tr_x_xxxz[i] + 4.0 * tr_xz_xxx[i] - 8.0 * tr_xz_xxxzz[i] * tke_0 - 10.0 * tr_xzz_xxxz[i] * tbe_0 - 6.0 * tr_xzz_xxxz[i] * tke_0 + 4.0 * tr_xzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xxx[i] * tbe_0 + 8.0 * tr_xzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xxyy[i] = 2.0 * tr_x_xxyy[i] - 8.0 * tr_xz_xxyyz[i] * tke_0 - 10.0 * tr_xzz_xxyy[i] * tbe_0 - 2.0 * tr_xzz_xxyy[i] * tke_0 + 4.0 * tr_xzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xxyz[i] = 2.0 * tr_x_xxyz[i] + 4.0 * tr_xz_xxy[i] - 8.0 * tr_xz_xxyzz[i] * tke_0 - 10.0 * tr_xzz_xxyz[i] * tbe_0 - 6.0 * tr_xzz_xxyz[i] * tke_0 + 4.0 * tr_xzz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xxy[i] * tbe_0 + 8.0 * tr_xzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xxzz[i] = 2.0 * tr_x_xxzz[i] + 8.0 * tr_xz_xxz[i] - 8.0 * tr_xz_xxzzz[i] * tke_0 + 2.0 * tr_xzz_xx[i] - 10.0 * tr_xzz_xxzz[i] * tbe_0 - 10.0 * tr_xzz_xxzz[i] * tke_0 + 4.0 * tr_xzz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xxz[i] * tbe_0 + 8.0 * tr_xzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xyyy[i] = 2.0 * tr_x_xyyy[i] - 8.0 * tr_xz_xyyyz[i] * tke_0 - 10.0 * tr_xzz_xyyy[i] * tbe_0 - 2.0 * tr_xzz_xyyy[i] * tke_0 + 4.0 * tr_xzz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xyyz[i] = 2.0 * tr_x_xyyz[i] + 4.0 * tr_xz_xyy[i] - 8.0 * tr_xz_xyyzz[i] * tke_0 - 10.0 * tr_xzz_xyyz[i] * tbe_0 - 6.0 * tr_xzz_xyyz[i] * tke_0 + 4.0 * tr_xzz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_xyy[i] * tbe_0 + 8.0 * tr_xzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xyzz[i] = 2.0 * tr_x_xyzz[i] + 8.0 * tr_xz_xyz[i] - 8.0 * tr_xz_xyzzz[i] * tke_0 + 2.0 * tr_xzz_xy[i] - 10.0 * tr_xzz_xyzz[i] * tbe_0 - 10.0 * tr_xzz_xyzz[i] * tke_0 + 4.0 * tr_xzz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_xyz[i] * tbe_0 + 8.0 * tr_xzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_xzzz[i] = 2.0 * tr_x_xzzz[i] + 12.0 * tr_xz_xzz[i] - 8.0 * tr_xz_xzzzz[i] * tke_0 + 6.0 * tr_xzz_xz[i] - 10.0 * tr_xzz_xzzz[i] * tbe_0 - 14.0 * tr_xzz_xzzz[i] * tke_0 + 4.0 * tr_xzz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xzzz_xzz[i] * tbe_0 + 8.0 * tr_xzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_yyyy[i] = 2.0 * tr_x_yyyy[i] - 8.0 * tr_xz_yyyyz[i] * tke_0 - 10.0 * tr_xzz_yyyy[i] * tbe_0 - 2.0 * tr_xzz_yyyy[i] * tke_0 + 4.0 * tr_xzz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_xzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_yyyz[i] = 2.0 * tr_x_yyyz[i] + 4.0 * tr_xz_yyy[i] - 8.0 * tr_xz_yyyzz[i] * tke_0 - 10.0 * tr_xzz_yyyz[i] * tbe_0 - 6.0 * tr_xzz_yyyz[i] * tke_0 + 4.0 * tr_xzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_xzzz_yyy[i] * tbe_0 + 8.0 * tr_xzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_yyzz[i] = 2.0 * tr_x_yyzz[i] + 8.0 * tr_xz_yyz[i] - 8.0 * tr_xz_yyzzz[i] * tke_0 + 2.0 * tr_xzz_yy[i] - 10.0 * tr_xzz_yyzz[i] * tbe_0 - 10.0 * tr_xzz_yyzz[i] * tke_0 + 4.0 * tr_xzz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_xzzz_yyz[i] * tbe_0 + 8.0 * tr_xzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_yzzz[i] = 2.0 * tr_x_yzzz[i] + 12.0 * tr_xz_yzz[i] - 8.0 * tr_xz_yzzzz[i] * tke_0 + 6.0 * tr_xzz_yz[i] - 10.0 * tr_xzz_yzzz[i] * tbe_0 - 14.0 * tr_xzz_yzzz[i] * tke_0 + 4.0 * tr_xzz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_xzzz_yzz[i] * tbe_0 + 8.0 * tr_xzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_xzz_zzzz[i] = 2.0 * tr_x_zzzz[i] + 16.0 * tr_xz_zzz[i] - 8.0 * tr_xz_zzzzz[i] * tke_0 + 12.0 * tr_xzz_zz[i] - 10.0 * tr_xzz_zzzz[i] * tbe_0 - 18.0 * tr_xzz_zzzz[i] * tke_0 + 4.0 * tr_xzz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_xzzz_zzz[i] * tbe_0 + 8.0 * tr_xzzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_xzzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 840-855 components of targeted buffer : FG

    auto tr_0_0_zz_yyy_xxxx = pbuffer.data(idx_op_geom_020_fg + 840);

    auto tr_0_0_zz_yyy_xxxy = pbuffer.data(idx_op_geom_020_fg + 841);

    auto tr_0_0_zz_yyy_xxxz = pbuffer.data(idx_op_geom_020_fg + 842);

    auto tr_0_0_zz_yyy_xxyy = pbuffer.data(idx_op_geom_020_fg + 843);

    auto tr_0_0_zz_yyy_xxyz = pbuffer.data(idx_op_geom_020_fg + 844);

    auto tr_0_0_zz_yyy_xxzz = pbuffer.data(idx_op_geom_020_fg + 845);

    auto tr_0_0_zz_yyy_xyyy = pbuffer.data(idx_op_geom_020_fg + 846);

    auto tr_0_0_zz_yyy_xyyz = pbuffer.data(idx_op_geom_020_fg + 847);

    auto tr_0_0_zz_yyy_xyzz = pbuffer.data(idx_op_geom_020_fg + 848);

    auto tr_0_0_zz_yyy_xzzz = pbuffer.data(idx_op_geom_020_fg + 849);

    auto tr_0_0_zz_yyy_yyyy = pbuffer.data(idx_op_geom_020_fg + 850);

    auto tr_0_0_zz_yyy_yyyz = pbuffer.data(idx_op_geom_020_fg + 851);

    auto tr_0_0_zz_yyy_yyzz = pbuffer.data(idx_op_geom_020_fg + 852);

    auto tr_0_0_zz_yyy_yzzz = pbuffer.data(idx_op_geom_020_fg + 853);

    auto tr_0_0_zz_yyy_zzzz = pbuffer.data(idx_op_geom_020_fg + 854);

    #pragma omp simd aligned(tr_0_0_zz_yyy_xxxx, tr_0_0_zz_yyy_xxxy, tr_0_0_zz_yyy_xxxz, tr_0_0_zz_yyy_xxyy, tr_0_0_zz_yyy_xxyz, tr_0_0_zz_yyy_xxzz, tr_0_0_zz_yyy_xyyy, tr_0_0_zz_yyy_xyyz, tr_0_0_zz_yyy_xyzz, tr_0_0_zz_yyy_xzzz, tr_0_0_zz_yyy_yyyy, tr_0_0_zz_yyy_yyyz, tr_0_0_zz_yyy_yyzz, tr_0_0_zz_yyy_yzzz, tr_0_0_zz_yyy_zzzz, tr_yyy_xx, tr_yyy_xxxx, tr_yyy_xxxxzz, tr_yyy_xxxy, tr_yyy_xxxyzz, tr_yyy_xxxz, tr_yyy_xxxzzz, tr_yyy_xxyy, tr_yyy_xxyyzz, tr_yyy_xxyz, tr_yyy_xxyzzz, tr_yyy_xxzz, tr_yyy_xxzzzz, tr_yyy_xy, tr_yyy_xyyy, tr_yyy_xyyyzz, tr_yyy_xyyz, tr_yyy_xyyzzz, tr_yyy_xyzz, tr_yyy_xyzzzz, tr_yyy_xz, tr_yyy_xzzz, tr_yyy_xzzzzz, tr_yyy_yy, tr_yyy_yyyy, tr_yyy_yyyyzz, tr_yyy_yyyz, tr_yyy_yyyzzz, tr_yyy_yyzz, tr_yyy_yyzzzz, tr_yyy_yz, tr_yyy_yzzz, tr_yyy_yzzzzz, tr_yyy_zz, tr_yyy_zzzz, tr_yyy_zzzzzz, tr_yyyz_xxx, tr_yyyz_xxxxz, tr_yyyz_xxxyz, tr_yyyz_xxxzz, tr_yyyz_xxy, tr_yyyz_xxyyz, tr_yyyz_xxyzz, tr_yyyz_xxz, tr_yyyz_xxzzz, tr_yyyz_xyy, tr_yyyz_xyyyz, tr_yyyz_xyyzz, tr_yyyz_xyz, tr_yyyz_xyzzz, tr_yyyz_xzz, tr_yyyz_xzzzz, tr_yyyz_yyy, tr_yyyz_yyyyz, tr_yyyz_yyyzz, tr_yyyz_yyz, tr_yyyz_yyzzz, tr_yyyz_yzz, tr_yyyz_yzzzz, tr_yyyz_zzz, tr_yyyz_zzzzz, tr_yyyzz_xxxx, tr_yyyzz_xxxy, tr_yyyzz_xxxz, tr_yyyzz_xxyy, tr_yyyzz_xxyz, tr_yyyzz_xxzz, tr_yyyzz_xyyy, tr_yyyzz_xyyz, tr_yyyzz_xyzz, tr_yyyzz_xzzz, tr_yyyzz_yyyy, tr_yyyzz_yyyz, tr_yyyzz_yyzz, tr_yyyzz_yzzz, tr_yyyzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_yyy_xxxx[i] = -2.0 * tr_yyy_xxxx[i] * tbe_0 - 2.0 * tr_yyy_xxxx[i] * tke_0 + 4.0 * tr_yyy_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xxxy[i] = -2.0 * tr_yyy_xxxy[i] * tbe_0 - 2.0 * tr_yyy_xxxy[i] * tke_0 + 4.0 * tr_yyy_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xxxz[i] = -2.0 * tr_yyy_xxxz[i] * tbe_0 - 6.0 * tr_yyy_xxxz[i] * tke_0 + 4.0 * tr_yyy_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xxx[i] * tbe_0 + 8.0 * tr_yyyz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xxyy[i] = -2.0 * tr_yyy_xxyy[i] * tbe_0 - 2.0 * tr_yyy_xxyy[i] * tke_0 + 4.0 * tr_yyy_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xxyz[i] = -2.0 * tr_yyy_xxyz[i] * tbe_0 - 6.0 * tr_yyy_xxyz[i] * tke_0 + 4.0 * tr_yyy_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xxy[i] * tbe_0 + 8.0 * tr_yyyz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xxzz[i] = 2.0 * tr_yyy_xx[i] - 2.0 * tr_yyy_xxzz[i] * tbe_0 - 10.0 * tr_yyy_xxzz[i] * tke_0 + 4.0 * tr_yyy_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xxz[i] * tbe_0 + 8.0 * tr_yyyz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xyyy[i] = -2.0 * tr_yyy_xyyy[i] * tbe_0 - 2.0 * tr_yyy_xyyy[i] * tke_0 + 4.0 * tr_yyy_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xyyz[i] = -2.0 * tr_yyy_xyyz[i] * tbe_0 - 6.0 * tr_yyy_xyyz[i] * tke_0 + 4.0 * tr_yyy_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_xyy[i] * tbe_0 + 8.0 * tr_yyyz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xyzz[i] = 2.0 * tr_yyy_xy[i] - 2.0 * tr_yyy_xyzz[i] * tbe_0 - 10.0 * tr_yyy_xyzz[i] * tke_0 + 4.0 * tr_yyy_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_xyz[i] * tbe_0 + 8.0 * tr_yyyz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_xzzz[i] = 6.0 * tr_yyy_xz[i] - 2.0 * tr_yyy_xzzz[i] * tbe_0 - 14.0 * tr_yyy_xzzz[i] * tke_0 + 4.0 * tr_yyy_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yyyz_xzz[i] * tbe_0 + 8.0 * tr_yyyz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_yyyy[i] = -2.0 * tr_yyy_yyyy[i] * tbe_0 - 2.0 * tr_yyy_yyyy[i] * tke_0 + 4.0 * tr_yyy_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyyz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_yyyz[i] = -2.0 * tr_yyy_yyyz[i] * tbe_0 - 6.0 * tr_yyy_yyyz[i] * tke_0 + 4.0 * tr_yyy_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyyz_yyy[i] * tbe_0 + 8.0 * tr_yyyz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_yyzz[i] = 2.0 * tr_yyy_yy[i] - 2.0 * tr_yyy_yyzz[i] * tbe_0 - 10.0 * tr_yyy_yyzz[i] * tke_0 + 4.0 * tr_yyy_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyyz_yyz[i] * tbe_0 + 8.0 * tr_yyyz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_yzzz[i] = 6.0 * tr_yyy_yz[i] - 2.0 * tr_yyy_yzzz[i] * tbe_0 - 14.0 * tr_yyy_yzzz[i] * tke_0 + 4.0 * tr_yyy_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yyyz_yzz[i] * tbe_0 + 8.0 * tr_yyyz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyy_zzzz[i] = 12.0 * tr_yyy_zz[i] - 2.0 * tr_yyy_zzzz[i] * tbe_0 - 18.0 * tr_yyy_zzzz[i] * tke_0 + 4.0 * tr_yyy_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_yyyz_zzz[i] * tbe_0 + 8.0 * tr_yyyz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyyzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 855-870 components of targeted buffer : FG

    auto tr_0_0_zz_yyz_xxxx = pbuffer.data(idx_op_geom_020_fg + 855);

    auto tr_0_0_zz_yyz_xxxy = pbuffer.data(idx_op_geom_020_fg + 856);

    auto tr_0_0_zz_yyz_xxxz = pbuffer.data(idx_op_geom_020_fg + 857);

    auto tr_0_0_zz_yyz_xxyy = pbuffer.data(idx_op_geom_020_fg + 858);

    auto tr_0_0_zz_yyz_xxyz = pbuffer.data(idx_op_geom_020_fg + 859);

    auto tr_0_0_zz_yyz_xxzz = pbuffer.data(idx_op_geom_020_fg + 860);

    auto tr_0_0_zz_yyz_xyyy = pbuffer.data(idx_op_geom_020_fg + 861);

    auto tr_0_0_zz_yyz_xyyz = pbuffer.data(idx_op_geom_020_fg + 862);

    auto tr_0_0_zz_yyz_xyzz = pbuffer.data(idx_op_geom_020_fg + 863);

    auto tr_0_0_zz_yyz_xzzz = pbuffer.data(idx_op_geom_020_fg + 864);

    auto tr_0_0_zz_yyz_yyyy = pbuffer.data(idx_op_geom_020_fg + 865);

    auto tr_0_0_zz_yyz_yyyz = pbuffer.data(idx_op_geom_020_fg + 866);

    auto tr_0_0_zz_yyz_yyzz = pbuffer.data(idx_op_geom_020_fg + 867);

    auto tr_0_0_zz_yyz_yzzz = pbuffer.data(idx_op_geom_020_fg + 868);

    auto tr_0_0_zz_yyz_zzzz = pbuffer.data(idx_op_geom_020_fg + 869);

    #pragma omp simd aligned(tr_0_0_zz_yyz_xxxx, tr_0_0_zz_yyz_xxxy, tr_0_0_zz_yyz_xxxz, tr_0_0_zz_yyz_xxyy, tr_0_0_zz_yyz_xxyz, tr_0_0_zz_yyz_xxzz, tr_0_0_zz_yyz_xyyy, tr_0_0_zz_yyz_xyyz, tr_0_0_zz_yyz_xyzz, tr_0_0_zz_yyz_xzzz, tr_0_0_zz_yyz_yyyy, tr_0_0_zz_yyz_yyyz, tr_0_0_zz_yyz_yyzz, tr_0_0_zz_yyz_yzzz, tr_0_0_zz_yyz_zzzz, tr_yy_xxx, tr_yy_xxxxz, tr_yy_xxxyz, tr_yy_xxxzz, tr_yy_xxy, tr_yy_xxyyz, tr_yy_xxyzz, tr_yy_xxz, tr_yy_xxzzz, tr_yy_xyy, tr_yy_xyyyz, tr_yy_xyyzz, tr_yy_xyz, tr_yy_xyzzz, tr_yy_xzz, tr_yy_xzzzz, tr_yy_yyy, tr_yy_yyyyz, tr_yy_yyyzz, tr_yy_yyz, tr_yy_yyzzz, tr_yy_yzz, tr_yy_yzzzz, tr_yy_zzz, tr_yy_zzzzz, tr_yyz_xx, tr_yyz_xxxx, tr_yyz_xxxxzz, tr_yyz_xxxy, tr_yyz_xxxyzz, tr_yyz_xxxz, tr_yyz_xxxzzz, tr_yyz_xxyy, tr_yyz_xxyyzz, tr_yyz_xxyz, tr_yyz_xxyzzz, tr_yyz_xxzz, tr_yyz_xxzzzz, tr_yyz_xy, tr_yyz_xyyy, tr_yyz_xyyyzz, tr_yyz_xyyz, tr_yyz_xyyzzz, tr_yyz_xyzz, tr_yyz_xyzzzz, tr_yyz_xz, tr_yyz_xzzz, tr_yyz_xzzzzz, tr_yyz_yy, tr_yyz_yyyy, tr_yyz_yyyyzz, tr_yyz_yyyz, tr_yyz_yyyzzz, tr_yyz_yyzz, tr_yyz_yyzzzz, tr_yyz_yz, tr_yyz_yzzz, tr_yyz_yzzzzz, tr_yyz_zz, tr_yyz_zzzz, tr_yyz_zzzzzz, tr_yyzz_xxx, tr_yyzz_xxxxz, tr_yyzz_xxxyz, tr_yyzz_xxxzz, tr_yyzz_xxy, tr_yyzz_xxyyz, tr_yyzz_xxyzz, tr_yyzz_xxz, tr_yyzz_xxzzz, tr_yyzz_xyy, tr_yyzz_xyyyz, tr_yyzz_xyyzz, tr_yyzz_xyz, tr_yyzz_xyzzz, tr_yyzz_xzz, tr_yyzz_xzzzz, tr_yyzz_yyy, tr_yyzz_yyyyz, tr_yyzz_yyyzz, tr_yyzz_yyz, tr_yyzz_yyzzz, tr_yyzz_yzz, tr_yyzz_yzzzz, tr_yyzz_zzz, tr_yyzz_zzzzz, tr_yyzzz_xxxx, tr_yyzzz_xxxy, tr_yyzzz_xxxz, tr_yyzzz_xxyy, tr_yyzzz_xxyz, tr_yyzzz_xxzz, tr_yyzzz_xyyy, tr_yyzzz_xyyz, tr_yyzzz_xyzz, tr_yyzzz_xzzz, tr_yyzzz_yyyy, tr_yyzzz_yyyz, tr_yyzzz_yyzz, tr_yyzzz_yzzz, tr_yyzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_yyz_xxxx[i] = -4.0 * tr_yy_xxxxz[i] * tke_0 - 6.0 * tr_yyz_xxxx[i] * tbe_0 - 2.0 * tr_yyz_xxxx[i] * tke_0 + 4.0 * tr_yyz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xxxy[i] = -4.0 * tr_yy_xxxyz[i] * tke_0 - 6.0 * tr_yyz_xxxy[i] * tbe_0 - 2.0 * tr_yyz_xxxy[i] * tke_0 + 4.0 * tr_yyz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xxxz[i] = 2.0 * tr_yy_xxx[i] - 4.0 * tr_yy_xxxzz[i] * tke_0 - 6.0 * tr_yyz_xxxz[i] * tbe_0 - 6.0 * tr_yyz_xxxz[i] * tke_0 + 4.0 * tr_yyz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xxx[i] * tbe_0 + 8.0 * tr_yyzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xxyy[i] = -4.0 * tr_yy_xxyyz[i] * tke_0 - 6.0 * tr_yyz_xxyy[i] * tbe_0 - 2.0 * tr_yyz_xxyy[i] * tke_0 + 4.0 * tr_yyz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xxyz[i] = 2.0 * tr_yy_xxy[i] - 4.0 * tr_yy_xxyzz[i] * tke_0 - 6.0 * tr_yyz_xxyz[i] * tbe_0 - 6.0 * tr_yyz_xxyz[i] * tke_0 + 4.0 * tr_yyz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xxy[i] * tbe_0 + 8.0 * tr_yyzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xxzz[i] = 4.0 * tr_yy_xxz[i] - 4.0 * tr_yy_xxzzz[i] * tke_0 + 2.0 * tr_yyz_xx[i] - 6.0 * tr_yyz_xxzz[i] * tbe_0 - 10.0 * tr_yyz_xxzz[i] * tke_0 + 4.0 * tr_yyz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xxz[i] * tbe_0 + 8.0 * tr_yyzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xyyy[i] = -4.0 * tr_yy_xyyyz[i] * tke_0 - 6.0 * tr_yyz_xyyy[i] * tbe_0 - 2.0 * tr_yyz_xyyy[i] * tke_0 + 4.0 * tr_yyz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xyyz[i] = 2.0 * tr_yy_xyy[i] - 4.0 * tr_yy_xyyzz[i] * tke_0 - 6.0 * tr_yyz_xyyz[i] * tbe_0 - 6.0 * tr_yyz_xyyz[i] * tke_0 + 4.0 * tr_yyz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_xyy[i] * tbe_0 + 8.0 * tr_yyzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xyzz[i] = 4.0 * tr_yy_xyz[i] - 4.0 * tr_yy_xyzzz[i] * tke_0 + 2.0 * tr_yyz_xy[i] - 6.0 * tr_yyz_xyzz[i] * tbe_0 - 10.0 * tr_yyz_xyzz[i] * tke_0 + 4.0 * tr_yyz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_xyz[i] * tbe_0 + 8.0 * tr_yyzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_xzzz[i] = 6.0 * tr_yy_xzz[i] - 4.0 * tr_yy_xzzzz[i] * tke_0 + 6.0 * tr_yyz_xz[i] - 6.0 * tr_yyz_xzzz[i] * tbe_0 - 14.0 * tr_yyz_xzzz[i] * tke_0 + 4.0 * tr_yyz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yyzz_xzz[i] * tbe_0 + 8.0 * tr_yyzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_yyyy[i] = -4.0 * tr_yy_yyyyz[i] * tke_0 - 6.0 * tr_yyz_yyyy[i] * tbe_0 - 2.0 * tr_yyz_yyyy[i] * tke_0 + 4.0 * tr_yyz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yyzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_yyyz[i] = 2.0 * tr_yy_yyy[i] - 4.0 * tr_yy_yyyzz[i] * tke_0 - 6.0 * tr_yyz_yyyz[i] * tbe_0 - 6.0 * tr_yyz_yyyz[i] * tke_0 + 4.0 * tr_yyz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yyzz_yyy[i] * tbe_0 + 8.0 * tr_yyzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_yyzz[i] = 4.0 * tr_yy_yyz[i] - 4.0 * tr_yy_yyzzz[i] * tke_0 + 2.0 * tr_yyz_yy[i] - 6.0 * tr_yyz_yyzz[i] * tbe_0 - 10.0 * tr_yyz_yyzz[i] * tke_0 + 4.0 * tr_yyz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yyzz_yyz[i] * tbe_0 + 8.0 * tr_yyzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_yzzz[i] = 6.0 * tr_yy_yzz[i] - 4.0 * tr_yy_yzzzz[i] * tke_0 + 6.0 * tr_yyz_yz[i] - 6.0 * tr_yyz_yzzz[i] * tbe_0 - 14.0 * tr_yyz_yzzz[i] * tke_0 + 4.0 * tr_yyz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yyzz_yzz[i] * tbe_0 + 8.0 * tr_yyzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yyz_zzzz[i] = 8.0 * tr_yy_zzz[i] - 4.0 * tr_yy_zzzzz[i] * tke_0 + 12.0 * tr_yyz_zz[i] - 6.0 * tr_yyz_zzzz[i] * tbe_0 - 18.0 * tr_yyz_zzzz[i] * tke_0 + 4.0 * tr_yyz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_yyzz_zzz[i] * tbe_0 + 8.0 * tr_yyzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yyzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 870-885 components of targeted buffer : FG

    auto tr_0_0_zz_yzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 870);

    auto tr_0_0_zz_yzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 871);

    auto tr_0_0_zz_yzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 872);

    auto tr_0_0_zz_yzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 873);

    auto tr_0_0_zz_yzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 874);

    auto tr_0_0_zz_yzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 875);

    auto tr_0_0_zz_yzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 876);

    auto tr_0_0_zz_yzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 877);

    auto tr_0_0_zz_yzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 878);

    auto tr_0_0_zz_yzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 879);

    auto tr_0_0_zz_yzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 880);

    auto tr_0_0_zz_yzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 881);

    auto tr_0_0_zz_yzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 882);

    auto tr_0_0_zz_yzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 883);

    auto tr_0_0_zz_yzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 884);

    #pragma omp simd aligned(tr_0_0_zz_yzz_xxxx, tr_0_0_zz_yzz_xxxy, tr_0_0_zz_yzz_xxxz, tr_0_0_zz_yzz_xxyy, tr_0_0_zz_yzz_xxyz, tr_0_0_zz_yzz_xxzz, tr_0_0_zz_yzz_xyyy, tr_0_0_zz_yzz_xyyz, tr_0_0_zz_yzz_xyzz, tr_0_0_zz_yzz_xzzz, tr_0_0_zz_yzz_yyyy, tr_0_0_zz_yzz_yyyz, tr_0_0_zz_yzz_yyzz, tr_0_0_zz_yzz_yzzz, tr_0_0_zz_yzz_zzzz, tr_y_xxxx, tr_y_xxxy, tr_y_xxxz, tr_y_xxyy, tr_y_xxyz, tr_y_xxzz, tr_y_xyyy, tr_y_xyyz, tr_y_xyzz, tr_y_xzzz, tr_y_yyyy, tr_y_yyyz, tr_y_yyzz, tr_y_yzzz, tr_y_zzzz, tr_yz_xxx, tr_yz_xxxxz, tr_yz_xxxyz, tr_yz_xxxzz, tr_yz_xxy, tr_yz_xxyyz, tr_yz_xxyzz, tr_yz_xxz, tr_yz_xxzzz, tr_yz_xyy, tr_yz_xyyyz, tr_yz_xyyzz, tr_yz_xyz, tr_yz_xyzzz, tr_yz_xzz, tr_yz_xzzzz, tr_yz_yyy, tr_yz_yyyyz, tr_yz_yyyzz, tr_yz_yyz, tr_yz_yyzzz, tr_yz_yzz, tr_yz_yzzzz, tr_yz_zzz, tr_yz_zzzzz, tr_yzz_xx, tr_yzz_xxxx, tr_yzz_xxxxzz, tr_yzz_xxxy, tr_yzz_xxxyzz, tr_yzz_xxxz, tr_yzz_xxxzzz, tr_yzz_xxyy, tr_yzz_xxyyzz, tr_yzz_xxyz, tr_yzz_xxyzzz, tr_yzz_xxzz, tr_yzz_xxzzzz, tr_yzz_xy, tr_yzz_xyyy, tr_yzz_xyyyzz, tr_yzz_xyyz, tr_yzz_xyyzzz, tr_yzz_xyzz, tr_yzz_xyzzzz, tr_yzz_xz, tr_yzz_xzzz, tr_yzz_xzzzzz, tr_yzz_yy, tr_yzz_yyyy, tr_yzz_yyyyzz, tr_yzz_yyyz, tr_yzz_yyyzzz, tr_yzz_yyzz, tr_yzz_yyzzzz, tr_yzz_yz, tr_yzz_yzzz, tr_yzz_yzzzzz, tr_yzz_zz, tr_yzz_zzzz, tr_yzz_zzzzzz, tr_yzzz_xxx, tr_yzzz_xxxxz, tr_yzzz_xxxyz, tr_yzzz_xxxzz, tr_yzzz_xxy, tr_yzzz_xxyyz, tr_yzzz_xxyzz, tr_yzzz_xxz, tr_yzzz_xxzzz, tr_yzzz_xyy, tr_yzzz_xyyyz, tr_yzzz_xyyzz, tr_yzzz_xyz, tr_yzzz_xyzzz, tr_yzzz_xzz, tr_yzzz_xzzzz, tr_yzzz_yyy, tr_yzzz_yyyyz, tr_yzzz_yyyzz, tr_yzzz_yyz, tr_yzzz_yyzzz, tr_yzzz_yzz, tr_yzzz_yzzzz, tr_yzzz_zzz, tr_yzzz_zzzzz, tr_yzzzz_xxxx, tr_yzzzz_xxxy, tr_yzzzz_xxxz, tr_yzzzz_xxyy, tr_yzzzz_xxyz, tr_yzzzz_xxzz, tr_yzzzz_xyyy, tr_yzzzz_xyyz, tr_yzzzz_xyzz, tr_yzzzz_xzzz, tr_yzzzz_yyyy, tr_yzzzz_yyyz, tr_yzzzz_yyzz, tr_yzzzz_yzzz, tr_yzzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_yzz_xxxx[i] = 2.0 * tr_y_xxxx[i] - 8.0 * tr_yz_xxxxz[i] * tke_0 - 10.0 * tr_yzz_xxxx[i] * tbe_0 - 2.0 * tr_yzz_xxxx[i] * tke_0 + 4.0 * tr_yzz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xxxy[i] = 2.0 * tr_y_xxxy[i] - 8.0 * tr_yz_xxxyz[i] * tke_0 - 10.0 * tr_yzz_xxxy[i] * tbe_0 - 2.0 * tr_yzz_xxxy[i] * tke_0 + 4.0 * tr_yzz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xxxz[i] = 2.0 * tr_y_xxxz[i] + 4.0 * tr_yz_xxx[i] - 8.0 * tr_yz_xxxzz[i] * tke_0 - 10.0 * tr_yzz_xxxz[i] * tbe_0 - 6.0 * tr_yzz_xxxz[i] * tke_0 + 4.0 * tr_yzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xxx[i] * tbe_0 + 8.0 * tr_yzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xxyy[i] = 2.0 * tr_y_xxyy[i] - 8.0 * tr_yz_xxyyz[i] * tke_0 - 10.0 * tr_yzz_xxyy[i] * tbe_0 - 2.0 * tr_yzz_xxyy[i] * tke_0 + 4.0 * tr_yzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xxyz[i] = 2.0 * tr_y_xxyz[i] + 4.0 * tr_yz_xxy[i] - 8.0 * tr_yz_xxyzz[i] * tke_0 - 10.0 * tr_yzz_xxyz[i] * tbe_0 - 6.0 * tr_yzz_xxyz[i] * tke_0 + 4.0 * tr_yzz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xxy[i] * tbe_0 + 8.0 * tr_yzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xxzz[i] = 2.0 * tr_y_xxzz[i] + 8.0 * tr_yz_xxz[i] - 8.0 * tr_yz_xxzzz[i] * tke_0 + 2.0 * tr_yzz_xx[i] - 10.0 * tr_yzz_xxzz[i] * tbe_0 - 10.0 * tr_yzz_xxzz[i] * tke_0 + 4.0 * tr_yzz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xxz[i] * tbe_0 + 8.0 * tr_yzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xyyy[i] = 2.0 * tr_y_xyyy[i] - 8.0 * tr_yz_xyyyz[i] * tke_0 - 10.0 * tr_yzz_xyyy[i] * tbe_0 - 2.0 * tr_yzz_xyyy[i] * tke_0 + 4.0 * tr_yzz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xyyz[i] = 2.0 * tr_y_xyyz[i] + 4.0 * tr_yz_xyy[i] - 8.0 * tr_yz_xyyzz[i] * tke_0 - 10.0 * tr_yzz_xyyz[i] * tbe_0 - 6.0 * tr_yzz_xyyz[i] * tke_0 + 4.0 * tr_yzz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_xyy[i] * tbe_0 + 8.0 * tr_yzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xyzz[i] = 2.0 * tr_y_xyzz[i] + 8.0 * tr_yz_xyz[i] - 8.0 * tr_yz_xyzzz[i] * tke_0 + 2.0 * tr_yzz_xy[i] - 10.0 * tr_yzz_xyzz[i] * tbe_0 - 10.0 * tr_yzz_xyzz[i] * tke_0 + 4.0 * tr_yzz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_xyz[i] * tbe_0 + 8.0 * tr_yzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_xzzz[i] = 2.0 * tr_y_xzzz[i] + 12.0 * tr_yz_xzz[i] - 8.0 * tr_yz_xzzzz[i] * tke_0 + 6.0 * tr_yzz_xz[i] - 10.0 * tr_yzz_xzzz[i] * tbe_0 - 14.0 * tr_yzz_xzzz[i] * tke_0 + 4.0 * tr_yzz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yzzz_xzz[i] * tbe_0 + 8.0 * tr_yzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_yyyy[i] = 2.0 * tr_y_yyyy[i] - 8.0 * tr_yz_yyyyz[i] * tke_0 - 10.0 * tr_yzz_yyyy[i] * tbe_0 - 2.0 * tr_yzz_yyyy[i] * tke_0 + 4.0 * tr_yzz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_yzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_yyyz[i] = 2.0 * tr_y_yyyz[i] + 4.0 * tr_yz_yyy[i] - 8.0 * tr_yz_yyyzz[i] * tke_0 - 10.0 * tr_yzz_yyyz[i] * tbe_0 - 6.0 * tr_yzz_yyyz[i] * tke_0 + 4.0 * tr_yzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_yzzz_yyy[i] * tbe_0 + 8.0 * tr_yzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_yyzz[i] = 2.0 * tr_y_yyzz[i] + 8.0 * tr_yz_yyz[i] - 8.0 * tr_yz_yyzzz[i] * tke_0 + 2.0 * tr_yzz_yy[i] - 10.0 * tr_yzz_yyzz[i] * tbe_0 - 10.0 * tr_yzz_yyzz[i] * tke_0 + 4.0 * tr_yzz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_yzzz_yyz[i] * tbe_0 + 8.0 * tr_yzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_yzzz[i] = 2.0 * tr_y_yzzz[i] + 12.0 * tr_yz_yzz[i] - 8.0 * tr_yz_yzzzz[i] * tke_0 + 6.0 * tr_yzz_yz[i] - 10.0 * tr_yzz_yzzz[i] * tbe_0 - 14.0 * tr_yzz_yzzz[i] * tke_0 + 4.0 * tr_yzz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_yzzz_yzz[i] * tbe_0 + 8.0 * tr_yzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_yzz_zzzz[i] = 2.0 * tr_y_zzzz[i] + 16.0 * tr_yz_zzz[i] - 8.0 * tr_yz_zzzzz[i] * tke_0 + 12.0 * tr_yzz_zz[i] - 10.0 * tr_yzz_zzzz[i] * tbe_0 - 18.0 * tr_yzz_zzzz[i] * tke_0 + 4.0 * tr_yzz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_yzzz_zzz[i] * tbe_0 + 8.0 * tr_yzzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_yzzzz_zzzz[i] * tbe_0 * tbe_0;
    }

    // Set up 885-900 components of targeted buffer : FG

    auto tr_0_0_zz_zzz_xxxx = pbuffer.data(idx_op_geom_020_fg + 885);

    auto tr_0_0_zz_zzz_xxxy = pbuffer.data(idx_op_geom_020_fg + 886);

    auto tr_0_0_zz_zzz_xxxz = pbuffer.data(idx_op_geom_020_fg + 887);

    auto tr_0_0_zz_zzz_xxyy = pbuffer.data(idx_op_geom_020_fg + 888);

    auto tr_0_0_zz_zzz_xxyz = pbuffer.data(idx_op_geom_020_fg + 889);

    auto tr_0_0_zz_zzz_xxzz = pbuffer.data(idx_op_geom_020_fg + 890);

    auto tr_0_0_zz_zzz_xyyy = pbuffer.data(idx_op_geom_020_fg + 891);

    auto tr_0_0_zz_zzz_xyyz = pbuffer.data(idx_op_geom_020_fg + 892);

    auto tr_0_0_zz_zzz_xyzz = pbuffer.data(idx_op_geom_020_fg + 893);

    auto tr_0_0_zz_zzz_xzzz = pbuffer.data(idx_op_geom_020_fg + 894);

    auto tr_0_0_zz_zzz_yyyy = pbuffer.data(idx_op_geom_020_fg + 895);

    auto tr_0_0_zz_zzz_yyyz = pbuffer.data(idx_op_geom_020_fg + 896);

    auto tr_0_0_zz_zzz_yyzz = pbuffer.data(idx_op_geom_020_fg + 897);

    auto tr_0_0_zz_zzz_yzzz = pbuffer.data(idx_op_geom_020_fg + 898);

    auto tr_0_0_zz_zzz_zzzz = pbuffer.data(idx_op_geom_020_fg + 899);

    #pragma omp simd aligned(tr_0_0_zz_zzz_xxxx, tr_0_0_zz_zzz_xxxy, tr_0_0_zz_zzz_xxxz, tr_0_0_zz_zzz_xxyy, tr_0_0_zz_zzz_xxyz, tr_0_0_zz_zzz_xxzz, tr_0_0_zz_zzz_xyyy, tr_0_0_zz_zzz_xyyz, tr_0_0_zz_zzz_xyzz, tr_0_0_zz_zzz_xzzz, tr_0_0_zz_zzz_yyyy, tr_0_0_zz_zzz_yyyz, tr_0_0_zz_zzz_yyzz, tr_0_0_zz_zzz_yzzz, tr_0_0_zz_zzz_zzzz, tr_z_xxxx, tr_z_xxxy, tr_z_xxxz, tr_z_xxyy, tr_z_xxyz, tr_z_xxzz, tr_z_xyyy, tr_z_xyyz, tr_z_xyzz, tr_z_xzzz, tr_z_yyyy, tr_z_yyyz, tr_z_yyzz, tr_z_yzzz, tr_z_zzzz, tr_zz_xxx, tr_zz_xxxxz, tr_zz_xxxyz, tr_zz_xxxzz, tr_zz_xxy, tr_zz_xxyyz, tr_zz_xxyzz, tr_zz_xxz, tr_zz_xxzzz, tr_zz_xyy, tr_zz_xyyyz, tr_zz_xyyzz, tr_zz_xyz, tr_zz_xyzzz, tr_zz_xzz, tr_zz_xzzzz, tr_zz_yyy, tr_zz_yyyyz, tr_zz_yyyzz, tr_zz_yyz, tr_zz_yyzzz, tr_zz_yzz, tr_zz_yzzzz, tr_zz_zzz, tr_zz_zzzzz, tr_zzz_xx, tr_zzz_xxxx, tr_zzz_xxxxzz, tr_zzz_xxxy, tr_zzz_xxxyzz, tr_zzz_xxxz, tr_zzz_xxxzzz, tr_zzz_xxyy, tr_zzz_xxyyzz, tr_zzz_xxyz, tr_zzz_xxyzzz, tr_zzz_xxzz, tr_zzz_xxzzzz, tr_zzz_xy, tr_zzz_xyyy, tr_zzz_xyyyzz, tr_zzz_xyyz, tr_zzz_xyyzzz, tr_zzz_xyzz, tr_zzz_xyzzzz, tr_zzz_xz, tr_zzz_xzzz, tr_zzz_xzzzzz, tr_zzz_yy, tr_zzz_yyyy, tr_zzz_yyyyzz, tr_zzz_yyyz, tr_zzz_yyyzzz, tr_zzz_yyzz, tr_zzz_yyzzzz, tr_zzz_yz, tr_zzz_yzzz, tr_zzz_yzzzzz, tr_zzz_zz, tr_zzz_zzzz, tr_zzz_zzzzzz, tr_zzzz_xxx, tr_zzzz_xxxxz, tr_zzzz_xxxyz, tr_zzzz_xxxzz, tr_zzzz_xxy, tr_zzzz_xxyyz, tr_zzzz_xxyzz, tr_zzzz_xxz, tr_zzzz_xxzzz, tr_zzzz_xyy, tr_zzzz_xyyyz, tr_zzzz_xyyzz, tr_zzzz_xyz, tr_zzzz_xyzzz, tr_zzzz_xzz, tr_zzzz_xzzzz, tr_zzzz_yyy, tr_zzzz_yyyyz, tr_zzzz_yyyzz, tr_zzzz_yyz, tr_zzzz_yyzzz, tr_zzzz_yzz, tr_zzzz_yzzzz, tr_zzzz_zzz, tr_zzzz_zzzzz, tr_zzzzz_xxxx, tr_zzzzz_xxxy, tr_zzzzz_xxxz, tr_zzzzz_xxyy, tr_zzzzz_xxyz, tr_zzzzz_xxzz, tr_zzzzz_xyyy, tr_zzzzz_xyyz, tr_zzzzz_xyzz, tr_zzzzz_xzzz, tr_zzzzz_yyyy, tr_zzzzz_yyyz, tr_zzzzz_yyzz, tr_zzzzz_yzzz, tr_zzzzz_zzzz, b_exps : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        const double tbe_0 = a_exp;

        const double tke_0 = b_exps[i];

        tr_0_0_zz_zzz_xxxx[i] = 6.0 * tr_z_xxxx[i] - 12.0 * tr_zz_xxxxz[i] * tke_0 - 14.0 * tr_zzz_xxxx[i] * tbe_0 - 2.0 * tr_zzz_xxxx[i] * tke_0 + 4.0 * tr_zzz_xxxxzz[i] * tke_0 * tke_0 + 8.0 * tr_zzzz_xxxxz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxxx[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xxxy[i] = 6.0 * tr_z_xxxy[i] - 12.0 * tr_zz_xxxyz[i] * tke_0 - 14.0 * tr_zzz_xxxy[i] * tbe_0 - 2.0 * tr_zzz_xxxy[i] * tke_0 + 4.0 * tr_zzz_xxxyzz[i] * tke_0 * tke_0 + 8.0 * tr_zzzz_xxxyz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxxy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xxxz[i] = 6.0 * tr_z_xxxz[i] + 6.0 * tr_zz_xxx[i] - 12.0 * tr_zz_xxxzz[i] * tke_0 - 14.0 * tr_zzz_xxxz[i] * tbe_0 - 6.0 * tr_zzz_xxxz[i] * tke_0 + 4.0 * tr_zzz_xxxzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xxx[i] * tbe_0 + 8.0 * tr_zzzz_xxxzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxxz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xxyy[i] = 6.0 * tr_z_xxyy[i] - 12.0 * tr_zz_xxyyz[i] * tke_0 - 14.0 * tr_zzz_xxyy[i] * tbe_0 - 2.0 * tr_zzz_xxyy[i] * tke_0 + 4.0 * tr_zzz_xxyyzz[i] * tke_0 * tke_0 + 8.0 * tr_zzzz_xxyyz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xxyz[i] = 6.0 * tr_z_xxyz[i] + 6.0 * tr_zz_xxy[i] - 12.0 * tr_zz_xxyzz[i] * tke_0 - 14.0 * tr_zzz_xxyz[i] * tbe_0 - 6.0 * tr_zzz_xxyz[i] * tke_0 + 4.0 * tr_zzz_xxyzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xxy[i] * tbe_0 + 8.0 * tr_zzzz_xxyzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xxzz[i] = 6.0 * tr_z_xxzz[i] + 12.0 * tr_zz_xxz[i] - 12.0 * tr_zz_xxzzz[i] * tke_0 + 2.0 * tr_zzz_xx[i] - 14.0 * tr_zzz_xxzz[i] * tbe_0 - 10.0 * tr_zzz_xxzz[i] * tke_0 + 4.0 * tr_zzz_xxzzzz[i] * tke_0 * tke_0 - 8.0 * tr_zzzz_xxz[i] * tbe_0 + 8.0 * tr_zzzz_xxzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xxzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xyyy[i] = 6.0 * tr_z_xyyy[i] - 12.0 * tr_zz_xyyyz[i] * tke_0 - 14.0 * tr_zzz_xyyy[i] * tbe_0 - 2.0 * tr_zzz_xyyy[i] * tke_0 + 4.0 * tr_zzz_xyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_zzzz_xyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xyyz[i] = 6.0 * tr_z_xyyz[i] + 6.0 * tr_zz_xyy[i] - 12.0 * tr_zz_xyyzz[i] * tke_0 - 14.0 * tr_zzz_xyyz[i] * tbe_0 - 6.0 * tr_zzz_xyyz[i] * tke_0 + 4.0 * tr_zzz_xyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_xyy[i] * tbe_0 + 8.0 * tr_zzzz_xyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xyzz[i] = 6.0 * tr_z_xyzz[i] + 12.0 * tr_zz_xyz[i] - 12.0 * tr_zz_xyzzz[i] * tke_0 + 2.0 * tr_zzz_xy[i] - 14.0 * tr_zzz_xyzz[i] * tbe_0 - 10.0 * tr_zzz_xyzz[i] * tke_0 + 4.0 * tr_zzz_xyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_zzzz_xyz[i] * tbe_0 + 8.0 * tr_zzzz_xyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_xzzz[i] = 6.0 * tr_z_xzzz[i] + 18.0 * tr_zz_xzz[i] - 12.0 * tr_zz_xzzzz[i] * tke_0 + 6.0 * tr_zzz_xz[i] - 14.0 * tr_zzz_xzzz[i] * tbe_0 - 14.0 * tr_zzz_xzzz[i] * tke_0 + 4.0 * tr_zzz_xzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_zzzz_xzz[i] * tbe_0 + 8.0 * tr_zzzz_xzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_xzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_yyyy[i] = 6.0 * tr_z_yyyy[i] - 12.0 * tr_zz_yyyyz[i] * tke_0 - 14.0 * tr_zzz_yyyy[i] * tbe_0 - 2.0 * tr_zzz_yyyy[i] * tke_0 + 4.0 * tr_zzz_yyyyzz[i] * tke_0 * tke_0 + 8.0 * tr_zzzz_yyyyz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_yyyy[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_yyyz[i] = 6.0 * tr_z_yyyz[i] + 6.0 * tr_zz_yyy[i] - 12.0 * tr_zz_yyyzz[i] * tke_0 - 14.0 * tr_zzz_yyyz[i] * tbe_0 - 6.0 * tr_zzz_yyyz[i] * tke_0 + 4.0 * tr_zzz_yyyzzz[i] * tke_0 * tke_0 - 4.0 * tr_zzzz_yyy[i] * tbe_0 + 8.0 * tr_zzzz_yyyzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_yyyz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_yyzz[i] = 6.0 * tr_z_yyzz[i] + 12.0 * tr_zz_yyz[i] - 12.0 * tr_zz_yyzzz[i] * tke_0 + 2.0 * tr_zzz_yy[i] - 14.0 * tr_zzz_yyzz[i] * tbe_0 - 10.0 * tr_zzz_yyzz[i] * tke_0 + 4.0 * tr_zzz_yyzzzz[i] * tke_0 * tke_0 - 8.0 * tr_zzzz_yyz[i] * tbe_0 + 8.0 * tr_zzzz_yyzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_yyzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_yzzz[i] = 6.0 * tr_z_yzzz[i] + 18.0 * tr_zz_yzz[i] - 12.0 * tr_zz_yzzzz[i] * tke_0 + 6.0 * tr_zzz_yz[i] - 14.0 * tr_zzz_yzzz[i] * tbe_0 - 14.0 * tr_zzz_yzzz[i] * tke_0 + 4.0 * tr_zzz_yzzzzz[i] * tke_0 * tke_0 - 12.0 * tr_zzzz_yzz[i] * tbe_0 + 8.0 * tr_zzzz_yzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_yzzz[i] * tbe_0 * tbe_0;

        tr_0_0_zz_zzz_zzzz[i] = 6.0 * tr_z_zzzz[i] + 24.0 * tr_zz_zzz[i] - 12.0 * tr_zz_zzzzz[i] * tke_0 + 12.0 * tr_zzz_zz[i] - 14.0 * tr_zzz_zzzz[i] * tbe_0 - 18.0 * tr_zzz_zzzz[i] * tke_0 + 4.0 * tr_zzz_zzzzzz[i] * tke_0 * tke_0 - 16.0 * tr_zzzz_zzz[i] * tbe_0 + 8.0 * tr_zzzz_zzzzz[i] * tbe_0 * tke_0 + 4.0 * tr_zzzzz_zzzz[i] * tbe_0 * tbe_0;
    }

}

} // t2cgeom namespace

