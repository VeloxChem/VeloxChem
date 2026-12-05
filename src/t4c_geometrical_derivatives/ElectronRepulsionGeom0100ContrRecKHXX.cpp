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

#include "ElectronRepulsionGeom0100ContrRecKHXX.hpp"

#include "TensorComponents.hpp"

namespace erirec { // erirec namespace

auto
comp_bra_geom01_hrr_electron_repulsion_khxx(CSimdArray<double>& cbuffer,
                                            const size_t idx_geom_01_khxx,
                                            const size_t idx_ihxx,
                                            const size_t idx_geom_01_ihxx,
                                            const size_t idx_geom_01_iixx,
                                            const TPoint<double>& r_ab,
                                            const int c_angmom,
                                            const int d_angmom) -> void
{
    const auto nelems = cbuffer.number_of_active_elements();

    const auto ccomps = tensor::number_of_spherical_components(std::array<int, 1>{c_angmom,});

    const auto dcomps = tensor::number_of_spherical_components(std::array<int, 1>{d_angmom,});

    // set up R(AB) distances

    const auto xyz = r_ab.coordinates();

    const auto ab_x = xyz[0];

    const auto ab_y = xyz[1];

    const auto ab_z = xyz[2];

    for (int i = 0; i < ccomps; i++)
    {
        for (int j = 0; j < dcomps; j++)
        {
            /// Set up components of auxilary buffer : IHSS

            const auto ih_off = idx_ihxx + i * dcomps + j;

            auto g_xxxxxx_xxxxx = cbuffer.data(ih_off + 0 * ccomps * dcomps);

            auto g_xxxxxx_xxxxy = cbuffer.data(ih_off + 1 * ccomps * dcomps);

            auto g_xxxxxx_xxxxz = cbuffer.data(ih_off + 2 * ccomps * dcomps);

            auto g_xxxxxx_xxxyy = cbuffer.data(ih_off + 3 * ccomps * dcomps);

            auto g_xxxxxx_xxxyz = cbuffer.data(ih_off + 4 * ccomps * dcomps);

            auto g_xxxxxx_xxxzz = cbuffer.data(ih_off + 5 * ccomps * dcomps);

            auto g_xxxxxx_xxyyy = cbuffer.data(ih_off + 6 * ccomps * dcomps);

            auto g_xxxxxx_xxyyz = cbuffer.data(ih_off + 7 * ccomps * dcomps);

            auto g_xxxxxx_xxyzz = cbuffer.data(ih_off + 8 * ccomps * dcomps);

            auto g_xxxxxx_xxzzz = cbuffer.data(ih_off + 9 * ccomps * dcomps);

            auto g_xxxxxx_xyyyy = cbuffer.data(ih_off + 10 * ccomps * dcomps);

            auto g_xxxxxx_xyyyz = cbuffer.data(ih_off + 11 * ccomps * dcomps);

            auto g_xxxxxx_xyyzz = cbuffer.data(ih_off + 12 * ccomps * dcomps);

            auto g_xxxxxx_xyzzz = cbuffer.data(ih_off + 13 * ccomps * dcomps);

            auto g_xxxxxx_xzzzz = cbuffer.data(ih_off + 14 * ccomps * dcomps);

            auto g_xxxxxx_yyyyy = cbuffer.data(ih_off + 15 * ccomps * dcomps);

            auto g_xxxxxx_yyyyz = cbuffer.data(ih_off + 16 * ccomps * dcomps);

            auto g_xxxxxx_yyyzz = cbuffer.data(ih_off + 17 * ccomps * dcomps);

            auto g_xxxxxx_yyzzz = cbuffer.data(ih_off + 18 * ccomps * dcomps);

            auto g_xxxxxx_yzzzz = cbuffer.data(ih_off + 19 * ccomps * dcomps);

            auto g_xxxxxx_zzzzz = cbuffer.data(ih_off + 20 * ccomps * dcomps);





































































































































































































































































































































































































































            auto g_yyyyyy_xxxxx = cbuffer.data(ih_off + 441 * ccomps * dcomps);

            auto g_yyyyyy_xxxxy = cbuffer.data(ih_off + 442 * ccomps * dcomps);

            auto g_yyyyyy_xxxxz = cbuffer.data(ih_off + 443 * ccomps * dcomps);

            auto g_yyyyyy_xxxyy = cbuffer.data(ih_off + 444 * ccomps * dcomps);

            auto g_yyyyyy_xxxyz = cbuffer.data(ih_off + 445 * ccomps * dcomps);

            auto g_yyyyyy_xxxzz = cbuffer.data(ih_off + 446 * ccomps * dcomps);

            auto g_yyyyyy_xxyyy = cbuffer.data(ih_off + 447 * ccomps * dcomps);

            auto g_yyyyyy_xxyyz = cbuffer.data(ih_off + 448 * ccomps * dcomps);

            auto g_yyyyyy_xxyzz = cbuffer.data(ih_off + 449 * ccomps * dcomps);

            auto g_yyyyyy_xxzzz = cbuffer.data(ih_off + 450 * ccomps * dcomps);

            auto g_yyyyyy_xyyyy = cbuffer.data(ih_off + 451 * ccomps * dcomps);

            auto g_yyyyyy_xyyyz = cbuffer.data(ih_off + 452 * ccomps * dcomps);

            auto g_yyyyyy_xyyzz = cbuffer.data(ih_off + 453 * ccomps * dcomps);

            auto g_yyyyyy_xyzzz = cbuffer.data(ih_off + 454 * ccomps * dcomps);

            auto g_yyyyyy_xzzzz = cbuffer.data(ih_off + 455 * ccomps * dcomps);

            auto g_yyyyyy_yyyyy = cbuffer.data(ih_off + 456 * ccomps * dcomps);

            auto g_yyyyyy_yyyyz = cbuffer.data(ih_off + 457 * ccomps * dcomps);

            auto g_yyyyyy_yyyzz = cbuffer.data(ih_off + 458 * ccomps * dcomps);

            auto g_yyyyyy_yyzzz = cbuffer.data(ih_off + 459 * ccomps * dcomps);

            auto g_yyyyyy_yzzzz = cbuffer.data(ih_off + 460 * ccomps * dcomps);

            auto g_yyyyyy_zzzzz = cbuffer.data(ih_off + 461 * ccomps * dcomps);










































































































            auto g_zzzzzz_xxxxx = cbuffer.data(ih_off + 567 * ccomps * dcomps);

            auto g_zzzzzz_xxxxy = cbuffer.data(ih_off + 568 * ccomps * dcomps);

            auto g_zzzzzz_xxxxz = cbuffer.data(ih_off + 569 * ccomps * dcomps);

            auto g_zzzzzz_xxxyy = cbuffer.data(ih_off + 570 * ccomps * dcomps);

            auto g_zzzzzz_xxxyz = cbuffer.data(ih_off + 571 * ccomps * dcomps);

            auto g_zzzzzz_xxxzz = cbuffer.data(ih_off + 572 * ccomps * dcomps);

            auto g_zzzzzz_xxyyy = cbuffer.data(ih_off + 573 * ccomps * dcomps);

            auto g_zzzzzz_xxyyz = cbuffer.data(ih_off + 574 * ccomps * dcomps);

            auto g_zzzzzz_xxyzz = cbuffer.data(ih_off + 575 * ccomps * dcomps);

            auto g_zzzzzz_xxzzz = cbuffer.data(ih_off + 576 * ccomps * dcomps);

            auto g_zzzzzz_xyyyy = cbuffer.data(ih_off + 577 * ccomps * dcomps);

            auto g_zzzzzz_xyyyz = cbuffer.data(ih_off + 578 * ccomps * dcomps);

            auto g_zzzzzz_xyyzz = cbuffer.data(ih_off + 579 * ccomps * dcomps);

            auto g_zzzzzz_xyzzz = cbuffer.data(ih_off + 580 * ccomps * dcomps);

            auto g_zzzzzz_xzzzz = cbuffer.data(ih_off + 581 * ccomps * dcomps);

            auto g_zzzzzz_yyyyy = cbuffer.data(ih_off + 582 * ccomps * dcomps);

            auto g_zzzzzz_yyyyz = cbuffer.data(ih_off + 583 * ccomps * dcomps);

            auto g_zzzzzz_yyyzz = cbuffer.data(ih_off + 584 * ccomps * dcomps);

            auto g_zzzzzz_yyzzz = cbuffer.data(ih_off + 585 * ccomps * dcomps);

            auto g_zzzzzz_yzzzz = cbuffer.data(ih_off + 586 * ccomps * dcomps);

            auto g_zzzzzz_zzzzz = cbuffer.data(ih_off + 587 * ccomps * dcomps);

            /// Set up components of auxilary buffer : IHSS

            const auto ih_geom_01_off = idx_geom_01_ihxx + i * dcomps + j;

            auto g_0_x_xxxxxx_xxxxx = cbuffer.data(ih_geom_01_off + 0 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxy = cbuffer.data(ih_geom_01_off + 1 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxz = cbuffer.data(ih_geom_01_off + 2 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxyy = cbuffer.data(ih_geom_01_off + 3 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxyz = cbuffer.data(ih_geom_01_off + 4 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxzz = cbuffer.data(ih_geom_01_off + 5 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyyy = cbuffer.data(ih_geom_01_off + 6 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyyz = cbuffer.data(ih_geom_01_off + 7 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyzz = cbuffer.data(ih_geom_01_off + 8 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxzzz = cbuffer.data(ih_geom_01_off + 9 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyyy = cbuffer.data(ih_geom_01_off + 10 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyyz = cbuffer.data(ih_geom_01_off + 11 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyzz = cbuffer.data(ih_geom_01_off + 12 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyzzz = cbuffer.data(ih_geom_01_off + 13 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xzzzz = cbuffer.data(ih_geom_01_off + 14 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyyy = cbuffer.data(ih_geom_01_off + 15 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyyz = cbuffer.data(ih_geom_01_off + 16 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyzz = cbuffer.data(ih_geom_01_off + 17 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyzzz = cbuffer.data(ih_geom_01_off + 18 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yzzzz = cbuffer.data(ih_geom_01_off + 19 * ccomps * dcomps);

            auto g_0_x_xxxxxx_zzzzz = cbuffer.data(ih_geom_01_off + 20 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxxx = cbuffer.data(ih_geom_01_off + 21 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxxy = cbuffer.data(ih_geom_01_off + 22 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxxz = cbuffer.data(ih_geom_01_off + 23 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxyy = cbuffer.data(ih_geom_01_off + 24 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxyz = cbuffer.data(ih_geom_01_off + 25 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxzz = cbuffer.data(ih_geom_01_off + 26 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyyy = cbuffer.data(ih_geom_01_off + 27 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyyz = cbuffer.data(ih_geom_01_off + 28 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyzz = cbuffer.data(ih_geom_01_off + 29 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxzzz = cbuffer.data(ih_geom_01_off + 30 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyyy = cbuffer.data(ih_geom_01_off + 31 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyyz = cbuffer.data(ih_geom_01_off + 32 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyzz = cbuffer.data(ih_geom_01_off + 33 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyzzz = cbuffer.data(ih_geom_01_off + 34 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xzzzz = cbuffer.data(ih_geom_01_off + 35 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyyy = cbuffer.data(ih_geom_01_off + 36 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyyz = cbuffer.data(ih_geom_01_off + 37 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyzz = cbuffer.data(ih_geom_01_off + 38 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyzzz = cbuffer.data(ih_geom_01_off + 39 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yzzzz = cbuffer.data(ih_geom_01_off + 40 * ccomps * dcomps);

            auto g_0_x_xxxxxy_zzzzz = cbuffer.data(ih_geom_01_off + 41 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxx = cbuffer.data(ih_geom_01_off + 42 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxy = cbuffer.data(ih_geom_01_off + 43 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxz = cbuffer.data(ih_geom_01_off + 44 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxyy = cbuffer.data(ih_geom_01_off + 45 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxyz = cbuffer.data(ih_geom_01_off + 46 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxzz = cbuffer.data(ih_geom_01_off + 47 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyyy = cbuffer.data(ih_geom_01_off + 48 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyyz = cbuffer.data(ih_geom_01_off + 49 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyzz = cbuffer.data(ih_geom_01_off + 50 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxzzz = cbuffer.data(ih_geom_01_off + 51 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyyy = cbuffer.data(ih_geom_01_off + 52 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyyz = cbuffer.data(ih_geom_01_off + 53 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyzz = cbuffer.data(ih_geom_01_off + 54 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyzzz = cbuffer.data(ih_geom_01_off + 55 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xzzzz = cbuffer.data(ih_geom_01_off + 56 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyyy = cbuffer.data(ih_geom_01_off + 57 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyyz = cbuffer.data(ih_geom_01_off + 58 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyzz = cbuffer.data(ih_geom_01_off + 59 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyzzz = cbuffer.data(ih_geom_01_off + 60 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yzzzz = cbuffer.data(ih_geom_01_off + 61 * ccomps * dcomps);

            auto g_0_x_xxxxxz_zzzzz = cbuffer.data(ih_geom_01_off + 62 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxxx = cbuffer.data(ih_geom_01_off + 63 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxxy = cbuffer.data(ih_geom_01_off + 64 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxxz = cbuffer.data(ih_geom_01_off + 65 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxyy = cbuffer.data(ih_geom_01_off + 66 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxyz = cbuffer.data(ih_geom_01_off + 67 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxzz = cbuffer.data(ih_geom_01_off + 68 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyyy = cbuffer.data(ih_geom_01_off + 69 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyyz = cbuffer.data(ih_geom_01_off + 70 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyzz = cbuffer.data(ih_geom_01_off + 71 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxzzz = cbuffer.data(ih_geom_01_off + 72 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyyy = cbuffer.data(ih_geom_01_off + 73 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyyz = cbuffer.data(ih_geom_01_off + 74 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyzz = cbuffer.data(ih_geom_01_off + 75 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyzzz = cbuffer.data(ih_geom_01_off + 76 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xzzzz = cbuffer.data(ih_geom_01_off + 77 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyyy = cbuffer.data(ih_geom_01_off + 78 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyyz = cbuffer.data(ih_geom_01_off + 79 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyzz = cbuffer.data(ih_geom_01_off + 80 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyzzz = cbuffer.data(ih_geom_01_off + 81 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yzzzz = cbuffer.data(ih_geom_01_off + 82 * ccomps * dcomps);

            auto g_0_x_xxxxyy_zzzzz = cbuffer.data(ih_geom_01_off + 83 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxxx = cbuffer.data(ih_geom_01_off + 84 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxxy = cbuffer.data(ih_geom_01_off + 85 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxxz = cbuffer.data(ih_geom_01_off + 86 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxyy = cbuffer.data(ih_geom_01_off + 87 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxyz = cbuffer.data(ih_geom_01_off + 88 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxzz = cbuffer.data(ih_geom_01_off + 89 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyyy = cbuffer.data(ih_geom_01_off + 90 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyyz = cbuffer.data(ih_geom_01_off + 91 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyzz = cbuffer.data(ih_geom_01_off + 92 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxzzz = cbuffer.data(ih_geom_01_off + 93 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyyy = cbuffer.data(ih_geom_01_off + 94 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyyz = cbuffer.data(ih_geom_01_off + 95 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyzz = cbuffer.data(ih_geom_01_off + 96 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyzzz = cbuffer.data(ih_geom_01_off + 97 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xzzzz = cbuffer.data(ih_geom_01_off + 98 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyyy = cbuffer.data(ih_geom_01_off + 99 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyyz = cbuffer.data(ih_geom_01_off + 100 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyzz = cbuffer.data(ih_geom_01_off + 101 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyzzz = cbuffer.data(ih_geom_01_off + 102 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yzzzz = cbuffer.data(ih_geom_01_off + 103 * ccomps * dcomps);

            auto g_0_x_xxxxyz_zzzzz = cbuffer.data(ih_geom_01_off + 104 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxx = cbuffer.data(ih_geom_01_off + 105 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxy = cbuffer.data(ih_geom_01_off + 106 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxz = cbuffer.data(ih_geom_01_off + 107 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxyy = cbuffer.data(ih_geom_01_off + 108 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxyz = cbuffer.data(ih_geom_01_off + 109 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxzz = cbuffer.data(ih_geom_01_off + 110 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyyy = cbuffer.data(ih_geom_01_off + 111 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyyz = cbuffer.data(ih_geom_01_off + 112 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyzz = cbuffer.data(ih_geom_01_off + 113 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxzzz = cbuffer.data(ih_geom_01_off + 114 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyyy = cbuffer.data(ih_geom_01_off + 115 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyyz = cbuffer.data(ih_geom_01_off + 116 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyzz = cbuffer.data(ih_geom_01_off + 117 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyzzz = cbuffer.data(ih_geom_01_off + 118 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xzzzz = cbuffer.data(ih_geom_01_off + 119 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyyy = cbuffer.data(ih_geom_01_off + 120 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyyz = cbuffer.data(ih_geom_01_off + 121 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyzz = cbuffer.data(ih_geom_01_off + 122 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyzzz = cbuffer.data(ih_geom_01_off + 123 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yzzzz = cbuffer.data(ih_geom_01_off + 124 * ccomps * dcomps);

            auto g_0_x_xxxxzz_zzzzz = cbuffer.data(ih_geom_01_off + 125 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxxx = cbuffer.data(ih_geom_01_off + 126 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxxy = cbuffer.data(ih_geom_01_off + 127 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxxz = cbuffer.data(ih_geom_01_off + 128 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxyy = cbuffer.data(ih_geom_01_off + 129 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxyz = cbuffer.data(ih_geom_01_off + 130 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxzz = cbuffer.data(ih_geom_01_off + 131 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyyy = cbuffer.data(ih_geom_01_off + 132 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyyz = cbuffer.data(ih_geom_01_off + 133 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyzz = cbuffer.data(ih_geom_01_off + 134 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxzzz = cbuffer.data(ih_geom_01_off + 135 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyyy = cbuffer.data(ih_geom_01_off + 136 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyyz = cbuffer.data(ih_geom_01_off + 137 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyzz = cbuffer.data(ih_geom_01_off + 138 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyzzz = cbuffer.data(ih_geom_01_off + 139 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xzzzz = cbuffer.data(ih_geom_01_off + 140 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyyy = cbuffer.data(ih_geom_01_off + 141 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyyz = cbuffer.data(ih_geom_01_off + 142 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyzz = cbuffer.data(ih_geom_01_off + 143 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyzzz = cbuffer.data(ih_geom_01_off + 144 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yzzzz = cbuffer.data(ih_geom_01_off + 145 * ccomps * dcomps);

            auto g_0_x_xxxyyy_zzzzz = cbuffer.data(ih_geom_01_off + 146 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxxx = cbuffer.data(ih_geom_01_off + 147 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxxy = cbuffer.data(ih_geom_01_off + 148 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxxz = cbuffer.data(ih_geom_01_off + 149 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxyy = cbuffer.data(ih_geom_01_off + 150 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxyz = cbuffer.data(ih_geom_01_off + 151 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxzz = cbuffer.data(ih_geom_01_off + 152 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyyy = cbuffer.data(ih_geom_01_off + 153 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyyz = cbuffer.data(ih_geom_01_off + 154 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyzz = cbuffer.data(ih_geom_01_off + 155 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxzzz = cbuffer.data(ih_geom_01_off + 156 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyyy = cbuffer.data(ih_geom_01_off + 157 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyyz = cbuffer.data(ih_geom_01_off + 158 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyzz = cbuffer.data(ih_geom_01_off + 159 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyzzz = cbuffer.data(ih_geom_01_off + 160 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xzzzz = cbuffer.data(ih_geom_01_off + 161 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyyy = cbuffer.data(ih_geom_01_off + 162 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyyz = cbuffer.data(ih_geom_01_off + 163 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyzz = cbuffer.data(ih_geom_01_off + 164 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyzzz = cbuffer.data(ih_geom_01_off + 165 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yzzzz = cbuffer.data(ih_geom_01_off + 166 * ccomps * dcomps);

            auto g_0_x_xxxyyz_zzzzz = cbuffer.data(ih_geom_01_off + 167 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxxx = cbuffer.data(ih_geom_01_off + 168 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxxy = cbuffer.data(ih_geom_01_off + 169 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxxz = cbuffer.data(ih_geom_01_off + 170 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxyy = cbuffer.data(ih_geom_01_off + 171 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxyz = cbuffer.data(ih_geom_01_off + 172 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxzz = cbuffer.data(ih_geom_01_off + 173 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyyy = cbuffer.data(ih_geom_01_off + 174 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyyz = cbuffer.data(ih_geom_01_off + 175 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyzz = cbuffer.data(ih_geom_01_off + 176 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxzzz = cbuffer.data(ih_geom_01_off + 177 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyyy = cbuffer.data(ih_geom_01_off + 178 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyyz = cbuffer.data(ih_geom_01_off + 179 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyzz = cbuffer.data(ih_geom_01_off + 180 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyzzz = cbuffer.data(ih_geom_01_off + 181 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xzzzz = cbuffer.data(ih_geom_01_off + 182 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyyy = cbuffer.data(ih_geom_01_off + 183 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyyz = cbuffer.data(ih_geom_01_off + 184 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyzz = cbuffer.data(ih_geom_01_off + 185 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyzzz = cbuffer.data(ih_geom_01_off + 186 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yzzzz = cbuffer.data(ih_geom_01_off + 187 * ccomps * dcomps);

            auto g_0_x_xxxyzz_zzzzz = cbuffer.data(ih_geom_01_off + 188 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxx = cbuffer.data(ih_geom_01_off + 189 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxy = cbuffer.data(ih_geom_01_off + 190 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxz = cbuffer.data(ih_geom_01_off + 191 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxyy = cbuffer.data(ih_geom_01_off + 192 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxyz = cbuffer.data(ih_geom_01_off + 193 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxzz = cbuffer.data(ih_geom_01_off + 194 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyyy = cbuffer.data(ih_geom_01_off + 195 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyyz = cbuffer.data(ih_geom_01_off + 196 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyzz = cbuffer.data(ih_geom_01_off + 197 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxzzz = cbuffer.data(ih_geom_01_off + 198 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyyy = cbuffer.data(ih_geom_01_off + 199 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyyz = cbuffer.data(ih_geom_01_off + 200 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyzz = cbuffer.data(ih_geom_01_off + 201 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyzzz = cbuffer.data(ih_geom_01_off + 202 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xzzzz = cbuffer.data(ih_geom_01_off + 203 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyyy = cbuffer.data(ih_geom_01_off + 204 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyyz = cbuffer.data(ih_geom_01_off + 205 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyzz = cbuffer.data(ih_geom_01_off + 206 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyzzz = cbuffer.data(ih_geom_01_off + 207 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yzzzz = cbuffer.data(ih_geom_01_off + 208 * ccomps * dcomps);

            auto g_0_x_xxxzzz_zzzzz = cbuffer.data(ih_geom_01_off + 209 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 210 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 211 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 212 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 213 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 214 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 215 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 216 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 217 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 218 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 219 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 220 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 221 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 222 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 223 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 224 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 225 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 226 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 227 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 228 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 229 * ccomps * dcomps);

            auto g_0_x_xxyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 230 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 231 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 232 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 233 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 234 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 235 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 236 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 237 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 238 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 239 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 240 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 241 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 242 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 243 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 244 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 245 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 246 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 247 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 248 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 249 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 250 * ccomps * dcomps);

            auto g_0_x_xxyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 251 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 252 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 253 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 254 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 255 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 256 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 257 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 258 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 259 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 260 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 261 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 262 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 263 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 264 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 265 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 266 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 267 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 268 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 269 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 270 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 271 * ccomps * dcomps);

            auto g_0_x_xxyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 272 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 273 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 274 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 275 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 276 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 277 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 278 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 279 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 280 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 281 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 282 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 283 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 284 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 285 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 286 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 287 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 288 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 289 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 290 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 291 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 292 * ccomps * dcomps);

            auto g_0_x_xxyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 293 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 294 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 295 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 296 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 297 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 298 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 299 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 300 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 301 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 302 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 303 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 304 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 305 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 306 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 307 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 308 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 309 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 310 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 311 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 312 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 313 * ccomps * dcomps);

            auto g_0_x_xxzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 314 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 315 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 316 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 317 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 318 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 319 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 320 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 321 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 322 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 323 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 324 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 325 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 326 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 327 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 328 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 329 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 330 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 331 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 332 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 333 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 334 * ccomps * dcomps);

            auto g_0_x_xyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 335 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 336 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 337 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 338 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 339 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 340 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 341 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 342 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 343 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 344 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 345 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 346 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 347 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 348 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 349 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 350 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 351 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 352 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 353 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 354 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 355 * ccomps * dcomps);

            auto g_0_x_xyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 356 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 357 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 358 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 359 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 360 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 361 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 362 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 363 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 364 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 365 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 366 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 367 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 368 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 369 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 370 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 371 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 372 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 373 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 374 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 375 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 376 * ccomps * dcomps);

            auto g_0_x_xyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 377 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 378 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 379 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 380 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 381 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 382 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 383 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 384 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 385 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 386 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 387 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 388 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 389 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 390 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 391 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 392 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 393 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 394 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 395 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 396 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 397 * ccomps * dcomps);

            auto g_0_x_xyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 398 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 399 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 400 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 401 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 402 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 403 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 404 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 405 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 406 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 407 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 408 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 409 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 410 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 411 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 412 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 413 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 414 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 415 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 416 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 417 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 418 * ccomps * dcomps);

            auto g_0_x_xyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 419 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 420 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 421 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 422 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 423 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 424 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 425 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 426 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 427 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 428 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 429 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 430 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 431 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 432 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 433 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 434 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 435 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 436 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 437 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 438 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 439 * ccomps * dcomps);

            auto g_0_x_xzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 440 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 441 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 442 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 443 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 444 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 445 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 446 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 447 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 448 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 449 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 450 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 451 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 452 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 453 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 454 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 455 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 456 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 457 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 458 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 459 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 460 * ccomps * dcomps);

            auto g_0_x_yyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 461 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 462 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 463 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 464 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 465 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 466 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 467 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 468 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 469 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 470 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 471 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 472 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 473 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 474 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 475 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 476 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 477 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 478 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 479 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 480 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 481 * ccomps * dcomps);

            auto g_0_x_yyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 482 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 483 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 484 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 485 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 486 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 487 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 488 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 489 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 490 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 491 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 492 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 493 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 494 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 495 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 496 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 497 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 498 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 499 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 500 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 501 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 502 * ccomps * dcomps);

            auto g_0_x_yyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 503 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 504 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 505 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 506 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 507 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 508 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 509 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 510 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 511 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 512 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 513 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 514 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 515 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 516 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 517 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 518 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 519 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 520 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 521 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 522 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 523 * ccomps * dcomps);

            auto g_0_x_yyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 524 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 525 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 526 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 527 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 528 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 529 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 530 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 531 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 532 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 533 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 534 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 535 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 536 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 537 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 538 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 539 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 540 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 541 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 542 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 543 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 544 * ccomps * dcomps);

            auto g_0_x_yyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 545 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 546 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 547 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 548 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 549 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 550 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 551 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 552 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 553 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 554 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 555 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 556 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 557 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 558 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 559 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 560 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 561 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 562 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 563 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 564 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 565 * ccomps * dcomps);

            auto g_0_x_yzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 566 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 567 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 568 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 569 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 570 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 571 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 572 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 573 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 574 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 575 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 576 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 577 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 578 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 579 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 580 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 581 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 582 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 583 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 584 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 585 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 586 * ccomps * dcomps);

            auto g_0_x_zzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 587 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxx = cbuffer.data(ih_geom_01_off + 588 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxy = cbuffer.data(ih_geom_01_off + 589 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxz = cbuffer.data(ih_geom_01_off + 590 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxyy = cbuffer.data(ih_geom_01_off + 591 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxyz = cbuffer.data(ih_geom_01_off + 592 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxzz = cbuffer.data(ih_geom_01_off + 593 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyyy = cbuffer.data(ih_geom_01_off + 594 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyyz = cbuffer.data(ih_geom_01_off + 595 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyzz = cbuffer.data(ih_geom_01_off + 596 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxzzz = cbuffer.data(ih_geom_01_off + 597 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyyy = cbuffer.data(ih_geom_01_off + 598 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyyz = cbuffer.data(ih_geom_01_off + 599 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyzz = cbuffer.data(ih_geom_01_off + 600 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyzzz = cbuffer.data(ih_geom_01_off + 601 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xzzzz = cbuffer.data(ih_geom_01_off + 602 * ccomps * dcomps);

            auto g_0_y_xxxxxx_yyyyy = cbuffer.data(ih_geom_01_off + 603 * ccomps * dcomps);

            auto g_0_y_xxxxxx_yyyyz = cbuffer.data(ih_geom_01_off + 604 * ccomps * dcomps);

            auto g_0_y_xxxxxx_yyyzz = cbuffer.data(ih_geom_01_off + 605 * ccomps * dcomps);

            auto g_0_y_xxxxxx_yyzzz = cbuffer.data(ih_geom_01_off + 606 * ccomps * dcomps);

            auto g_0_y_xxxxxx_yzzzz = cbuffer.data(ih_geom_01_off + 607 * ccomps * dcomps);

            auto g_0_y_xxxxxx_zzzzz = cbuffer.data(ih_geom_01_off + 608 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxx = cbuffer.data(ih_geom_01_off + 609 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxy = cbuffer.data(ih_geom_01_off + 610 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxz = cbuffer.data(ih_geom_01_off + 611 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxyy = cbuffer.data(ih_geom_01_off + 612 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxyz = cbuffer.data(ih_geom_01_off + 613 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxzz = cbuffer.data(ih_geom_01_off + 614 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyyy = cbuffer.data(ih_geom_01_off + 615 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyyz = cbuffer.data(ih_geom_01_off + 616 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyzz = cbuffer.data(ih_geom_01_off + 617 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxzzz = cbuffer.data(ih_geom_01_off + 618 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyyy = cbuffer.data(ih_geom_01_off + 619 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyyz = cbuffer.data(ih_geom_01_off + 620 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyzz = cbuffer.data(ih_geom_01_off + 621 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyzzz = cbuffer.data(ih_geom_01_off + 622 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xzzzz = cbuffer.data(ih_geom_01_off + 623 * ccomps * dcomps);

            auto g_0_y_xxxxxy_yyyyy = cbuffer.data(ih_geom_01_off + 624 * ccomps * dcomps);

            auto g_0_y_xxxxxy_yyyyz = cbuffer.data(ih_geom_01_off + 625 * ccomps * dcomps);

            auto g_0_y_xxxxxy_yyyzz = cbuffer.data(ih_geom_01_off + 626 * ccomps * dcomps);

            auto g_0_y_xxxxxy_yyzzz = cbuffer.data(ih_geom_01_off + 627 * ccomps * dcomps);

            auto g_0_y_xxxxxy_yzzzz = cbuffer.data(ih_geom_01_off + 628 * ccomps * dcomps);

            auto g_0_y_xxxxxy_zzzzz = cbuffer.data(ih_geom_01_off + 629 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxx = cbuffer.data(ih_geom_01_off + 630 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxy = cbuffer.data(ih_geom_01_off + 631 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxz = cbuffer.data(ih_geom_01_off + 632 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxyy = cbuffer.data(ih_geom_01_off + 633 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxyz = cbuffer.data(ih_geom_01_off + 634 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxzz = cbuffer.data(ih_geom_01_off + 635 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyyy = cbuffer.data(ih_geom_01_off + 636 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyyz = cbuffer.data(ih_geom_01_off + 637 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyzz = cbuffer.data(ih_geom_01_off + 638 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxzzz = cbuffer.data(ih_geom_01_off + 639 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyyy = cbuffer.data(ih_geom_01_off + 640 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyyz = cbuffer.data(ih_geom_01_off + 641 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyzz = cbuffer.data(ih_geom_01_off + 642 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyzzz = cbuffer.data(ih_geom_01_off + 643 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xzzzz = cbuffer.data(ih_geom_01_off + 644 * ccomps * dcomps);

            auto g_0_y_xxxxxz_yyyyy = cbuffer.data(ih_geom_01_off + 645 * ccomps * dcomps);

            auto g_0_y_xxxxxz_yyyyz = cbuffer.data(ih_geom_01_off + 646 * ccomps * dcomps);

            auto g_0_y_xxxxxz_yyyzz = cbuffer.data(ih_geom_01_off + 647 * ccomps * dcomps);

            auto g_0_y_xxxxxz_yyzzz = cbuffer.data(ih_geom_01_off + 648 * ccomps * dcomps);

            auto g_0_y_xxxxxz_yzzzz = cbuffer.data(ih_geom_01_off + 649 * ccomps * dcomps);

            auto g_0_y_xxxxxz_zzzzz = cbuffer.data(ih_geom_01_off + 650 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxx = cbuffer.data(ih_geom_01_off + 651 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxy = cbuffer.data(ih_geom_01_off + 652 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxz = cbuffer.data(ih_geom_01_off + 653 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxyy = cbuffer.data(ih_geom_01_off + 654 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxyz = cbuffer.data(ih_geom_01_off + 655 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxzz = cbuffer.data(ih_geom_01_off + 656 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyyy = cbuffer.data(ih_geom_01_off + 657 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyyz = cbuffer.data(ih_geom_01_off + 658 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyzz = cbuffer.data(ih_geom_01_off + 659 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxzzz = cbuffer.data(ih_geom_01_off + 660 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyyy = cbuffer.data(ih_geom_01_off + 661 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyyz = cbuffer.data(ih_geom_01_off + 662 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyzz = cbuffer.data(ih_geom_01_off + 663 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyzzz = cbuffer.data(ih_geom_01_off + 664 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xzzzz = cbuffer.data(ih_geom_01_off + 665 * ccomps * dcomps);

            auto g_0_y_xxxxyy_yyyyy = cbuffer.data(ih_geom_01_off + 666 * ccomps * dcomps);

            auto g_0_y_xxxxyy_yyyyz = cbuffer.data(ih_geom_01_off + 667 * ccomps * dcomps);

            auto g_0_y_xxxxyy_yyyzz = cbuffer.data(ih_geom_01_off + 668 * ccomps * dcomps);

            auto g_0_y_xxxxyy_yyzzz = cbuffer.data(ih_geom_01_off + 669 * ccomps * dcomps);

            auto g_0_y_xxxxyy_yzzzz = cbuffer.data(ih_geom_01_off + 670 * ccomps * dcomps);

            auto g_0_y_xxxxyy_zzzzz = cbuffer.data(ih_geom_01_off + 671 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxx = cbuffer.data(ih_geom_01_off + 672 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxy = cbuffer.data(ih_geom_01_off + 673 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxz = cbuffer.data(ih_geom_01_off + 674 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxyy = cbuffer.data(ih_geom_01_off + 675 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxyz = cbuffer.data(ih_geom_01_off + 676 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxzz = cbuffer.data(ih_geom_01_off + 677 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyyy = cbuffer.data(ih_geom_01_off + 678 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyyz = cbuffer.data(ih_geom_01_off + 679 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyzz = cbuffer.data(ih_geom_01_off + 680 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxzzz = cbuffer.data(ih_geom_01_off + 681 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyyy = cbuffer.data(ih_geom_01_off + 682 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyyz = cbuffer.data(ih_geom_01_off + 683 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyzz = cbuffer.data(ih_geom_01_off + 684 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyzzz = cbuffer.data(ih_geom_01_off + 685 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xzzzz = cbuffer.data(ih_geom_01_off + 686 * ccomps * dcomps);

            auto g_0_y_xxxxyz_yyyyy = cbuffer.data(ih_geom_01_off + 687 * ccomps * dcomps);

            auto g_0_y_xxxxyz_yyyyz = cbuffer.data(ih_geom_01_off + 688 * ccomps * dcomps);

            auto g_0_y_xxxxyz_yyyzz = cbuffer.data(ih_geom_01_off + 689 * ccomps * dcomps);

            auto g_0_y_xxxxyz_yyzzz = cbuffer.data(ih_geom_01_off + 690 * ccomps * dcomps);

            auto g_0_y_xxxxyz_yzzzz = cbuffer.data(ih_geom_01_off + 691 * ccomps * dcomps);

            auto g_0_y_xxxxyz_zzzzz = cbuffer.data(ih_geom_01_off + 692 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxx = cbuffer.data(ih_geom_01_off + 693 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxy = cbuffer.data(ih_geom_01_off + 694 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxz = cbuffer.data(ih_geom_01_off + 695 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxyy = cbuffer.data(ih_geom_01_off + 696 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxyz = cbuffer.data(ih_geom_01_off + 697 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxzz = cbuffer.data(ih_geom_01_off + 698 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyyy = cbuffer.data(ih_geom_01_off + 699 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyyz = cbuffer.data(ih_geom_01_off + 700 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyzz = cbuffer.data(ih_geom_01_off + 701 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxzzz = cbuffer.data(ih_geom_01_off + 702 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyyy = cbuffer.data(ih_geom_01_off + 703 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyyz = cbuffer.data(ih_geom_01_off + 704 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyzz = cbuffer.data(ih_geom_01_off + 705 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyzzz = cbuffer.data(ih_geom_01_off + 706 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xzzzz = cbuffer.data(ih_geom_01_off + 707 * ccomps * dcomps);

            auto g_0_y_xxxxzz_yyyyy = cbuffer.data(ih_geom_01_off + 708 * ccomps * dcomps);

            auto g_0_y_xxxxzz_yyyyz = cbuffer.data(ih_geom_01_off + 709 * ccomps * dcomps);

            auto g_0_y_xxxxzz_yyyzz = cbuffer.data(ih_geom_01_off + 710 * ccomps * dcomps);

            auto g_0_y_xxxxzz_yyzzz = cbuffer.data(ih_geom_01_off + 711 * ccomps * dcomps);

            auto g_0_y_xxxxzz_yzzzz = cbuffer.data(ih_geom_01_off + 712 * ccomps * dcomps);

            auto g_0_y_xxxxzz_zzzzz = cbuffer.data(ih_geom_01_off + 713 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxx = cbuffer.data(ih_geom_01_off + 714 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxy = cbuffer.data(ih_geom_01_off + 715 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxz = cbuffer.data(ih_geom_01_off + 716 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxyy = cbuffer.data(ih_geom_01_off + 717 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxyz = cbuffer.data(ih_geom_01_off + 718 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxzz = cbuffer.data(ih_geom_01_off + 719 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyyy = cbuffer.data(ih_geom_01_off + 720 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyyz = cbuffer.data(ih_geom_01_off + 721 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyzz = cbuffer.data(ih_geom_01_off + 722 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxzzz = cbuffer.data(ih_geom_01_off + 723 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyyy = cbuffer.data(ih_geom_01_off + 724 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyyz = cbuffer.data(ih_geom_01_off + 725 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyzz = cbuffer.data(ih_geom_01_off + 726 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyzzz = cbuffer.data(ih_geom_01_off + 727 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xzzzz = cbuffer.data(ih_geom_01_off + 728 * ccomps * dcomps);

            auto g_0_y_xxxyyy_yyyyy = cbuffer.data(ih_geom_01_off + 729 * ccomps * dcomps);

            auto g_0_y_xxxyyy_yyyyz = cbuffer.data(ih_geom_01_off + 730 * ccomps * dcomps);

            auto g_0_y_xxxyyy_yyyzz = cbuffer.data(ih_geom_01_off + 731 * ccomps * dcomps);

            auto g_0_y_xxxyyy_yyzzz = cbuffer.data(ih_geom_01_off + 732 * ccomps * dcomps);

            auto g_0_y_xxxyyy_yzzzz = cbuffer.data(ih_geom_01_off + 733 * ccomps * dcomps);

            auto g_0_y_xxxyyy_zzzzz = cbuffer.data(ih_geom_01_off + 734 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxx = cbuffer.data(ih_geom_01_off + 735 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxy = cbuffer.data(ih_geom_01_off + 736 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxz = cbuffer.data(ih_geom_01_off + 737 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxyy = cbuffer.data(ih_geom_01_off + 738 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxyz = cbuffer.data(ih_geom_01_off + 739 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxzz = cbuffer.data(ih_geom_01_off + 740 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyyy = cbuffer.data(ih_geom_01_off + 741 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyyz = cbuffer.data(ih_geom_01_off + 742 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyzz = cbuffer.data(ih_geom_01_off + 743 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxzzz = cbuffer.data(ih_geom_01_off + 744 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyyy = cbuffer.data(ih_geom_01_off + 745 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyyz = cbuffer.data(ih_geom_01_off + 746 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyzz = cbuffer.data(ih_geom_01_off + 747 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyzzz = cbuffer.data(ih_geom_01_off + 748 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xzzzz = cbuffer.data(ih_geom_01_off + 749 * ccomps * dcomps);

            auto g_0_y_xxxyyz_yyyyy = cbuffer.data(ih_geom_01_off + 750 * ccomps * dcomps);

            auto g_0_y_xxxyyz_yyyyz = cbuffer.data(ih_geom_01_off + 751 * ccomps * dcomps);

            auto g_0_y_xxxyyz_yyyzz = cbuffer.data(ih_geom_01_off + 752 * ccomps * dcomps);

            auto g_0_y_xxxyyz_yyzzz = cbuffer.data(ih_geom_01_off + 753 * ccomps * dcomps);

            auto g_0_y_xxxyyz_yzzzz = cbuffer.data(ih_geom_01_off + 754 * ccomps * dcomps);

            auto g_0_y_xxxyyz_zzzzz = cbuffer.data(ih_geom_01_off + 755 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxx = cbuffer.data(ih_geom_01_off + 756 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxy = cbuffer.data(ih_geom_01_off + 757 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxz = cbuffer.data(ih_geom_01_off + 758 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxyy = cbuffer.data(ih_geom_01_off + 759 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxyz = cbuffer.data(ih_geom_01_off + 760 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxzz = cbuffer.data(ih_geom_01_off + 761 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyyy = cbuffer.data(ih_geom_01_off + 762 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyyz = cbuffer.data(ih_geom_01_off + 763 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyzz = cbuffer.data(ih_geom_01_off + 764 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxzzz = cbuffer.data(ih_geom_01_off + 765 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyyy = cbuffer.data(ih_geom_01_off + 766 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyyz = cbuffer.data(ih_geom_01_off + 767 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyzz = cbuffer.data(ih_geom_01_off + 768 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyzzz = cbuffer.data(ih_geom_01_off + 769 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xzzzz = cbuffer.data(ih_geom_01_off + 770 * ccomps * dcomps);

            auto g_0_y_xxxyzz_yyyyy = cbuffer.data(ih_geom_01_off + 771 * ccomps * dcomps);

            auto g_0_y_xxxyzz_yyyyz = cbuffer.data(ih_geom_01_off + 772 * ccomps * dcomps);

            auto g_0_y_xxxyzz_yyyzz = cbuffer.data(ih_geom_01_off + 773 * ccomps * dcomps);

            auto g_0_y_xxxyzz_yyzzz = cbuffer.data(ih_geom_01_off + 774 * ccomps * dcomps);

            auto g_0_y_xxxyzz_yzzzz = cbuffer.data(ih_geom_01_off + 775 * ccomps * dcomps);

            auto g_0_y_xxxyzz_zzzzz = cbuffer.data(ih_geom_01_off + 776 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxx = cbuffer.data(ih_geom_01_off + 777 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxy = cbuffer.data(ih_geom_01_off + 778 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxz = cbuffer.data(ih_geom_01_off + 779 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxyy = cbuffer.data(ih_geom_01_off + 780 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxyz = cbuffer.data(ih_geom_01_off + 781 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxzz = cbuffer.data(ih_geom_01_off + 782 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyyy = cbuffer.data(ih_geom_01_off + 783 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyyz = cbuffer.data(ih_geom_01_off + 784 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyzz = cbuffer.data(ih_geom_01_off + 785 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxzzz = cbuffer.data(ih_geom_01_off + 786 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyyy = cbuffer.data(ih_geom_01_off + 787 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyyz = cbuffer.data(ih_geom_01_off + 788 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyzz = cbuffer.data(ih_geom_01_off + 789 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyzzz = cbuffer.data(ih_geom_01_off + 790 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xzzzz = cbuffer.data(ih_geom_01_off + 791 * ccomps * dcomps);

            auto g_0_y_xxxzzz_yyyyy = cbuffer.data(ih_geom_01_off + 792 * ccomps * dcomps);

            auto g_0_y_xxxzzz_yyyyz = cbuffer.data(ih_geom_01_off + 793 * ccomps * dcomps);

            auto g_0_y_xxxzzz_yyyzz = cbuffer.data(ih_geom_01_off + 794 * ccomps * dcomps);

            auto g_0_y_xxxzzz_yyzzz = cbuffer.data(ih_geom_01_off + 795 * ccomps * dcomps);

            auto g_0_y_xxxzzz_yzzzz = cbuffer.data(ih_geom_01_off + 796 * ccomps * dcomps);

            auto g_0_y_xxxzzz_zzzzz = cbuffer.data(ih_geom_01_off + 797 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 798 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 799 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 800 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 801 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 802 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 803 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 804 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 805 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 806 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 807 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 808 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 809 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 810 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 811 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 812 * ccomps * dcomps);

            auto g_0_y_xxyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 813 * ccomps * dcomps);

            auto g_0_y_xxyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 814 * ccomps * dcomps);

            auto g_0_y_xxyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 815 * ccomps * dcomps);

            auto g_0_y_xxyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 816 * ccomps * dcomps);

            auto g_0_y_xxyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 817 * ccomps * dcomps);

            auto g_0_y_xxyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 818 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 819 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 820 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 821 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 822 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 823 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 824 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 825 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 826 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 827 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 828 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 829 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 830 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 831 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 832 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 833 * ccomps * dcomps);

            auto g_0_y_xxyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 834 * ccomps * dcomps);

            auto g_0_y_xxyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 835 * ccomps * dcomps);

            auto g_0_y_xxyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 836 * ccomps * dcomps);

            auto g_0_y_xxyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 837 * ccomps * dcomps);

            auto g_0_y_xxyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 838 * ccomps * dcomps);

            auto g_0_y_xxyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 839 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 840 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 841 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 842 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 843 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 844 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 845 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 846 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 847 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 848 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 849 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 850 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 851 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 852 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 853 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 854 * ccomps * dcomps);

            auto g_0_y_xxyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 855 * ccomps * dcomps);

            auto g_0_y_xxyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 856 * ccomps * dcomps);

            auto g_0_y_xxyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 857 * ccomps * dcomps);

            auto g_0_y_xxyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 858 * ccomps * dcomps);

            auto g_0_y_xxyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 859 * ccomps * dcomps);

            auto g_0_y_xxyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 860 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 861 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 862 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 863 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 864 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 865 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 866 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 867 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 868 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 869 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 870 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 871 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 872 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 873 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 874 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 875 * ccomps * dcomps);

            auto g_0_y_xxyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 876 * ccomps * dcomps);

            auto g_0_y_xxyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 877 * ccomps * dcomps);

            auto g_0_y_xxyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 878 * ccomps * dcomps);

            auto g_0_y_xxyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 879 * ccomps * dcomps);

            auto g_0_y_xxyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 880 * ccomps * dcomps);

            auto g_0_y_xxyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 881 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 882 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 883 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 884 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 885 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 886 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 887 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 888 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 889 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 890 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 891 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 892 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 893 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 894 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 895 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 896 * ccomps * dcomps);

            auto g_0_y_xxzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 897 * ccomps * dcomps);

            auto g_0_y_xxzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 898 * ccomps * dcomps);

            auto g_0_y_xxzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 899 * ccomps * dcomps);

            auto g_0_y_xxzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 900 * ccomps * dcomps);

            auto g_0_y_xxzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 901 * ccomps * dcomps);

            auto g_0_y_xxzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 902 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 903 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 904 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 905 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 906 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 907 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 908 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 909 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 910 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 911 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 912 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 913 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 914 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 915 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 916 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 917 * ccomps * dcomps);

            auto g_0_y_xyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 918 * ccomps * dcomps);

            auto g_0_y_xyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 919 * ccomps * dcomps);

            auto g_0_y_xyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 920 * ccomps * dcomps);

            auto g_0_y_xyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 921 * ccomps * dcomps);

            auto g_0_y_xyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 922 * ccomps * dcomps);

            auto g_0_y_xyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 923 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 924 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 925 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 926 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 927 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 928 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 929 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 930 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 931 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 932 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 933 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 934 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 935 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 936 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 937 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 938 * ccomps * dcomps);

            auto g_0_y_xyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 939 * ccomps * dcomps);

            auto g_0_y_xyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 940 * ccomps * dcomps);

            auto g_0_y_xyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 941 * ccomps * dcomps);

            auto g_0_y_xyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 942 * ccomps * dcomps);

            auto g_0_y_xyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 943 * ccomps * dcomps);

            auto g_0_y_xyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 944 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 945 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 946 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 947 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 948 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 949 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 950 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 951 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 952 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 953 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 954 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 955 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 956 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 957 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 958 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 959 * ccomps * dcomps);

            auto g_0_y_xyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 960 * ccomps * dcomps);

            auto g_0_y_xyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 961 * ccomps * dcomps);

            auto g_0_y_xyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 962 * ccomps * dcomps);

            auto g_0_y_xyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 963 * ccomps * dcomps);

            auto g_0_y_xyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 964 * ccomps * dcomps);

            auto g_0_y_xyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 965 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 966 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 967 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 968 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 969 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 970 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 971 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 972 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 973 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 974 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 975 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 976 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 977 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 978 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 979 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 980 * ccomps * dcomps);

            auto g_0_y_xyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 981 * ccomps * dcomps);

            auto g_0_y_xyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 982 * ccomps * dcomps);

            auto g_0_y_xyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 983 * ccomps * dcomps);

            auto g_0_y_xyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 984 * ccomps * dcomps);

            auto g_0_y_xyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 985 * ccomps * dcomps);

            auto g_0_y_xyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 986 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 987 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 988 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 989 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 990 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 991 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 992 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 993 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 994 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 995 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 996 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 997 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 998 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 999 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1000 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1001 * ccomps * dcomps);

            auto g_0_y_xyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1002 * ccomps * dcomps);

            auto g_0_y_xyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1003 * ccomps * dcomps);

            auto g_0_y_xyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1004 * ccomps * dcomps);

            auto g_0_y_xyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1005 * ccomps * dcomps);

            auto g_0_y_xyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1006 * ccomps * dcomps);

            auto g_0_y_xyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1007 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1008 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1009 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1010 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1011 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1012 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1013 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1014 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1015 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1016 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1017 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1018 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1019 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1020 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1021 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1022 * ccomps * dcomps);

            auto g_0_y_xzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1023 * ccomps * dcomps);

            auto g_0_y_xzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1024 * ccomps * dcomps);

            auto g_0_y_xzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1025 * ccomps * dcomps);

            auto g_0_y_xzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1026 * ccomps * dcomps);

            auto g_0_y_xzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1027 * ccomps * dcomps);

            auto g_0_y_xzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1028 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 1029 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 1030 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 1031 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 1032 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 1033 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 1034 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 1035 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 1036 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 1037 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 1038 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 1039 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 1040 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 1041 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 1042 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 1043 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 1044 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 1045 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 1046 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 1047 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 1048 * ccomps * dcomps);

            auto g_0_y_yyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 1049 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 1050 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 1051 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 1052 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 1053 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 1054 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 1055 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 1056 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 1057 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 1058 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 1059 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 1060 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 1061 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 1062 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 1063 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 1064 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 1065 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 1066 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 1067 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 1068 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 1069 * ccomps * dcomps);

            auto g_0_y_yyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 1070 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 1071 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 1072 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 1073 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 1074 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 1075 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 1076 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 1077 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 1078 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 1079 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 1080 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 1081 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 1082 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 1083 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 1084 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 1085 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 1086 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 1087 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 1088 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 1089 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 1090 * ccomps * dcomps);

            auto g_0_y_yyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 1091 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1092 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1093 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1094 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1095 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1096 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1097 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1098 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1099 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1100 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1101 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1102 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1103 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1104 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1105 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1106 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1107 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1108 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1109 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1110 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1111 * ccomps * dcomps);

            auto g_0_y_yyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1112 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1113 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1114 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1115 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1116 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1117 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1118 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1119 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1120 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1121 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1122 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1123 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1124 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1125 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1126 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1127 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1128 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1129 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1130 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1131 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1132 * ccomps * dcomps);

            auto g_0_y_yyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1133 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1134 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1135 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1136 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1137 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1138 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1139 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1140 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1141 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1142 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1143 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1144 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1145 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1146 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1147 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1148 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1149 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1150 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1151 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1152 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1153 * ccomps * dcomps);

            auto g_0_y_yzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1154 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1155 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1156 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1157 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1158 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1159 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1160 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1161 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1162 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1163 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1164 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1165 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1166 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1167 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1168 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1169 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1170 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1171 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1172 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1173 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1174 * ccomps * dcomps);

            auto g_0_y_zzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1175 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxx = cbuffer.data(ih_geom_01_off + 1176 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxy = cbuffer.data(ih_geom_01_off + 1177 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxz = cbuffer.data(ih_geom_01_off + 1178 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxyy = cbuffer.data(ih_geom_01_off + 1179 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxyz = cbuffer.data(ih_geom_01_off + 1180 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxzz = cbuffer.data(ih_geom_01_off + 1181 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyyy = cbuffer.data(ih_geom_01_off + 1182 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyyz = cbuffer.data(ih_geom_01_off + 1183 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyzz = cbuffer.data(ih_geom_01_off + 1184 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxzzz = cbuffer.data(ih_geom_01_off + 1185 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyyy = cbuffer.data(ih_geom_01_off + 1186 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyyz = cbuffer.data(ih_geom_01_off + 1187 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyzz = cbuffer.data(ih_geom_01_off + 1188 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyzzz = cbuffer.data(ih_geom_01_off + 1189 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xzzzz = cbuffer.data(ih_geom_01_off + 1190 * ccomps * dcomps);

            auto g_0_z_xxxxxx_yyyyy = cbuffer.data(ih_geom_01_off + 1191 * ccomps * dcomps);

            auto g_0_z_xxxxxx_yyyyz = cbuffer.data(ih_geom_01_off + 1192 * ccomps * dcomps);

            auto g_0_z_xxxxxx_yyyzz = cbuffer.data(ih_geom_01_off + 1193 * ccomps * dcomps);

            auto g_0_z_xxxxxx_yyzzz = cbuffer.data(ih_geom_01_off + 1194 * ccomps * dcomps);

            auto g_0_z_xxxxxx_yzzzz = cbuffer.data(ih_geom_01_off + 1195 * ccomps * dcomps);

            auto g_0_z_xxxxxx_zzzzz = cbuffer.data(ih_geom_01_off + 1196 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxx = cbuffer.data(ih_geom_01_off + 1197 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxy = cbuffer.data(ih_geom_01_off + 1198 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxz = cbuffer.data(ih_geom_01_off + 1199 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxyy = cbuffer.data(ih_geom_01_off + 1200 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxyz = cbuffer.data(ih_geom_01_off + 1201 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxzz = cbuffer.data(ih_geom_01_off + 1202 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyyy = cbuffer.data(ih_geom_01_off + 1203 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyyz = cbuffer.data(ih_geom_01_off + 1204 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyzz = cbuffer.data(ih_geom_01_off + 1205 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxzzz = cbuffer.data(ih_geom_01_off + 1206 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyyy = cbuffer.data(ih_geom_01_off + 1207 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyyz = cbuffer.data(ih_geom_01_off + 1208 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyzz = cbuffer.data(ih_geom_01_off + 1209 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyzzz = cbuffer.data(ih_geom_01_off + 1210 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xzzzz = cbuffer.data(ih_geom_01_off + 1211 * ccomps * dcomps);

            auto g_0_z_xxxxxy_yyyyy = cbuffer.data(ih_geom_01_off + 1212 * ccomps * dcomps);

            auto g_0_z_xxxxxy_yyyyz = cbuffer.data(ih_geom_01_off + 1213 * ccomps * dcomps);

            auto g_0_z_xxxxxy_yyyzz = cbuffer.data(ih_geom_01_off + 1214 * ccomps * dcomps);

            auto g_0_z_xxxxxy_yyzzz = cbuffer.data(ih_geom_01_off + 1215 * ccomps * dcomps);

            auto g_0_z_xxxxxy_yzzzz = cbuffer.data(ih_geom_01_off + 1216 * ccomps * dcomps);

            auto g_0_z_xxxxxy_zzzzz = cbuffer.data(ih_geom_01_off + 1217 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxx = cbuffer.data(ih_geom_01_off + 1218 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxy = cbuffer.data(ih_geom_01_off + 1219 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxz = cbuffer.data(ih_geom_01_off + 1220 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxyy = cbuffer.data(ih_geom_01_off + 1221 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxyz = cbuffer.data(ih_geom_01_off + 1222 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxzz = cbuffer.data(ih_geom_01_off + 1223 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyyy = cbuffer.data(ih_geom_01_off + 1224 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyyz = cbuffer.data(ih_geom_01_off + 1225 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyzz = cbuffer.data(ih_geom_01_off + 1226 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxzzz = cbuffer.data(ih_geom_01_off + 1227 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyyy = cbuffer.data(ih_geom_01_off + 1228 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyyz = cbuffer.data(ih_geom_01_off + 1229 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyzz = cbuffer.data(ih_geom_01_off + 1230 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyzzz = cbuffer.data(ih_geom_01_off + 1231 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xzzzz = cbuffer.data(ih_geom_01_off + 1232 * ccomps * dcomps);

            auto g_0_z_xxxxxz_yyyyy = cbuffer.data(ih_geom_01_off + 1233 * ccomps * dcomps);

            auto g_0_z_xxxxxz_yyyyz = cbuffer.data(ih_geom_01_off + 1234 * ccomps * dcomps);

            auto g_0_z_xxxxxz_yyyzz = cbuffer.data(ih_geom_01_off + 1235 * ccomps * dcomps);

            auto g_0_z_xxxxxz_yyzzz = cbuffer.data(ih_geom_01_off + 1236 * ccomps * dcomps);

            auto g_0_z_xxxxxz_yzzzz = cbuffer.data(ih_geom_01_off + 1237 * ccomps * dcomps);

            auto g_0_z_xxxxxz_zzzzz = cbuffer.data(ih_geom_01_off + 1238 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxx = cbuffer.data(ih_geom_01_off + 1239 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxy = cbuffer.data(ih_geom_01_off + 1240 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxz = cbuffer.data(ih_geom_01_off + 1241 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxyy = cbuffer.data(ih_geom_01_off + 1242 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxyz = cbuffer.data(ih_geom_01_off + 1243 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxzz = cbuffer.data(ih_geom_01_off + 1244 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyyy = cbuffer.data(ih_geom_01_off + 1245 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyyz = cbuffer.data(ih_geom_01_off + 1246 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyzz = cbuffer.data(ih_geom_01_off + 1247 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxzzz = cbuffer.data(ih_geom_01_off + 1248 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyyy = cbuffer.data(ih_geom_01_off + 1249 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyyz = cbuffer.data(ih_geom_01_off + 1250 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyzz = cbuffer.data(ih_geom_01_off + 1251 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyzzz = cbuffer.data(ih_geom_01_off + 1252 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xzzzz = cbuffer.data(ih_geom_01_off + 1253 * ccomps * dcomps);

            auto g_0_z_xxxxyy_yyyyy = cbuffer.data(ih_geom_01_off + 1254 * ccomps * dcomps);

            auto g_0_z_xxxxyy_yyyyz = cbuffer.data(ih_geom_01_off + 1255 * ccomps * dcomps);

            auto g_0_z_xxxxyy_yyyzz = cbuffer.data(ih_geom_01_off + 1256 * ccomps * dcomps);

            auto g_0_z_xxxxyy_yyzzz = cbuffer.data(ih_geom_01_off + 1257 * ccomps * dcomps);

            auto g_0_z_xxxxyy_yzzzz = cbuffer.data(ih_geom_01_off + 1258 * ccomps * dcomps);

            auto g_0_z_xxxxyy_zzzzz = cbuffer.data(ih_geom_01_off + 1259 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxx = cbuffer.data(ih_geom_01_off + 1260 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxy = cbuffer.data(ih_geom_01_off + 1261 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxz = cbuffer.data(ih_geom_01_off + 1262 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxyy = cbuffer.data(ih_geom_01_off + 1263 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxyz = cbuffer.data(ih_geom_01_off + 1264 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxzz = cbuffer.data(ih_geom_01_off + 1265 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyyy = cbuffer.data(ih_geom_01_off + 1266 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyyz = cbuffer.data(ih_geom_01_off + 1267 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyzz = cbuffer.data(ih_geom_01_off + 1268 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxzzz = cbuffer.data(ih_geom_01_off + 1269 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyyy = cbuffer.data(ih_geom_01_off + 1270 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyyz = cbuffer.data(ih_geom_01_off + 1271 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyzz = cbuffer.data(ih_geom_01_off + 1272 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyzzz = cbuffer.data(ih_geom_01_off + 1273 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xzzzz = cbuffer.data(ih_geom_01_off + 1274 * ccomps * dcomps);

            auto g_0_z_xxxxyz_yyyyy = cbuffer.data(ih_geom_01_off + 1275 * ccomps * dcomps);

            auto g_0_z_xxxxyz_yyyyz = cbuffer.data(ih_geom_01_off + 1276 * ccomps * dcomps);

            auto g_0_z_xxxxyz_yyyzz = cbuffer.data(ih_geom_01_off + 1277 * ccomps * dcomps);

            auto g_0_z_xxxxyz_yyzzz = cbuffer.data(ih_geom_01_off + 1278 * ccomps * dcomps);

            auto g_0_z_xxxxyz_yzzzz = cbuffer.data(ih_geom_01_off + 1279 * ccomps * dcomps);

            auto g_0_z_xxxxyz_zzzzz = cbuffer.data(ih_geom_01_off + 1280 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxx = cbuffer.data(ih_geom_01_off + 1281 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxy = cbuffer.data(ih_geom_01_off + 1282 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxz = cbuffer.data(ih_geom_01_off + 1283 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxyy = cbuffer.data(ih_geom_01_off + 1284 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxyz = cbuffer.data(ih_geom_01_off + 1285 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxzz = cbuffer.data(ih_geom_01_off + 1286 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyyy = cbuffer.data(ih_geom_01_off + 1287 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyyz = cbuffer.data(ih_geom_01_off + 1288 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyzz = cbuffer.data(ih_geom_01_off + 1289 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxzzz = cbuffer.data(ih_geom_01_off + 1290 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyyy = cbuffer.data(ih_geom_01_off + 1291 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyyz = cbuffer.data(ih_geom_01_off + 1292 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyzz = cbuffer.data(ih_geom_01_off + 1293 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyzzz = cbuffer.data(ih_geom_01_off + 1294 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xzzzz = cbuffer.data(ih_geom_01_off + 1295 * ccomps * dcomps);

            auto g_0_z_xxxxzz_yyyyy = cbuffer.data(ih_geom_01_off + 1296 * ccomps * dcomps);

            auto g_0_z_xxxxzz_yyyyz = cbuffer.data(ih_geom_01_off + 1297 * ccomps * dcomps);

            auto g_0_z_xxxxzz_yyyzz = cbuffer.data(ih_geom_01_off + 1298 * ccomps * dcomps);

            auto g_0_z_xxxxzz_yyzzz = cbuffer.data(ih_geom_01_off + 1299 * ccomps * dcomps);

            auto g_0_z_xxxxzz_yzzzz = cbuffer.data(ih_geom_01_off + 1300 * ccomps * dcomps);

            auto g_0_z_xxxxzz_zzzzz = cbuffer.data(ih_geom_01_off + 1301 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxx = cbuffer.data(ih_geom_01_off + 1302 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxy = cbuffer.data(ih_geom_01_off + 1303 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxz = cbuffer.data(ih_geom_01_off + 1304 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxyy = cbuffer.data(ih_geom_01_off + 1305 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxyz = cbuffer.data(ih_geom_01_off + 1306 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxzz = cbuffer.data(ih_geom_01_off + 1307 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyyy = cbuffer.data(ih_geom_01_off + 1308 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyyz = cbuffer.data(ih_geom_01_off + 1309 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyzz = cbuffer.data(ih_geom_01_off + 1310 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxzzz = cbuffer.data(ih_geom_01_off + 1311 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyyy = cbuffer.data(ih_geom_01_off + 1312 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyyz = cbuffer.data(ih_geom_01_off + 1313 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyzz = cbuffer.data(ih_geom_01_off + 1314 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyzzz = cbuffer.data(ih_geom_01_off + 1315 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xzzzz = cbuffer.data(ih_geom_01_off + 1316 * ccomps * dcomps);

            auto g_0_z_xxxyyy_yyyyy = cbuffer.data(ih_geom_01_off + 1317 * ccomps * dcomps);

            auto g_0_z_xxxyyy_yyyyz = cbuffer.data(ih_geom_01_off + 1318 * ccomps * dcomps);

            auto g_0_z_xxxyyy_yyyzz = cbuffer.data(ih_geom_01_off + 1319 * ccomps * dcomps);

            auto g_0_z_xxxyyy_yyzzz = cbuffer.data(ih_geom_01_off + 1320 * ccomps * dcomps);

            auto g_0_z_xxxyyy_yzzzz = cbuffer.data(ih_geom_01_off + 1321 * ccomps * dcomps);

            auto g_0_z_xxxyyy_zzzzz = cbuffer.data(ih_geom_01_off + 1322 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxx = cbuffer.data(ih_geom_01_off + 1323 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxy = cbuffer.data(ih_geom_01_off + 1324 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxz = cbuffer.data(ih_geom_01_off + 1325 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxyy = cbuffer.data(ih_geom_01_off + 1326 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxyz = cbuffer.data(ih_geom_01_off + 1327 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxzz = cbuffer.data(ih_geom_01_off + 1328 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyyy = cbuffer.data(ih_geom_01_off + 1329 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyyz = cbuffer.data(ih_geom_01_off + 1330 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyzz = cbuffer.data(ih_geom_01_off + 1331 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxzzz = cbuffer.data(ih_geom_01_off + 1332 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyyy = cbuffer.data(ih_geom_01_off + 1333 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyyz = cbuffer.data(ih_geom_01_off + 1334 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyzz = cbuffer.data(ih_geom_01_off + 1335 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyzzz = cbuffer.data(ih_geom_01_off + 1336 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xzzzz = cbuffer.data(ih_geom_01_off + 1337 * ccomps * dcomps);

            auto g_0_z_xxxyyz_yyyyy = cbuffer.data(ih_geom_01_off + 1338 * ccomps * dcomps);

            auto g_0_z_xxxyyz_yyyyz = cbuffer.data(ih_geom_01_off + 1339 * ccomps * dcomps);

            auto g_0_z_xxxyyz_yyyzz = cbuffer.data(ih_geom_01_off + 1340 * ccomps * dcomps);

            auto g_0_z_xxxyyz_yyzzz = cbuffer.data(ih_geom_01_off + 1341 * ccomps * dcomps);

            auto g_0_z_xxxyyz_yzzzz = cbuffer.data(ih_geom_01_off + 1342 * ccomps * dcomps);

            auto g_0_z_xxxyyz_zzzzz = cbuffer.data(ih_geom_01_off + 1343 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxx = cbuffer.data(ih_geom_01_off + 1344 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxy = cbuffer.data(ih_geom_01_off + 1345 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxz = cbuffer.data(ih_geom_01_off + 1346 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxyy = cbuffer.data(ih_geom_01_off + 1347 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxyz = cbuffer.data(ih_geom_01_off + 1348 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxzz = cbuffer.data(ih_geom_01_off + 1349 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyyy = cbuffer.data(ih_geom_01_off + 1350 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyyz = cbuffer.data(ih_geom_01_off + 1351 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyzz = cbuffer.data(ih_geom_01_off + 1352 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxzzz = cbuffer.data(ih_geom_01_off + 1353 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyyy = cbuffer.data(ih_geom_01_off + 1354 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyyz = cbuffer.data(ih_geom_01_off + 1355 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyzz = cbuffer.data(ih_geom_01_off + 1356 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyzzz = cbuffer.data(ih_geom_01_off + 1357 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xzzzz = cbuffer.data(ih_geom_01_off + 1358 * ccomps * dcomps);

            auto g_0_z_xxxyzz_yyyyy = cbuffer.data(ih_geom_01_off + 1359 * ccomps * dcomps);

            auto g_0_z_xxxyzz_yyyyz = cbuffer.data(ih_geom_01_off + 1360 * ccomps * dcomps);

            auto g_0_z_xxxyzz_yyyzz = cbuffer.data(ih_geom_01_off + 1361 * ccomps * dcomps);

            auto g_0_z_xxxyzz_yyzzz = cbuffer.data(ih_geom_01_off + 1362 * ccomps * dcomps);

            auto g_0_z_xxxyzz_yzzzz = cbuffer.data(ih_geom_01_off + 1363 * ccomps * dcomps);

            auto g_0_z_xxxyzz_zzzzz = cbuffer.data(ih_geom_01_off + 1364 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1365 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1366 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1367 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1368 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1369 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1370 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1371 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1372 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1373 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1374 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1375 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1376 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1377 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1378 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1379 * ccomps * dcomps);

            auto g_0_z_xxxzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1380 * ccomps * dcomps);

            auto g_0_z_xxxzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1381 * ccomps * dcomps);

            auto g_0_z_xxxzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1382 * ccomps * dcomps);

            auto g_0_z_xxxzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1383 * ccomps * dcomps);

            auto g_0_z_xxxzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1384 * ccomps * dcomps);

            auto g_0_z_xxxzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1385 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 1386 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 1387 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 1388 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 1389 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 1390 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 1391 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 1392 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 1393 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 1394 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 1395 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 1396 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 1397 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 1398 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 1399 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 1400 * ccomps * dcomps);

            auto g_0_z_xxyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 1401 * ccomps * dcomps);

            auto g_0_z_xxyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 1402 * ccomps * dcomps);

            auto g_0_z_xxyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 1403 * ccomps * dcomps);

            auto g_0_z_xxyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 1404 * ccomps * dcomps);

            auto g_0_z_xxyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 1405 * ccomps * dcomps);

            auto g_0_z_xxyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 1406 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 1407 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 1408 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 1409 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 1410 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 1411 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 1412 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 1413 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 1414 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 1415 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 1416 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 1417 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 1418 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 1419 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 1420 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 1421 * ccomps * dcomps);

            auto g_0_z_xxyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 1422 * ccomps * dcomps);

            auto g_0_z_xxyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 1423 * ccomps * dcomps);

            auto g_0_z_xxyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 1424 * ccomps * dcomps);

            auto g_0_z_xxyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 1425 * ccomps * dcomps);

            auto g_0_z_xxyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 1426 * ccomps * dcomps);

            auto g_0_z_xxyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 1427 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 1428 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 1429 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 1430 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 1431 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 1432 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 1433 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 1434 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 1435 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 1436 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 1437 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 1438 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 1439 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 1440 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 1441 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 1442 * ccomps * dcomps);

            auto g_0_z_xxyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 1443 * ccomps * dcomps);

            auto g_0_z_xxyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 1444 * ccomps * dcomps);

            auto g_0_z_xxyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 1445 * ccomps * dcomps);

            auto g_0_z_xxyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 1446 * ccomps * dcomps);

            auto g_0_z_xxyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 1447 * ccomps * dcomps);

            auto g_0_z_xxyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 1448 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1449 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1450 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1451 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1452 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1453 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1454 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1455 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1456 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1457 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1458 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1459 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1460 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1461 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1462 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1463 * ccomps * dcomps);

            auto g_0_z_xxyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1464 * ccomps * dcomps);

            auto g_0_z_xxyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1465 * ccomps * dcomps);

            auto g_0_z_xxyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1466 * ccomps * dcomps);

            auto g_0_z_xxyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1467 * ccomps * dcomps);

            auto g_0_z_xxyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1468 * ccomps * dcomps);

            auto g_0_z_xxyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1469 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1470 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1471 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1472 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1473 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1474 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1475 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1476 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1477 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1478 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1479 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1480 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1481 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1482 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1483 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1484 * ccomps * dcomps);

            auto g_0_z_xxzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1485 * ccomps * dcomps);

            auto g_0_z_xxzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1486 * ccomps * dcomps);

            auto g_0_z_xxzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1487 * ccomps * dcomps);

            auto g_0_z_xxzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1488 * ccomps * dcomps);

            auto g_0_z_xxzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1489 * ccomps * dcomps);

            auto g_0_z_xxzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1490 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 1491 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 1492 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 1493 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 1494 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 1495 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 1496 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 1497 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 1498 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 1499 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 1500 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 1501 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 1502 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 1503 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 1504 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 1505 * ccomps * dcomps);

            auto g_0_z_xyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 1506 * ccomps * dcomps);

            auto g_0_z_xyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 1507 * ccomps * dcomps);

            auto g_0_z_xyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 1508 * ccomps * dcomps);

            auto g_0_z_xyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 1509 * ccomps * dcomps);

            auto g_0_z_xyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 1510 * ccomps * dcomps);

            auto g_0_z_xyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 1511 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 1512 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 1513 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 1514 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 1515 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 1516 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 1517 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 1518 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 1519 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 1520 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 1521 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 1522 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 1523 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 1524 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 1525 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 1526 * ccomps * dcomps);

            auto g_0_z_xyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 1527 * ccomps * dcomps);

            auto g_0_z_xyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 1528 * ccomps * dcomps);

            auto g_0_z_xyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 1529 * ccomps * dcomps);

            auto g_0_z_xyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 1530 * ccomps * dcomps);

            auto g_0_z_xyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 1531 * ccomps * dcomps);

            auto g_0_z_xyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 1532 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 1533 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 1534 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 1535 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 1536 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 1537 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 1538 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 1539 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 1540 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 1541 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 1542 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 1543 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 1544 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 1545 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 1546 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 1547 * ccomps * dcomps);

            auto g_0_z_xyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 1548 * ccomps * dcomps);

            auto g_0_z_xyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 1549 * ccomps * dcomps);

            auto g_0_z_xyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 1550 * ccomps * dcomps);

            auto g_0_z_xyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 1551 * ccomps * dcomps);

            auto g_0_z_xyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 1552 * ccomps * dcomps);

            auto g_0_z_xyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 1553 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1554 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1555 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1556 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1557 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1558 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1559 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1560 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1561 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1562 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1563 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1564 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1565 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1566 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1567 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1568 * ccomps * dcomps);

            auto g_0_z_xyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1569 * ccomps * dcomps);

            auto g_0_z_xyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1570 * ccomps * dcomps);

            auto g_0_z_xyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1571 * ccomps * dcomps);

            auto g_0_z_xyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1572 * ccomps * dcomps);

            auto g_0_z_xyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1573 * ccomps * dcomps);

            auto g_0_z_xyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1574 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1575 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1576 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1577 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1578 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1579 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1580 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1581 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1582 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1583 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1584 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1585 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1586 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1587 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1588 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1589 * ccomps * dcomps);

            auto g_0_z_xyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1590 * ccomps * dcomps);

            auto g_0_z_xyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1591 * ccomps * dcomps);

            auto g_0_z_xyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1592 * ccomps * dcomps);

            auto g_0_z_xyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1593 * ccomps * dcomps);

            auto g_0_z_xyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1594 * ccomps * dcomps);

            auto g_0_z_xyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1595 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1596 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1597 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1598 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1599 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1600 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1601 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1602 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1603 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1604 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1605 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1606 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1607 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1608 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1609 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1610 * ccomps * dcomps);

            auto g_0_z_xzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1611 * ccomps * dcomps);

            auto g_0_z_xzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1612 * ccomps * dcomps);

            auto g_0_z_xzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1613 * ccomps * dcomps);

            auto g_0_z_xzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1614 * ccomps * dcomps);

            auto g_0_z_xzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1615 * ccomps * dcomps);

            auto g_0_z_xzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1616 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxx = cbuffer.data(ih_geom_01_off + 1617 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxy = cbuffer.data(ih_geom_01_off + 1618 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxz = cbuffer.data(ih_geom_01_off + 1619 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxyy = cbuffer.data(ih_geom_01_off + 1620 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxyz = cbuffer.data(ih_geom_01_off + 1621 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxzz = cbuffer.data(ih_geom_01_off + 1622 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyyy = cbuffer.data(ih_geom_01_off + 1623 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyyz = cbuffer.data(ih_geom_01_off + 1624 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyzz = cbuffer.data(ih_geom_01_off + 1625 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxzzz = cbuffer.data(ih_geom_01_off + 1626 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyyy = cbuffer.data(ih_geom_01_off + 1627 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyyz = cbuffer.data(ih_geom_01_off + 1628 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyzz = cbuffer.data(ih_geom_01_off + 1629 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyzzz = cbuffer.data(ih_geom_01_off + 1630 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xzzzz = cbuffer.data(ih_geom_01_off + 1631 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyyy = cbuffer.data(ih_geom_01_off + 1632 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyyz = cbuffer.data(ih_geom_01_off + 1633 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyzz = cbuffer.data(ih_geom_01_off + 1634 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyzzz = cbuffer.data(ih_geom_01_off + 1635 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yzzzz = cbuffer.data(ih_geom_01_off + 1636 * ccomps * dcomps);

            auto g_0_z_yyyyyy_zzzzz = cbuffer.data(ih_geom_01_off + 1637 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxx = cbuffer.data(ih_geom_01_off + 1638 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxy = cbuffer.data(ih_geom_01_off + 1639 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxz = cbuffer.data(ih_geom_01_off + 1640 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxyy = cbuffer.data(ih_geom_01_off + 1641 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxyz = cbuffer.data(ih_geom_01_off + 1642 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxzz = cbuffer.data(ih_geom_01_off + 1643 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyyy = cbuffer.data(ih_geom_01_off + 1644 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyyz = cbuffer.data(ih_geom_01_off + 1645 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyzz = cbuffer.data(ih_geom_01_off + 1646 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxzzz = cbuffer.data(ih_geom_01_off + 1647 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyyy = cbuffer.data(ih_geom_01_off + 1648 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyyz = cbuffer.data(ih_geom_01_off + 1649 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyzz = cbuffer.data(ih_geom_01_off + 1650 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyzzz = cbuffer.data(ih_geom_01_off + 1651 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xzzzz = cbuffer.data(ih_geom_01_off + 1652 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyyy = cbuffer.data(ih_geom_01_off + 1653 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyyz = cbuffer.data(ih_geom_01_off + 1654 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyzz = cbuffer.data(ih_geom_01_off + 1655 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyzzz = cbuffer.data(ih_geom_01_off + 1656 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yzzzz = cbuffer.data(ih_geom_01_off + 1657 * ccomps * dcomps);

            auto g_0_z_yyyyyz_zzzzz = cbuffer.data(ih_geom_01_off + 1658 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxx = cbuffer.data(ih_geom_01_off + 1659 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxy = cbuffer.data(ih_geom_01_off + 1660 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxz = cbuffer.data(ih_geom_01_off + 1661 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxyy = cbuffer.data(ih_geom_01_off + 1662 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxyz = cbuffer.data(ih_geom_01_off + 1663 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxzz = cbuffer.data(ih_geom_01_off + 1664 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyyy = cbuffer.data(ih_geom_01_off + 1665 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyyz = cbuffer.data(ih_geom_01_off + 1666 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyzz = cbuffer.data(ih_geom_01_off + 1667 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxzzz = cbuffer.data(ih_geom_01_off + 1668 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyyy = cbuffer.data(ih_geom_01_off + 1669 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyyz = cbuffer.data(ih_geom_01_off + 1670 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyzz = cbuffer.data(ih_geom_01_off + 1671 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyzzz = cbuffer.data(ih_geom_01_off + 1672 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xzzzz = cbuffer.data(ih_geom_01_off + 1673 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyyy = cbuffer.data(ih_geom_01_off + 1674 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyyz = cbuffer.data(ih_geom_01_off + 1675 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyzz = cbuffer.data(ih_geom_01_off + 1676 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyzzz = cbuffer.data(ih_geom_01_off + 1677 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yzzzz = cbuffer.data(ih_geom_01_off + 1678 * ccomps * dcomps);

            auto g_0_z_yyyyzz_zzzzz = cbuffer.data(ih_geom_01_off + 1679 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1680 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1681 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1682 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1683 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1684 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1685 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1686 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1687 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1688 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1689 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1690 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1691 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1692 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1693 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1694 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1695 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1696 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1697 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1698 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1699 * ccomps * dcomps);

            auto g_0_z_yyyzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1700 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1701 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1702 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1703 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1704 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1705 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1706 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1707 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1708 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1709 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1710 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1711 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1712 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1713 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1714 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1715 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1716 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1717 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1718 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1719 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1720 * ccomps * dcomps);

            auto g_0_z_yyzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1721 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1722 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1723 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1724 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1725 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1726 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1727 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1728 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1729 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1730 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1731 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1732 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1733 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1734 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1735 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1736 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1737 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1738 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1739 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1740 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1741 * ccomps * dcomps);

            auto g_0_z_yzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1742 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxx = cbuffer.data(ih_geom_01_off + 1743 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxy = cbuffer.data(ih_geom_01_off + 1744 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxz = cbuffer.data(ih_geom_01_off + 1745 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxyy = cbuffer.data(ih_geom_01_off + 1746 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxyz = cbuffer.data(ih_geom_01_off + 1747 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxzz = cbuffer.data(ih_geom_01_off + 1748 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyyy = cbuffer.data(ih_geom_01_off + 1749 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyyz = cbuffer.data(ih_geom_01_off + 1750 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyzz = cbuffer.data(ih_geom_01_off + 1751 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxzzz = cbuffer.data(ih_geom_01_off + 1752 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyyy = cbuffer.data(ih_geom_01_off + 1753 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyyz = cbuffer.data(ih_geom_01_off + 1754 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyzz = cbuffer.data(ih_geom_01_off + 1755 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyzzz = cbuffer.data(ih_geom_01_off + 1756 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xzzzz = cbuffer.data(ih_geom_01_off + 1757 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyyy = cbuffer.data(ih_geom_01_off + 1758 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyyz = cbuffer.data(ih_geom_01_off + 1759 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyzz = cbuffer.data(ih_geom_01_off + 1760 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyzzz = cbuffer.data(ih_geom_01_off + 1761 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yzzzz = cbuffer.data(ih_geom_01_off + 1762 * ccomps * dcomps);

            auto g_0_z_zzzzzz_zzzzz = cbuffer.data(ih_geom_01_off + 1763 * ccomps * dcomps);

            /// Set up components of auxilary buffer : IISS

            const auto ii_geom_01_off = idx_geom_01_iixx + i * dcomps + j;

            auto g_0_x_xxxxxx_xxxxxx = cbuffer.data(ii_geom_01_off + 0 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxxy = cbuffer.data(ii_geom_01_off + 1 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxxz = cbuffer.data(ii_geom_01_off + 2 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxyy = cbuffer.data(ii_geom_01_off + 3 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxyz = cbuffer.data(ii_geom_01_off + 4 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxxzz = cbuffer.data(ii_geom_01_off + 5 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxyyy = cbuffer.data(ii_geom_01_off + 6 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxyyz = cbuffer.data(ii_geom_01_off + 7 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxyzz = cbuffer.data(ii_geom_01_off + 8 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxxzzz = cbuffer.data(ii_geom_01_off + 9 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyyyy = cbuffer.data(ii_geom_01_off + 10 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyyyz = cbuffer.data(ii_geom_01_off + 11 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyyzz = cbuffer.data(ii_geom_01_off + 12 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxyzzz = cbuffer.data(ii_geom_01_off + 13 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xxzzzz = cbuffer.data(ii_geom_01_off + 14 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyyyy = cbuffer.data(ii_geom_01_off + 15 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyyyz = cbuffer.data(ii_geom_01_off + 16 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyyzz = cbuffer.data(ii_geom_01_off + 17 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyyzzz = cbuffer.data(ii_geom_01_off + 18 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xyzzzz = cbuffer.data(ii_geom_01_off + 19 * ccomps * dcomps);

            auto g_0_x_xxxxxx_xzzzzz = cbuffer.data(ii_geom_01_off + 20 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyyyy = cbuffer.data(ii_geom_01_off + 21 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyyyz = cbuffer.data(ii_geom_01_off + 22 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyyzz = cbuffer.data(ii_geom_01_off + 23 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyyzzz = cbuffer.data(ii_geom_01_off + 24 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yyzzzz = cbuffer.data(ii_geom_01_off + 25 * ccomps * dcomps);

            auto g_0_x_xxxxxx_yzzzzz = cbuffer.data(ii_geom_01_off + 26 * ccomps * dcomps);

            auto g_0_x_xxxxxx_zzzzzz = cbuffer.data(ii_geom_01_off + 27 * ccomps * dcomps);


            auto g_0_x_xxxxxy_xxxxxy = cbuffer.data(ii_geom_01_off + 29 * ccomps * dcomps);


            auto g_0_x_xxxxxy_xxxxyy = cbuffer.data(ii_geom_01_off + 31 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxxyz = cbuffer.data(ii_geom_01_off + 32 * ccomps * dcomps);


            auto g_0_x_xxxxxy_xxxyyy = cbuffer.data(ii_geom_01_off + 34 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxyyz = cbuffer.data(ii_geom_01_off + 35 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxxyzz = cbuffer.data(ii_geom_01_off + 36 * ccomps * dcomps);


            auto g_0_x_xxxxxy_xxyyyy = cbuffer.data(ii_geom_01_off + 38 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyyyz = cbuffer.data(ii_geom_01_off + 39 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyyzz = cbuffer.data(ii_geom_01_off + 40 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xxyzzz = cbuffer.data(ii_geom_01_off + 41 * ccomps * dcomps);


            auto g_0_x_xxxxxy_xyyyyy = cbuffer.data(ii_geom_01_off + 43 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyyyz = cbuffer.data(ii_geom_01_off + 44 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyyzz = cbuffer.data(ii_geom_01_off + 45 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyyzzz = cbuffer.data(ii_geom_01_off + 46 * ccomps * dcomps);

            auto g_0_x_xxxxxy_xyzzzz = cbuffer.data(ii_geom_01_off + 47 * ccomps * dcomps);


            auto g_0_x_xxxxxy_yyyyyy = cbuffer.data(ii_geom_01_off + 49 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyyyz = cbuffer.data(ii_geom_01_off + 50 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyyzz = cbuffer.data(ii_geom_01_off + 51 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyyzzz = cbuffer.data(ii_geom_01_off + 52 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yyzzzz = cbuffer.data(ii_geom_01_off + 53 * ccomps * dcomps);

            auto g_0_x_xxxxxy_yzzzzz = cbuffer.data(ii_geom_01_off + 54 * ccomps * dcomps);



            auto g_0_x_xxxxxz_xxxxxy = cbuffer.data(ii_geom_01_off + 57 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxxz = cbuffer.data(ii_geom_01_off + 58 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxyy = cbuffer.data(ii_geom_01_off + 59 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxyz = cbuffer.data(ii_geom_01_off + 60 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxxzz = cbuffer.data(ii_geom_01_off + 61 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxyyy = cbuffer.data(ii_geom_01_off + 62 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxyyz = cbuffer.data(ii_geom_01_off + 63 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxyzz = cbuffer.data(ii_geom_01_off + 64 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxxzzz = cbuffer.data(ii_geom_01_off + 65 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyyyy = cbuffer.data(ii_geom_01_off + 66 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyyyz = cbuffer.data(ii_geom_01_off + 67 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyyzz = cbuffer.data(ii_geom_01_off + 68 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxyzzz = cbuffer.data(ii_geom_01_off + 69 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xxzzzz = cbuffer.data(ii_geom_01_off + 70 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyyyy = cbuffer.data(ii_geom_01_off + 71 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyyyz = cbuffer.data(ii_geom_01_off + 72 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyyzz = cbuffer.data(ii_geom_01_off + 73 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyyzzz = cbuffer.data(ii_geom_01_off + 74 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xyzzzz = cbuffer.data(ii_geom_01_off + 75 * ccomps * dcomps);

            auto g_0_x_xxxxxz_xzzzzz = cbuffer.data(ii_geom_01_off + 76 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyyyy = cbuffer.data(ii_geom_01_off + 77 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyyyz = cbuffer.data(ii_geom_01_off + 78 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyyzz = cbuffer.data(ii_geom_01_off + 79 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyyzzz = cbuffer.data(ii_geom_01_off + 80 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yyzzzz = cbuffer.data(ii_geom_01_off + 81 * ccomps * dcomps);

            auto g_0_x_xxxxxz_yzzzzz = cbuffer.data(ii_geom_01_off + 82 * ccomps * dcomps);

            auto g_0_x_xxxxxz_zzzzzz = cbuffer.data(ii_geom_01_off + 83 * ccomps * dcomps);


            auto g_0_x_xxxxyy_xxxxxy = cbuffer.data(ii_geom_01_off + 85 * ccomps * dcomps);


            auto g_0_x_xxxxyy_xxxxyy = cbuffer.data(ii_geom_01_off + 87 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxxyz = cbuffer.data(ii_geom_01_off + 88 * ccomps * dcomps);


            auto g_0_x_xxxxyy_xxxyyy = cbuffer.data(ii_geom_01_off + 90 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxyyz = cbuffer.data(ii_geom_01_off + 91 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxxyzz = cbuffer.data(ii_geom_01_off + 92 * ccomps * dcomps);


            auto g_0_x_xxxxyy_xxyyyy = cbuffer.data(ii_geom_01_off + 94 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyyyz = cbuffer.data(ii_geom_01_off + 95 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyyzz = cbuffer.data(ii_geom_01_off + 96 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xxyzzz = cbuffer.data(ii_geom_01_off + 97 * ccomps * dcomps);


            auto g_0_x_xxxxyy_xyyyyy = cbuffer.data(ii_geom_01_off + 99 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyyyz = cbuffer.data(ii_geom_01_off + 100 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyyzz = cbuffer.data(ii_geom_01_off + 101 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyyzzz = cbuffer.data(ii_geom_01_off + 102 * ccomps * dcomps);

            auto g_0_x_xxxxyy_xyzzzz = cbuffer.data(ii_geom_01_off + 103 * ccomps * dcomps);


            auto g_0_x_xxxxyy_yyyyyy = cbuffer.data(ii_geom_01_off + 105 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyyyz = cbuffer.data(ii_geom_01_off + 106 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyyzz = cbuffer.data(ii_geom_01_off + 107 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyyzzz = cbuffer.data(ii_geom_01_off + 108 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yyzzzz = cbuffer.data(ii_geom_01_off + 109 * ccomps * dcomps);

            auto g_0_x_xxxxyy_yzzzzz = cbuffer.data(ii_geom_01_off + 110 * ccomps * dcomps);



            auto g_0_x_xxxxyz_xxxxxy = cbuffer.data(ii_geom_01_off + 113 * ccomps * dcomps);


            auto g_0_x_xxxxyz_xxxxyy = cbuffer.data(ii_geom_01_off + 115 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxxyz = cbuffer.data(ii_geom_01_off + 116 * ccomps * dcomps);


            auto g_0_x_xxxxyz_xxxyyy = cbuffer.data(ii_geom_01_off + 118 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxyyz = cbuffer.data(ii_geom_01_off + 119 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxxyzz = cbuffer.data(ii_geom_01_off + 120 * ccomps * dcomps);


            auto g_0_x_xxxxyz_xxyyyy = cbuffer.data(ii_geom_01_off + 122 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyyyz = cbuffer.data(ii_geom_01_off + 123 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyyzz = cbuffer.data(ii_geom_01_off + 124 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xxyzzz = cbuffer.data(ii_geom_01_off + 125 * ccomps * dcomps);


            auto g_0_x_xxxxyz_xyyyyy = cbuffer.data(ii_geom_01_off + 127 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyyyz = cbuffer.data(ii_geom_01_off + 128 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyyzz = cbuffer.data(ii_geom_01_off + 129 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyyzzz = cbuffer.data(ii_geom_01_off + 130 * ccomps * dcomps);

            auto g_0_x_xxxxyz_xyzzzz = cbuffer.data(ii_geom_01_off + 131 * ccomps * dcomps);


            auto g_0_x_xxxxyz_yyyyyy = cbuffer.data(ii_geom_01_off + 133 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyyyz = cbuffer.data(ii_geom_01_off + 134 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyyzz = cbuffer.data(ii_geom_01_off + 135 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyyzzz = cbuffer.data(ii_geom_01_off + 136 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yyzzzz = cbuffer.data(ii_geom_01_off + 137 * ccomps * dcomps);

            auto g_0_x_xxxxyz_yzzzzz = cbuffer.data(ii_geom_01_off + 138 * ccomps * dcomps);



            auto g_0_x_xxxxzz_xxxxxy = cbuffer.data(ii_geom_01_off + 141 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxxz = cbuffer.data(ii_geom_01_off + 142 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxyy = cbuffer.data(ii_geom_01_off + 143 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxyz = cbuffer.data(ii_geom_01_off + 144 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxxzz = cbuffer.data(ii_geom_01_off + 145 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxyyy = cbuffer.data(ii_geom_01_off + 146 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxyyz = cbuffer.data(ii_geom_01_off + 147 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxyzz = cbuffer.data(ii_geom_01_off + 148 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxxzzz = cbuffer.data(ii_geom_01_off + 149 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyyyy = cbuffer.data(ii_geom_01_off + 150 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyyyz = cbuffer.data(ii_geom_01_off + 151 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyyzz = cbuffer.data(ii_geom_01_off + 152 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxyzzz = cbuffer.data(ii_geom_01_off + 153 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xxzzzz = cbuffer.data(ii_geom_01_off + 154 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyyyy = cbuffer.data(ii_geom_01_off + 155 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyyyz = cbuffer.data(ii_geom_01_off + 156 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyyzz = cbuffer.data(ii_geom_01_off + 157 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyyzzz = cbuffer.data(ii_geom_01_off + 158 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xyzzzz = cbuffer.data(ii_geom_01_off + 159 * ccomps * dcomps);

            auto g_0_x_xxxxzz_xzzzzz = cbuffer.data(ii_geom_01_off + 160 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyyyy = cbuffer.data(ii_geom_01_off + 161 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyyyz = cbuffer.data(ii_geom_01_off + 162 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyyzz = cbuffer.data(ii_geom_01_off + 163 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyyzzz = cbuffer.data(ii_geom_01_off + 164 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yyzzzz = cbuffer.data(ii_geom_01_off + 165 * ccomps * dcomps);

            auto g_0_x_xxxxzz_yzzzzz = cbuffer.data(ii_geom_01_off + 166 * ccomps * dcomps);

            auto g_0_x_xxxxzz_zzzzzz = cbuffer.data(ii_geom_01_off + 167 * ccomps * dcomps);


            auto g_0_x_xxxyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 169 * ccomps * dcomps);


            auto g_0_x_xxxyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 171 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 172 * ccomps * dcomps);


            auto g_0_x_xxxyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 174 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 175 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 176 * ccomps * dcomps);


            auto g_0_x_xxxyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 178 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 179 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 180 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 181 * ccomps * dcomps);


            auto g_0_x_xxxyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 183 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 184 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 185 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 186 * ccomps * dcomps);

            auto g_0_x_xxxyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 187 * ccomps * dcomps);


            auto g_0_x_xxxyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 189 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 190 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 191 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 192 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 193 * ccomps * dcomps);

            auto g_0_x_xxxyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 194 * ccomps * dcomps);



            auto g_0_x_xxxyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 197 * ccomps * dcomps);


            auto g_0_x_xxxyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 199 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 200 * ccomps * dcomps);


            auto g_0_x_xxxyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 202 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 203 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 204 * ccomps * dcomps);


            auto g_0_x_xxxyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 206 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 207 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 208 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 209 * ccomps * dcomps);


            auto g_0_x_xxxyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 211 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 212 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 213 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 214 * ccomps * dcomps);

            auto g_0_x_xxxyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 215 * ccomps * dcomps);


            auto g_0_x_xxxyyz_yyyyyy = cbuffer.data(ii_geom_01_off + 217 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 218 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 219 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 220 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 221 * ccomps * dcomps);

            auto g_0_x_xxxyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 222 * ccomps * dcomps);



            auto g_0_x_xxxyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 225 * ccomps * dcomps);


            auto g_0_x_xxxyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 227 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 228 * ccomps * dcomps);


            auto g_0_x_xxxyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 230 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 231 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 232 * ccomps * dcomps);


            auto g_0_x_xxxyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 234 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 235 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 236 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 237 * ccomps * dcomps);


            auto g_0_x_xxxyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 239 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 240 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 241 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 242 * ccomps * dcomps);

            auto g_0_x_xxxyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 243 * ccomps * dcomps);


            auto g_0_x_xxxyzz_yyyyyy = cbuffer.data(ii_geom_01_off + 245 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 246 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 247 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 248 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 249 * ccomps * dcomps);

            auto g_0_x_xxxyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 250 * ccomps * dcomps);



            auto g_0_x_xxxzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 253 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 254 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 255 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 256 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 257 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 258 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 259 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 260 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 261 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 262 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 263 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 264 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 265 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 266 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 267 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 268 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 269 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 270 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 271 * ccomps * dcomps);

            auto g_0_x_xxxzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 272 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 273 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 274 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 275 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 276 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 277 * ccomps * dcomps);

            auto g_0_x_xxxzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 278 * ccomps * dcomps);

            auto g_0_x_xxxzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 279 * ccomps * dcomps);


            auto g_0_x_xxyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 281 * ccomps * dcomps);


            auto g_0_x_xxyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 283 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 284 * ccomps * dcomps);


            auto g_0_x_xxyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 286 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 287 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 288 * ccomps * dcomps);


            auto g_0_x_xxyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 290 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 291 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 292 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 293 * ccomps * dcomps);


            auto g_0_x_xxyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 295 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 296 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 297 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 298 * ccomps * dcomps);

            auto g_0_x_xxyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 299 * ccomps * dcomps);


            auto g_0_x_xxyyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 301 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 302 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 303 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 304 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 305 * ccomps * dcomps);

            auto g_0_x_xxyyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 306 * ccomps * dcomps);



            auto g_0_x_xxyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 309 * ccomps * dcomps);


            auto g_0_x_xxyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 311 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 312 * ccomps * dcomps);


            auto g_0_x_xxyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 314 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 315 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 316 * ccomps * dcomps);


            auto g_0_x_xxyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 318 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 319 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 320 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 321 * ccomps * dcomps);


            auto g_0_x_xxyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 323 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 324 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 325 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 326 * ccomps * dcomps);

            auto g_0_x_xxyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 327 * ccomps * dcomps);


            auto g_0_x_xxyyyz_yyyyyy = cbuffer.data(ii_geom_01_off + 329 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 330 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 331 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 332 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 333 * ccomps * dcomps);

            auto g_0_x_xxyyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 334 * ccomps * dcomps);



            auto g_0_x_xxyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 337 * ccomps * dcomps);


            auto g_0_x_xxyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 339 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 340 * ccomps * dcomps);


            auto g_0_x_xxyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 342 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 343 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 344 * ccomps * dcomps);


            auto g_0_x_xxyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 346 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 347 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 348 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 349 * ccomps * dcomps);


            auto g_0_x_xxyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 351 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 352 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 353 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 354 * ccomps * dcomps);

            auto g_0_x_xxyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 355 * ccomps * dcomps);


            auto g_0_x_xxyyzz_yyyyyy = cbuffer.data(ii_geom_01_off + 357 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 358 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 359 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 360 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 361 * ccomps * dcomps);

            auto g_0_x_xxyyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 362 * ccomps * dcomps);



            auto g_0_x_xxyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 365 * ccomps * dcomps);


            auto g_0_x_xxyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 367 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 368 * ccomps * dcomps);


            auto g_0_x_xxyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 370 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 371 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 372 * ccomps * dcomps);


            auto g_0_x_xxyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 374 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 375 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 376 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 377 * ccomps * dcomps);


            auto g_0_x_xxyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 379 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 380 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 381 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 382 * ccomps * dcomps);

            auto g_0_x_xxyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 383 * ccomps * dcomps);


            auto g_0_x_xxyzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 385 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 386 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 387 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 388 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 389 * ccomps * dcomps);

            auto g_0_x_xxyzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 390 * ccomps * dcomps);



            auto g_0_x_xxzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 393 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 394 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 395 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 396 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 397 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 398 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 399 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 400 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 401 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 402 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 403 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 404 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 405 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 406 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 407 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 408 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 409 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 410 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 411 * ccomps * dcomps);

            auto g_0_x_xxzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 412 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 413 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 414 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 415 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 416 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 417 * ccomps * dcomps);

            auto g_0_x_xxzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 418 * ccomps * dcomps);

            auto g_0_x_xxzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 419 * ccomps * dcomps);


            auto g_0_x_xyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 421 * ccomps * dcomps);


            auto g_0_x_xyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 423 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 424 * ccomps * dcomps);


            auto g_0_x_xyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 426 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 427 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 428 * ccomps * dcomps);


            auto g_0_x_xyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 430 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 431 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 432 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 433 * ccomps * dcomps);


            auto g_0_x_xyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 435 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 436 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 437 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 438 * ccomps * dcomps);

            auto g_0_x_xyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 439 * ccomps * dcomps);


            auto g_0_x_xyyyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 441 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 442 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 443 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 444 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 445 * ccomps * dcomps);

            auto g_0_x_xyyyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 446 * ccomps * dcomps);



            auto g_0_x_xyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 449 * ccomps * dcomps);


            auto g_0_x_xyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 451 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 452 * ccomps * dcomps);


            auto g_0_x_xyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 454 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 455 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 456 * ccomps * dcomps);


            auto g_0_x_xyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 458 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 459 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 460 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 461 * ccomps * dcomps);


            auto g_0_x_xyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 463 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 464 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 465 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 466 * ccomps * dcomps);

            auto g_0_x_xyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 467 * ccomps * dcomps);


            auto g_0_x_xyyyyz_yyyyyy = cbuffer.data(ii_geom_01_off + 469 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 470 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 471 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 472 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 473 * ccomps * dcomps);

            auto g_0_x_xyyyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 474 * ccomps * dcomps);



            auto g_0_x_xyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 477 * ccomps * dcomps);


            auto g_0_x_xyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 479 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 480 * ccomps * dcomps);


            auto g_0_x_xyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 482 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 483 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 484 * ccomps * dcomps);


            auto g_0_x_xyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 486 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 487 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 488 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 489 * ccomps * dcomps);


            auto g_0_x_xyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 491 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 492 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 493 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 494 * ccomps * dcomps);

            auto g_0_x_xyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 495 * ccomps * dcomps);


            auto g_0_x_xyyyzz_yyyyyy = cbuffer.data(ii_geom_01_off + 497 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 498 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 499 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 500 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 501 * ccomps * dcomps);

            auto g_0_x_xyyyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 502 * ccomps * dcomps);



            auto g_0_x_xyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 505 * ccomps * dcomps);


            auto g_0_x_xyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 507 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 508 * ccomps * dcomps);


            auto g_0_x_xyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 510 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 511 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 512 * ccomps * dcomps);


            auto g_0_x_xyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 514 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 515 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 516 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 517 * ccomps * dcomps);


            auto g_0_x_xyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 519 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 520 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 521 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 522 * ccomps * dcomps);

            auto g_0_x_xyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 523 * ccomps * dcomps);


            auto g_0_x_xyyzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 525 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 526 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 527 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 528 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 529 * ccomps * dcomps);

            auto g_0_x_xyyzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 530 * ccomps * dcomps);



            auto g_0_x_xyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 533 * ccomps * dcomps);


            auto g_0_x_xyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 535 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 536 * ccomps * dcomps);


            auto g_0_x_xyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 538 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 539 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 540 * ccomps * dcomps);


            auto g_0_x_xyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 542 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 543 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 544 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 545 * ccomps * dcomps);


            auto g_0_x_xyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 547 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 548 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 549 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 550 * ccomps * dcomps);

            auto g_0_x_xyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 551 * ccomps * dcomps);


            auto g_0_x_xyzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 553 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 554 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 555 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 556 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 557 * ccomps * dcomps);

            auto g_0_x_xyzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 558 * ccomps * dcomps);



            auto g_0_x_xzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 561 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 562 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 563 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 564 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 565 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 566 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 567 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 568 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 569 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 570 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 571 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 572 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 573 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 574 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 575 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 576 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 577 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 578 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 579 * ccomps * dcomps);

            auto g_0_x_xzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 580 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 581 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 582 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 583 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 584 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 585 * ccomps * dcomps);

            auto g_0_x_xzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 586 * ccomps * dcomps);

            auto g_0_x_xzzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 587 * ccomps * dcomps);


            auto g_0_x_yyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 589 * ccomps * dcomps);


            auto g_0_x_yyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 591 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 592 * ccomps * dcomps);


            auto g_0_x_yyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 594 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 595 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 596 * ccomps * dcomps);


            auto g_0_x_yyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 598 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 599 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 600 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 601 * ccomps * dcomps);


            auto g_0_x_yyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 603 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 604 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 605 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 606 * ccomps * dcomps);

            auto g_0_x_yyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 607 * ccomps * dcomps);


            auto g_0_x_yyyyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 609 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 610 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 611 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 612 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 613 * ccomps * dcomps);

            auto g_0_x_yyyyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 614 * ccomps * dcomps);



            auto g_0_x_yyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 617 * ccomps * dcomps);


            auto g_0_x_yyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 619 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 620 * ccomps * dcomps);


            auto g_0_x_yyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 622 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 623 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 624 * ccomps * dcomps);


            auto g_0_x_yyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 626 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 627 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 628 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 629 * ccomps * dcomps);


            auto g_0_x_yyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 631 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 632 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 633 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 634 * ccomps * dcomps);

            auto g_0_x_yyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 635 * ccomps * dcomps);


            auto g_0_x_yyyyyz_yyyyyy = cbuffer.data(ii_geom_01_off + 637 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 638 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 639 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 640 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 641 * ccomps * dcomps);

            auto g_0_x_yyyyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 642 * ccomps * dcomps);



            auto g_0_x_yyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 645 * ccomps * dcomps);


            auto g_0_x_yyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 647 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 648 * ccomps * dcomps);


            auto g_0_x_yyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 650 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 651 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 652 * ccomps * dcomps);


            auto g_0_x_yyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 654 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 655 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 656 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 657 * ccomps * dcomps);


            auto g_0_x_yyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 659 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 660 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 661 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 662 * ccomps * dcomps);

            auto g_0_x_yyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 663 * ccomps * dcomps);


            auto g_0_x_yyyyzz_yyyyyy = cbuffer.data(ii_geom_01_off + 665 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 666 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 667 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 668 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 669 * ccomps * dcomps);

            auto g_0_x_yyyyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 670 * ccomps * dcomps);



            auto g_0_x_yyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 673 * ccomps * dcomps);


            auto g_0_x_yyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 675 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 676 * ccomps * dcomps);


            auto g_0_x_yyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 678 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 679 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 680 * ccomps * dcomps);


            auto g_0_x_yyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 682 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 683 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 684 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 685 * ccomps * dcomps);


            auto g_0_x_yyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 687 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 688 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 689 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 690 * ccomps * dcomps);

            auto g_0_x_yyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 691 * ccomps * dcomps);


            auto g_0_x_yyyzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 693 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 694 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 695 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 696 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 697 * ccomps * dcomps);

            auto g_0_x_yyyzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 698 * ccomps * dcomps);



            auto g_0_x_yyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 701 * ccomps * dcomps);


            auto g_0_x_yyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 703 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 704 * ccomps * dcomps);


            auto g_0_x_yyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 706 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 707 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 708 * ccomps * dcomps);


            auto g_0_x_yyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 710 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 711 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 712 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 713 * ccomps * dcomps);


            auto g_0_x_yyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 715 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 716 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 717 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 718 * ccomps * dcomps);

            auto g_0_x_yyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 719 * ccomps * dcomps);


            auto g_0_x_yyzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 721 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 722 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 723 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 724 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 725 * ccomps * dcomps);

            auto g_0_x_yyzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 726 * ccomps * dcomps);



            auto g_0_x_yzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 729 * ccomps * dcomps);


            auto g_0_x_yzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 731 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 732 * ccomps * dcomps);


            auto g_0_x_yzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 734 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 735 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 736 * ccomps * dcomps);


            auto g_0_x_yzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 738 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 739 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 740 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 741 * ccomps * dcomps);


            auto g_0_x_yzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 743 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 744 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 745 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 746 * ccomps * dcomps);

            auto g_0_x_yzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 747 * ccomps * dcomps);


            auto g_0_x_yzzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 749 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 750 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 751 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 752 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 753 * ccomps * dcomps);

            auto g_0_x_yzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 754 * ccomps * dcomps);



            auto g_0_x_zzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 757 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 758 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 759 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 760 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 761 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 762 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 763 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 764 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 765 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 766 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 767 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 768 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 769 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 770 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 771 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 772 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 773 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 774 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 775 * ccomps * dcomps);

            auto g_0_x_zzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 776 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 777 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 778 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 779 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 780 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 781 * ccomps * dcomps);

            auto g_0_x_zzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 782 * ccomps * dcomps);

            auto g_0_x_zzzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 783 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxxx = cbuffer.data(ii_geom_01_off + 784 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxxy = cbuffer.data(ii_geom_01_off + 785 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxxz = cbuffer.data(ii_geom_01_off + 786 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxyy = cbuffer.data(ii_geom_01_off + 787 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxyz = cbuffer.data(ii_geom_01_off + 788 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxxzz = cbuffer.data(ii_geom_01_off + 789 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxyyy = cbuffer.data(ii_geom_01_off + 790 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxyyz = cbuffer.data(ii_geom_01_off + 791 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxyzz = cbuffer.data(ii_geom_01_off + 792 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxxzzz = cbuffer.data(ii_geom_01_off + 793 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyyyy = cbuffer.data(ii_geom_01_off + 794 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyyyz = cbuffer.data(ii_geom_01_off + 795 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyyzz = cbuffer.data(ii_geom_01_off + 796 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxyzzz = cbuffer.data(ii_geom_01_off + 797 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xxzzzz = cbuffer.data(ii_geom_01_off + 798 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyyyy = cbuffer.data(ii_geom_01_off + 799 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyyyz = cbuffer.data(ii_geom_01_off + 800 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyyzz = cbuffer.data(ii_geom_01_off + 801 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyyzzz = cbuffer.data(ii_geom_01_off + 802 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xyzzzz = cbuffer.data(ii_geom_01_off + 803 * ccomps * dcomps);

            auto g_0_y_xxxxxx_xzzzzz = cbuffer.data(ii_geom_01_off + 804 * ccomps * dcomps);








            auto g_0_y_xxxxxy_xxxxxx = cbuffer.data(ii_geom_01_off + 812 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxxy = cbuffer.data(ii_geom_01_off + 813 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxxz = cbuffer.data(ii_geom_01_off + 814 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxyy = cbuffer.data(ii_geom_01_off + 815 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxyz = cbuffer.data(ii_geom_01_off + 816 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxxzz = cbuffer.data(ii_geom_01_off + 817 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxyyy = cbuffer.data(ii_geom_01_off + 818 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxyyz = cbuffer.data(ii_geom_01_off + 819 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxyzz = cbuffer.data(ii_geom_01_off + 820 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxxzzz = cbuffer.data(ii_geom_01_off + 821 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyyyy = cbuffer.data(ii_geom_01_off + 822 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyyyz = cbuffer.data(ii_geom_01_off + 823 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyyzz = cbuffer.data(ii_geom_01_off + 824 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxyzzz = cbuffer.data(ii_geom_01_off + 825 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xxzzzz = cbuffer.data(ii_geom_01_off + 826 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyyyy = cbuffer.data(ii_geom_01_off + 827 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyyyz = cbuffer.data(ii_geom_01_off + 828 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyyzz = cbuffer.data(ii_geom_01_off + 829 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyyzzz = cbuffer.data(ii_geom_01_off + 830 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xyzzzz = cbuffer.data(ii_geom_01_off + 831 * ccomps * dcomps);

            auto g_0_y_xxxxxy_xzzzzz = cbuffer.data(ii_geom_01_off + 832 * ccomps * dcomps);








            auto g_0_y_xxxxxz_xxxxxx = cbuffer.data(ii_geom_01_off + 840 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxxy = cbuffer.data(ii_geom_01_off + 841 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxxz = cbuffer.data(ii_geom_01_off + 842 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxyy = cbuffer.data(ii_geom_01_off + 843 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxyz = cbuffer.data(ii_geom_01_off + 844 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxxzz = cbuffer.data(ii_geom_01_off + 845 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxyyy = cbuffer.data(ii_geom_01_off + 846 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxyyz = cbuffer.data(ii_geom_01_off + 847 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxyzz = cbuffer.data(ii_geom_01_off + 848 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxxzzz = cbuffer.data(ii_geom_01_off + 849 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyyyy = cbuffer.data(ii_geom_01_off + 850 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyyyz = cbuffer.data(ii_geom_01_off + 851 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyyzz = cbuffer.data(ii_geom_01_off + 852 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxyzzz = cbuffer.data(ii_geom_01_off + 853 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xxzzzz = cbuffer.data(ii_geom_01_off + 854 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyyyy = cbuffer.data(ii_geom_01_off + 855 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyyyz = cbuffer.data(ii_geom_01_off + 856 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyyzz = cbuffer.data(ii_geom_01_off + 857 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyyzzz = cbuffer.data(ii_geom_01_off + 858 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xyzzzz = cbuffer.data(ii_geom_01_off + 859 * ccomps * dcomps);

            auto g_0_y_xxxxxz_xzzzzz = cbuffer.data(ii_geom_01_off + 860 * ccomps * dcomps);








            auto g_0_y_xxxxyy_xxxxxx = cbuffer.data(ii_geom_01_off + 868 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxxy = cbuffer.data(ii_geom_01_off + 869 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxxz = cbuffer.data(ii_geom_01_off + 870 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxyy = cbuffer.data(ii_geom_01_off + 871 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxyz = cbuffer.data(ii_geom_01_off + 872 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxxzz = cbuffer.data(ii_geom_01_off + 873 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxyyy = cbuffer.data(ii_geom_01_off + 874 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxyyz = cbuffer.data(ii_geom_01_off + 875 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxyzz = cbuffer.data(ii_geom_01_off + 876 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxxzzz = cbuffer.data(ii_geom_01_off + 877 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyyyy = cbuffer.data(ii_geom_01_off + 878 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyyyz = cbuffer.data(ii_geom_01_off + 879 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyyzz = cbuffer.data(ii_geom_01_off + 880 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxyzzz = cbuffer.data(ii_geom_01_off + 881 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xxzzzz = cbuffer.data(ii_geom_01_off + 882 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyyyy = cbuffer.data(ii_geom_01_off + 883 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyyyz = cbuffer.data(ii_geom_01_off + 884 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyyzz = cbuffer.data(ii_geom_01_off + 885 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyyzzz = cbuffer.data(ii_geom_01_off + 886 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xyzzzz = cbuffer.data(ii_geom_01_off + 887 * ccomps * dcomps);

            auto g_0_y_xxxxyy_xzzzzz = cbuffer.data(ii_geom_01_off + 888 * ccomps * dcomps);








            auto g_0_y_xxxxyz_xxxxxx = cbuffer.data(ii_geom_01_off + 896 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxxy = cbuffer.data(ii_geom_01_off + 897 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxxz = cbuffer.data(ii_geom_01_off + 898 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxyy = cbuffer.data(ii_geom_01_off + 899 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxyz = cbuffer.data(ii_geom_01_off + 900 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxxzz = cbuffer.data(ii_geom_01_off + 901 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxyyy = cbuffer.data(ii_geom_01_off + 902 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxyyz = cbuffer.data(ii_geom_01_off + 903 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxyzz = cbuffer.data(ii_geom_01_off + 904 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxxzzz = cbuffer.data(ii_geom_01_off + 905 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyyyy = cbuffer.data(ii_geom_01_off + 906 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyyyz = cbuffer.data(ii_geom_01_off + 907 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyyzz = cbuffer.data(ii_geom_01_off + 908 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxyzzz = cbuffer.data(ii_geom_01_off + 909 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xxzzzz = cbuffer.data(ii_geom_01_off + 910 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyyyy = cbuffer.data(ii_geom_01_off + 911 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyyyz = cbuffer.data(ii_geom_01_off + 912 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyyzz = cbuffer.data(ii_geom_01_off + 913 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyyzzz = cbuffer.data(ii_geom_01_off + 914 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xyzzzz = cbuffer.data(ii_geom_01_off + 915 * ccomps * dcomps);

            auto g_0_y_xxxxyz_xzzzzz = cbuffer.data(ii_geom_01_off + 916 * ccomps * dcomps);








            auto g_0_y_xxxxzz_xxxxxx = cbuffer.data(ii_geom_01_off + 924 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxxy = cbuffer.data(ii_geom_01_off + 925 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxxz = cbuffer.data(ii_geom_01_off + 926 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxyy = cbuffer.data(ii_geom_01_off + 927 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxyz = cbuffer.data(ii_geom_01_off + 928 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxxzz = cbuffer.data(ii_geom_01_off + 929 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxyyy = cbuffer.data(ii_geom_01_off + 930 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxyyz = cbuffer.data(ii_geom_01_off + 931 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxyzz = cbuffer.data(ii_geom_01_off + 932 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxxzzz = cbuffer.data(ii_geom_01_off + 933 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyyyy = cbuffer.data(ii_geom_01_off + 934 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyyyz = cbuffer.data(ii_geom_01_off + 935 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyyzz = cbuffer.data(ii_geom_01_off + 936 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxyzzz = cbuffer.data(ii_geom_01_off + 937 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xxzzzz = cbuffer.data(ii_geom_01_off + 938 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyyyy = cbuffer.data(ii_geom_01_off + 939 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyyyz = cbuffer.data(ii_geom_01_off + 940 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyyzz = cbuffer.data(ii_geom_01_off + 941 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyyzzz = cbuffer.data(ii_geom_01_off + 942 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xyzzzz = cbuffer.data(ii_geom_01_off + 943 * ccomps * dcomps);

            auto g_0_y_xxxxzz_xzzzzz = cbuffer.data(ii_geom_01_off + 944 * ccomps * dcomps);








            auto g_0_y_xxxyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 952 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 953 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 954 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 955 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 956 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 957 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 958 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 959 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 960 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 961 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 962 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 963 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 964 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 965 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 966 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 967 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 968 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 969 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 970 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 971 * ccomps * dcomps);

            auto g_0_y_xxxyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 972 * ccomps * dcomps);








            auto g_0_y_xxxyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 980 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 981 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 982 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 983 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 984 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 985 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 986 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 987 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 988 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 989 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 990 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 991 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 992 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 993 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 994 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 995 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 996 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 997 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 998 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 999 * ccomps * dcomps);

            auto g_0_y_xxxyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1000 * ccomps * dcomps);








            auto g_0_y_xxxyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1008 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1009 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1010 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1011 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1012 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1013 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1014 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1015 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1016 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1017 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1018 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1019 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1020 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1021 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1022 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1023 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1024 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1025 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1026 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1027 * ccomps * dcomps);

            auto g_0_y_xxxyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1028 * ccomps * dcomps);








            auto g_0_y_xxxzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1036 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1037 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1038 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1039 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1040 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1041 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1042 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1043 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1044 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1045 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1046 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1047 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1048 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1049 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1050 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1051 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1052 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1053 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1054 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1055 * ccomps * dcomps);

            auto g_0_y_xxxzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1056 * ccomps * dcomps);








            auto g_0_y_xxyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1064 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1065 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1066 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1067 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1068 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1069 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1070 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1071 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1072 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1073 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1074 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1075 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1076 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1077 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1078 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1079 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1080 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1081 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1082 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1083 * ccomps * dcomps);

            auto g_0_y_xxyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1084 * ccomps * dcomps);








            auto g_0_y_xxyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1092 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1093 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1094 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1095 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1096 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1097 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1098 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1099 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1100 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1101 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1102 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1103 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1104 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1105 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1106 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1107 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1108 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1109 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1110 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1111 * ccomps * dcomps);

            auto g_0_y_xxyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1112 * ccomps * dcomps);








            auto g_0_y_xxyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1120 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1121 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1122 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1123 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1124 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1125 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1126 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1127 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1128 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1129 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1130 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1131 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1132 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1133 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1134 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1135 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1136 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1137 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1138 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1139 * ccomps * dcomps);

            auto g_0_y_xxyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1140 * ccomps * dcomps);








            auto g_0_y_xxyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1148 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1149 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1150 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1151 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1152 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1153 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1154 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1155 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1156 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1157 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1158 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1159 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1160 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1161 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1162 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1163 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1164 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1165 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1166 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1167 * ccomps * dcomps);

            auto g_0_y_xxyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1168 * ccomps * dcomps);








            auto g_0_y_xxzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1176 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1177 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1178 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1179 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1180 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1181 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1182 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1183 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1184 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1185 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1186 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1187 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1188 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1189 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1190 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1191 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1192 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1193 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1194 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1195 * ccomps * dcomps);

            auto g_0_y_xxzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1196 * ccomps * dcomps);








            auto g_0_y_xyyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1204 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1205 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1206 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1207 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1208 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1209 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1210 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1211 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1212 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1213 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1214 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1215 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1216 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1217 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1218 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1219 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1220 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1221 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1222 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1223 * ccomps * dcomps);

            auto g_0_y_xyyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1224 * ccomps * dcomps);








            auto g_0_y_xyyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1232 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1233 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1234 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1235 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1236 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1237 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1238 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1239 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1240 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1241 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1242 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1243 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1244 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1245 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1246 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1247 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1248 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1249 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1250 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1251 * ccomps * dcomps);

            auto g_0_y_xyyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1252 * ccomps * dcomps);








            auto g_0_y_xyyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1260 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1261 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1262 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1263 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1264 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1265 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1266 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1267 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1268 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1269 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1270 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1271 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1272 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1273 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1274 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1275 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1276 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1277 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1278 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1279 * ccomps * dcomps);

            auto g_0_y_xyyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1280 * ccomps * dcomps);








            auto g_0_y_xyyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1288 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1289 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1290 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1291 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1292 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1293 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1294 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1295 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1296 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1297 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1298 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1299 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1300 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1301 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1302 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1303 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1304 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1305 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1306 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1307 * ccomps * dcomps);

            auto g_0_y_xyyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1308 * ccomps * dcomps);








            auto g_0_y_xyzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1316 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1317 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1318 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1319 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1320 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1321 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1322 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1323 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1324 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1325 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1326 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1327 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1328 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1329 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1330 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1331 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1332 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1333 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1334 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1335 * ccomps * dcomps);

            auto g_0_y_xyzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1336 * ccomps * dcomps);








            auto g_0_y_xzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1344 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1345 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1346 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1347 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1348 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1349 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1350 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1351 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1352 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1353 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1354 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1355 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1356 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1357 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1358 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1359 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1360 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1361 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1362 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1363 * ccomps * dcomps);

            auto g_0_y_xzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1364 * ccomps * dcomps);








            auto g_0_y_yyyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1372 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1373 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1374 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1375 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1376 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1377 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1378 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1379 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1380 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1381 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1382 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1383 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1384 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1385 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1386 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1387 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1388 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1389 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1390 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1391 * ccomps * dcomps);

            auto g_0_y_yyyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1392 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 1393 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 1394 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 1395 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 1396 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 1397 * ccomps * dcomps);

            auto g_0_y_yyyyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 1398 * ccomps * dcomps);

            auto g_0_y_yyyyyy_zzzzzz = cbuffer.data(ii_geom_01_off + 1399 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1400 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1401 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1402 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1403 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1404 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1405 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1406 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1407 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1408 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1409 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1410 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1411 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1412 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1413 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1414 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1415 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1416 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1417 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1418 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1419 * ccomps * dcomps);

            auto g_0_y_yyyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1420 * ccomps * dcomps);


            auto g_0_y_yyyyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 1422 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 1423 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 1424 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 1425 * ccomps * dcomps);

            auto g_0_y_yyyyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 1426 * ccomps * dcomps);

            auto g_0_y_yyyyyz_zzzzzz = cbuffer.data(ii_geom_01_off + 1427 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1428 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1429 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1430 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1431 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1432 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1433 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1434 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1435 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1436 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1437 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1438 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1439 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1440 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1441 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1442 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1443 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1444 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1445 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1446 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1447 * ccomps * dcomps);

            auto g_0_y_yyyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1448 * ccomps * dcomps);


            auto g_0_y_yyyyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 1450 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 1451 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 1452 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 1453 * ccomps * dcomps);

            auto g_0_y_yyyyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 1454 * ccomps * dcomps);

            auto g_0_y_yyyyzz_zzzzzz = cbuffer.data(ii_geom_01_off + 1455 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1456 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1457 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1458 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1459 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1460 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1461 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1462 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1463 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1464 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1465 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1466 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1467 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1468 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1469 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1470 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1471 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1472 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1473 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1474 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1475 * ccomps * dcomps);

            auto g_0_y_yyyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1476 * ccomps * dcomps);


            auto g_0_y_yyyzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 1478 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 1479 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 1480 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 1481 * ccomps * dcomps);

            auto g_0_y_yyyzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 1482 * ccomps * dcomps);

            auto g_0_y_yyyzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 1483 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1484 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1485 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1486 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1487 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1488 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1489 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1490 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1491 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1492 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1493 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1494 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1495 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1496 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1497 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1498 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1499 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1500 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1501 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1502 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1503 * ccomps * dcomps);

            auto g_0_y_yyzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1504 * ccomps * dcomps);


            auto g_0_y_yyzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 1506 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 1507 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 1508 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 1509 * ccomps * dcomps);

            auto g_0_y_yyzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 1510 * ccomps * dcomps);

            auto g_0_y_yyzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 1511 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1512 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1513 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1514 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1515 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1516 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1517 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1518 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1519 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1520 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1521 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1522 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1523 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1524 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1525 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1526 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1527 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1528 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1529 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1530 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1531 * ccomps * dcomps);

            auto g_0_y_yzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1532 * ccomps * dcomps);


            auto g_0_y_yzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 1534 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 1535 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 1536 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 1537 * ccomps * dcomps);

            auto g_0_y_yzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 1538 * ccomps * dcomps);

            auto g_0_y_yzzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 1539 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1540 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1541 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1542 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1543 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1544 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1545 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1546 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1547 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1548 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1549 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1550 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1551 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1552 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1553 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1554 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1555 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1556 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1557 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1558 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1559 * ccomps * dcomps);

            auto g_0_y_zzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1560 * ccomps * dcomps);


            auto g_0_y_zzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 1562 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 1563 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 1564 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 1565 * ccomps * dcomps);

            auto g_0_y_zzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 1566 * ccomps * dcomps);

            auto g_0_y_zzzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 1567 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxxx = cbuffer.data(ii_geom_01_off + 1568 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxxy = cbuffer.data(ii_geom_01_off + 1569 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxxz = cbuffer.data(ii_geom_01_off + 1570 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxyy = cbuffer.data(ii_geom_01_off + 1571 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxyz = cbuffer.data(ii_geom_01_off + 1572 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxxzz = cbuffer.data(ii_geom_01_off + 1573 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxyyy = cbuffer.data(ii_geom_01_off + 1574 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxyyz = cbuffer.data(ii_geom_01_off + 1575 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxyzz = cbuffer.data(ii_geom_01_off + 1576 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxxzzz = cbuffer.data(ii_geom_01_off + 1577 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyyyy = cbuffer.data(ii_geom_01_off + 1578 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyyyz = cbuffer.data(ii_geom_01_off + 1579 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyyzz = cbuffer.data(ii_geom_01_off + 1580 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxyzzz = cbuffer.data(ii_geom_01_off + 1581 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xxzzzz = cbuffer.data(ii_geom_01_off + 1582 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyyyy = cbuffer.data(ii_geom_01_off + 1583 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyyyz = cbuffer.data(ii_geom_01_off + 1584 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyyzz = cbuffer.data(ii_geom_01_off + 1585 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyyzzz = cbuffer.data(ii_geom_01_off + 1586 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xyzzzz = cbuffer.data(ii_geom_01_off + 1587 * ccomps * dcomps);

            auto g_0_z_xxxxxx_xzzzzz = cbuffer.data(ii_geom_01_off + 1588 * ccomps * dcomps);








            auto g_0_z_xxxxxy_xxxxxx = cbuffer.data(ii_geom_01_off + 1596 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxxy = cbuffer.data(ii_geom_01_off + 1597 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxxz = cbuffer.data(ii_geom_01_off + 1598 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxyy = cbuffer.data(ii_geom_01_off + 1599 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxyz = cbuffer.data(ii_geom_01_off + 1600 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxxzz = cbuffer.data(ii_geom_01_off + 1601 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxyyy = cbuffer.data(ii_geom_01_off + 1602 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxyyz = cbuffer.data(ii_geom_01_off + 1603 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxyzz = cbuffer.data(ii_geom_01_off + 1604 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxxzzz = cbuffer.data(ii_geom_01_off + 1605 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyyyy = cbuffer.data(ii_geom_01_off + 1606 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyyyz = cbuffer.data(ii_geom_01_off + 1607 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyyzz = cbuffer.data(ii_geom_01_off + 1608 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxyzzz = cbuffer.data(ii_geom_01_off + 1609 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xxzzzz = cbuffer.data(ii_geom_01_off + 1610 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyyyy = cbuffer.data(ii_geom_01_off + 1611 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyyyz = cbuffer.data(ii_geom_01_off + 1612 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyyzz = cbuffer.data(ii_geom_01_off + 1613 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyyzzz = cbuffer.data(ii_geom_01_off + 1614 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xyzzzz = cbuffer.data(ii_geom_01_off + 1615 * ccomps * dcomps);

            auto g_0_z_xxxxxy_xzzzzz = cbuffer.data(ii_geom_01_off + 1616 * ccomps * dcomps);








            auto g_0_z_xxxxxz_xxxxxx = cbuffer.data(ii_geom_01_off + 1624 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxxy = cbuffer.data(ii_geom_01_off + 1625 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxxz = cbuffer.data(ii_geom_01_off + 1626 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxyy = cbuffer.data(ii_geom_01_off + 1627 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxyz = cbuffer.data(ii_geom_01_off + 1628 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxxzz = cbuffer.data(ii_geom_01_off + 1629 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxyyy = cbuffer.data(ii_geom_01_off + 1630 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxyyz = cbuffer.data(ii_geom_01_off + 1631 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxyzz = cbuffer.data(ii_geom_01_off + 1632 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxxzzz = cbuffer.data(ii_geom_01_off + 1633 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyyyy = cbuffer.data(ii_geom_01_off + 1634 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyyyz = cbuffer.data(ii_geom_01_off + 1635 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyyzz = cbuffer.data(ii_geom_01_off + 1636 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxyzzz = cbuffer.data(ii_geom_01_off + 1637 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xxzzzz = cbuffer.data(ii_geom_01_off + 1638 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyyyy = cbuffer.data(ii_geom_01_off + 1639 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyyyz = cbuffer.data(ii_geom_01_off + 1640 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyyzz = cbuffer.data(ii_geom_01_off + 1641 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyyzzz = cbuffer.data(ii_geom_01_off + 1642 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xyzzzz = cbuffer.data(ii_geom_01_off + 1643 * ccomps * dcomps);

            auto g_0_z_xxxxxz_xzzzzz = cbuffer.data(ii_geom_01_off + 1644 * ccomps * dcomps);








            auto g_0_z_xxxxyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1652 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1653 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1654 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1655 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1656 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1657 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1658 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1659 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1660 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1661 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1662 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1663 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1664 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1665 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1666 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1667 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1668 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1669 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1670 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1671 * ccomps * dcomps);

            auto g_0_z_xxxxyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1672 * ccomps * dcomps);








            auto g_0_z_xxxxyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1680 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1681 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1682 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1683 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1684 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1685 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1686 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1687 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1688 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1689 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1690 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1691 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1692 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1693 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1694 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1695 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1696 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1697 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1698 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1699 * ccomps * dcomps);

            auto g_0_z_xxxxyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1700 * ccomps * dcomps);








            auto g_0_z_xxxxzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1708 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1709 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1710 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1711 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1712 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1713 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1714 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1715 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1716 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1717 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1718 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1719 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1720 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1721 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1722 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1723 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1724 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1725 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1726 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1727 * ccomps * dcomps);

            auto g_0_z_xxxxzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1728 * ccomps * dcomps);








            auto g_0_z_xxxyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1736 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1737 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1738 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1739 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1740 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1741 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1742 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1743 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1744 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1745 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1746 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1747 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1748 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1749 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1750 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1751 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1752 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1753 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1754 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1755 * ccomps * dcomps);

            auto g_0_z_xxxyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1756 * ccomps * dcomps);








            auto g_0_z_xxxyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1764 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1765 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1766 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1767 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1768 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1769 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1770 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1771 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1772 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1773 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1774 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1775 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1776 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1777 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1778 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1779 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1780 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1781 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1782 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1783 * ccomps * dcomps);

            auto g_0_z_xxxyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1784 * ccomps * dcomps);








            auto g_0_z_xxxyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1792 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1793 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1794 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1795 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1796 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1797 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1798 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1799 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1800 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1801 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1802 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1803 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1804 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1805 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1806 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1807 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1808 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1809 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1810 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1811 * ccomps * dcomps);

            auto g_0_z_xxxyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1812 * ccomps * dcomps);








            auto g_0_z_xxxzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1820 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1821 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1822 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1823 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1824 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1825 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1826 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1827 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1828 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1829 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1830 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1831 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1832 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1833 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1834 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1835 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1836 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1837 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1838 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1839 * ccomps * dcomps);

            auto g_0_z_xxxzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1840 * ccomps * dcomps);








            auto g_0_z_xxyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1848 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1849 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1850 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1851 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1852 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1853 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1854 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1855 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1856 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1857 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1858 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1859 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 1860 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 1861 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 1862 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 1863 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 1864 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 1865 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 1866 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 1867 * ccomps * dcomps);

            auto g_0_z_xxyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 1868 * ccomps * dcomps);








            auto g_0_z_xxyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 1876 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 1877 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 1878 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 1879 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 1880 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 1881 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 1882 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 1883 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 1884 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 1885 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 1886 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 1887 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 1888 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 1889 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 1890 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 1891 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 1892 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 1893 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 1894 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 1895 * ccomps * dcomps);

            auto g_0_z_xxyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 1896 * ccomps * dcomps);








            auto g_0_z_xxyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1904 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1905 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1906 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1907 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1908 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1909 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1910 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1911 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1912 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1913 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1914 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1915 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1916 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1917 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1918 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1919 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1920 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1921 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1922 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1923 * ccomps * dcomps);

            auto g_0_z_xxyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1924 * ccomps * dcomps);








            auto g_0_z_xxyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1932 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1933 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1934 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1935 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1936 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1937 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1938 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1939 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1940 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1941 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1942 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1943 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1944 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1945 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1946 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1947 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1948 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1949 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1950 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1951 * ccomps * dcomps);

            auto g_0_z_xxyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1952 * ccomps * dcomps);








            auto g_0_z_xxzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 1960 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 1961 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 1962 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 1963 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 1964 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 1965 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 1966 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 1967 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 1968 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 1969 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 1970 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 1971 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 1972 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 1973 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 1974 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 1975 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 1976 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 1977 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 1978 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 1979 * ccomps * dcomps);

            auto g_0_z_xxzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 1980 * ccomps * dcomps);








            auto g_0_z_xyyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 1988 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 1989 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 1990 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 1991 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 1992 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 1993 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 1994 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 1995 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 1996 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 1997 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 1998 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 1999 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 2000 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 2001 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 2002 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 2003 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 2004 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 2005 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 2006 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 2007 * ccomps * dcomps);

            auto g_0_z_xyyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 2008 * ccomps * dcomps);








            auto g_0_z_xyyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 2016 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 2017 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 2018 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 2019 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 2020 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 2021 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 2022 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 2023 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 2024 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 2025 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 2026 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 2027 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 2028 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 2029 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 2030 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 2031 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 2032 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 2033 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 2034 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 2035 * ccomps * dcomps);

            auto g_0_z_xyyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 2036 * ccomps * dcomps);








            auto g_0_z_xyyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2044 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2045 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2046 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2047 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2048 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2049 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2050 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2051 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2052 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2053 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2054 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2055 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2056 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2057 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2058 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2059 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2060 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2061 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2062 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2063 * ccomps * dcomps);

            auto g_0_z_xyyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2064 * ccomps * dcomps);








            auto g_0_z_xyyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2072 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2073 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2074 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2075 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2076 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2077 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2078 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2079 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2080 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2081 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2082 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2083 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2084 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2085 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2086 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2087 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2088 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2089 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2090 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2091 * ccomps * dcomps);

            auto g_0_z_xyyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2092 * ccomps * dcomps);








            auto g_0_z_xyzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2100 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2101 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2102 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2103 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2104 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2105 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2106 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2107 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2108 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2109 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2110 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2111 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2112 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2113 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2114 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2115 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2116 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2117 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2118 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2119 * ccomps * dcomps);

            auto g_0_z_xyzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2120 * ccomps * dcomps);








            auto g_0_z_xzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2128 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2129 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2130 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2131 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2132 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2133 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2134 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2135 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2136 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2137 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2138 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2139 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2140 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2141 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2142 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2143 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2144 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2145 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2146 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2147 * ccomps * dcomps);

            auto g_0_z_xzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2148 * ccomps * dcomps);








            auto g_0_z_yyyyyy_xxxxxx = cbuffer.data(ii_geom_01_off + 2156 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxxy = cbuffer.data(ii_geom_01_off + 2157 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxxz = cbuffer.data(ii_geom_01_off + 2158 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxyy = cbuffer.data(ii_geom_01_off + 2159 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxyz = cbuffer.data(ii_geom_01_off + 2160 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxxzz = cbuffer.data(ii_geom_01_off + 2161 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxyyy = cbuffer.data(ii_geom_01_off + 2162 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxyyz = cbuffer.data(ii_geom_01_off + 2163 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxyzz = cbuffer.data(ii_geom_01_off + 2164 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxxzzz = cbuffer.data(ii_geom_01_off + 2165 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyyyy = cbuffer.data(ii_geom_01_off + 2166 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyyyz = cbuffer.data(ii_geom_01_off + 2167 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyyzz = cbuffer.data(ii_geom_01_off + 2168 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxyzzz = cbuffer.data(ii_geom_01_off + 2169 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xxzzzz = cbuffer.data(ii_geom_01_off + 2170 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyyyy = cbuffer.data(ii_geom_01_off + 2171 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyyyz = cbuffer.data(ii_geom_01_off + 2172 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyyzz = cbuffer.data(ii_geom_01_off + 2173 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyyzzz = cbuffer.data(ii_geom_01_off + 2174 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xyzzzz = cbuffer.data(ii_geom_01_off + 2175 * ccomps * dcomps);

            auto g_0_z_yyyyyy_xzzzzz = cbuffer.data(ii_geom_01_off + 2176 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyyyy = cbuffer.data(ii_geom_01_off + 2177 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyyyz = cbuffer.data(ii_geom_01_off + 2178 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyyzz = cbuffer.data(ii_geom_01_off + 2179 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyyzzz = cbuffer.data(ii_geom_01_off + 2180 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yyzzzz = cbuffer.data(ii_geom_01_off + 2181 * ccomps * dcomps);

            auto g_0_z_yyyyyy_yzzzzz = cbuffer.data(ii_geom_01_off + 2182 * ccomps * dcomps);


            auto g_0_z_yyyyyz_xxxxxx = cbuffer.data(ii_geom_01_off + 2184 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxxy = cbuffer.data(ii_geom_01_off + 2185 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxxz = cbuffer.data(ii_geom_01_off + 2186 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxyy = cbuffer.data(ii_geom_01_off + 2187 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxyz = cbuffer.data(ii_geom_01_off + 2188 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxxzz = cbuffer.data(ii_geom_01_off + 2189 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxyyy = cbuffer.data(ii_geom_01_off + 2190 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxyyz = cbuffer.data(ii_geom_01_off + 2191 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxyzz = cbuffer.data(ii_geom_01_off + 2192 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxxzzz = cbuffer.data(ii_geom_01_off + 2193 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyyyy = cbuffer.data(ii_geom_01_off + 2194 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyyyz = cbuffer.data(ii_geom_01_off + 2195 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyyzz = cbuffer.data(ii_geom_01_off + 2196 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxyzzz = cbuffer.data(ii_geom_01_off + 2197 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xxzzzz = cbuffer.data(ii_geom_01_off + 2198 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyyyy = cbuffer.data(ii_geom_01_off + 2199 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyyyz = cbuffer.data(ii_geom_01_off + 2200 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyyzz = cbuffer.data(ii_geom_01_off + 2201 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyyzzz = cbuffer.data(ii_geom_01_off + 2202 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xyzzzz = cbuffer.data(ii_geom_01_off + 2203 * ccomps * dcomps);

            auto g_0_z_yyyyyz_xzzzzz = cbuffer.data(ii_geom_01_off + 2204 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyyyy = cbuffer.data(ii_geom_01_off + 2205 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyyyz = cbuffer.data(ii_geom_01_off + 2206 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyyzz = cbuffer.data(ii_geom_01_off + 2207 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyyzzz = cbuffer.data(ii_geom_01_off + 2208 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yyzzzz = cbuffer.data(ii_geom_01_off + 2209 * ccomps * dcomps);

            auto g_0_z_yyyyyz_yzzzzz = cbuffer.data(ii_geom_01_off + 2210 * ccomps * dcomps);


            auto g_0_z_yyyyzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2212 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2213 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2214 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2215 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2216 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2217 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2218 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2219 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2220 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2221 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2222 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2223 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2224 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2225 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2226 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2227 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2228 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2229 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2230 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2231 * ccomps * dcomps);

            auto g_0_z_yyyyzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2232 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyyyy = cbuffer.data(ii_geom_01_off + 2233 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyyyz = cbuffer.data(ii_geom_01_off + 2234 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyyzz = cbuffer.data(ii_geom_01_off + 2235 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyyzzz = cbuffer.data(ii_geom_01_off + 2236 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yyzzzz = cbuffer.data(ii_geom_01_off + 2237 * ccomps * dcomps);

            auto g_0_z_yyyyzz_yzzzzz = cbuffer.data(ii_geom_01_off + 2238 * ccomps * dcomps);


            auto g_0_z_yyyzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2240 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2241 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2242 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2243 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2244 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2245 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2246 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2247 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2248 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2249 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2250 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2251 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2252 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2253 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2254 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2255 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2256 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2257 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2258 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2259 * ccomps * dcomps);

            auto g_0_z_yyyzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2260 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 2261 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 2262 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 2263 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 2264 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 2265 * ccomps * dcomps);

            auto g_0_z_yyyzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 2266 * ccomps * dcomps);


            auto g_0_z_yyzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2268 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2269 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2270 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2271 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2272 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2273 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2274 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2275 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2276 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2277 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2278 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2279 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2280 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2281 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2282 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2283 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2284 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2285 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2286 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2287 * ccomps * dcomps);

            auto g_0_z_yyzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2288 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 2289 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 2290 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 2291 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 2292 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 2293 * ccomps * dcomps);

            auto g_0_z_yyzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 2294 * ccomps * dcomps);


            auto g_0_z_yzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2296 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2297 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2298 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2299 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2300 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2301 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2302 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2303 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2304 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2305 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2306 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2307 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2308 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2309 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2310 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2311 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2312 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2313 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2314 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2315 * ccomps * dcomps);

            auto g_0_z_yzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2316 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 2317 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 2318 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 2319 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 2320 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 2321 * ccomps * dcomps);

            auto g_0_z_yzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 2322 * ccomps * dcomps);


            auto g_0_z_zzzzzz_xxxxxx = cbuffer.data(ii_geom_01_off + 2324 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxxy = cbuffer.data(ii_geom_01_off + 2325 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxxz = cbuffer.data(ii_geom_01_off + 2326 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxyy = cbuffer.data(ii_geom_01_off + 2327 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxyz = cbuffer.data(ii_geom_01_off + 2328 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxxzz = cbuffer.data(ii_geom_01_off + 2329 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxyyy = cbuffer.data(ii_geom_01_off + 2330 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxyyz = cbuffer.data(ii_geom_01_off + 2331 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxyzz = cbuffer.data(ii_geom_01_off + 2332 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxxzzz = cbuffer.data(ii_geom_01_off + 2333 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyyyy = cbuffer.data(ii_geom_01_off + 2334 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyyyz = cbuffer.data(ii_geom_01_off + 2335 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyyzz = cbuffer.data(ii_geom_01_off + 2336 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxyzzz = cbuffer.data(ii_geom_01_off + 2337 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xxzzzz = cbuffer.data(ii_geom_01_off + 2338 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyyyy = cbuffer.data(ii_geom_01_off + 2339 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyyyz = cbuffer.data(ii_geom_01_off + 2340 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyyzz = cbuffer.data(ii_geom_01_off + 2341 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyyzzz = cbuffer.data(ii_geom_01_off + 2342 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xyzzzz = cbuffer.data(ii_geom_01_off + 2343 * ccomps * dcomps);

            auto g_0_z_zzzzzz_xzzzzz = cbuffer.data(ii_geom_01_off + 2344 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyyyy = cbuffer.data(ii_geom_01_off + 2345 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyyyz = cbuffer.data(ii_geom_01_off + 2346 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyyzz = cbuffer.data(ii_geom_01_off + 2347 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyyzzz = cbuffer.data(ii_geom_01_off + 2348 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yyzzzz = cbuffer.data(ii_geom_01_off + 2349 * ccomps * dcomps);

            auto g_0_z_zzzzzz_yzzzzz = cbuffer.data(ii_geom_01_off + 2350 * ccomps * dcomps);

            auto g_0_z_zzzzzz_zzzzzz = cbuffer.data(ii_geom_01_off + 2351 * ccomps * dcomps);

            /// set up bra offset for contr_buffer_khxx

            const auto kh_geom_01_off = idx_geom_01_khxx + i * dcomps + j;

            /// Set up 0-21 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxxx_xxxxx = cbuffer.data(kh_geom_01_off + 0 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxxxy = cbuffer.data(kh_geom_01_off + 1 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxxxz = cbuffer.data(kh_geom_01_off + 2 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxxyy = cbuffer.data(kh_geom_01_off + 3 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxxyz = cbuffer.data(kh_geom_01_off + 4 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxxzz = cbuffer.data(kh_geom_01_off + 5 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxyyy = cbuffer.data(kh_geom_01_off + 6 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxyyz = cbuffer.data(kh_geom_01_off + 7 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxyzz = cbuffer.data(kh_geom_01_off + 8 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xxzzz = cbuffer.data(kh_geom_01_off + 9 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xyyyy = cbuffer.data(kh_geom_01_off + 10 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xyyyz = cbuffer.data(kh_geom_01_off + 11 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xyyzz = cbuffer.data(kh_geom_01_off + 12 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xyzzz = cbuffer.data(kh_geom_01_off + 13 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_xzzzz = cbuffer.data(kh_geom_01_off + 14 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_yyyyy = cbuffer.data(kh_geom_01_off + 15 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_yyyyz = cbuffer.data(kh_geom_01_off + 16 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_yyyzz = cbuffer.data(kh_geom_01_off + 17 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_yyzzz = cbuffer.data(kh_geom_01_off + 18 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_yzzzz = cbuffer.data(kh_geom_01_off + 19 * ccomps * dcomps);

            auto g_0_x_xxxxxxx_zzzzz = cbuffer.data(kh_geom_01_off + 20 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxx_xxxxx, g_0_x_xxxxxx_xxxxxx, g_0_x_xxxxxx_xxxxxy, g_0_x_xxxxxx_xxxxxz, g_0_x_xxxxxx_xxxxy, g_0_x_xxxxxx_xxxxyy, g_0_x_xxxxxx_xxxxyz, g_0_x_xxxxxx_xxxxz, g_0_x_xxxxxx_xxxxzz, g_0_x_xxxxxx_xxxyy, g_0_x_xxxxxx_xxxyyy, g_0_x_xxxxxx_xxxyyz, g_0_x_xxxxxx_xxxyz, g_0_x_xxxxxx_xxxyzz, g_0_x_xxxxxx_xxxzz, g_0_x_xxxxxx_xxxzzz, g_0_x_xxxxxx_xxyyy, g_0_x_xxxxxx_xxyyyy, g_0_x_xxxxxx_xxyyyz, g_0_x_xxxxxx_xxyyz, g_0_x_xxxxxx_xxyyzz, g_0_x_xxxxxx_xxyzz, g_0_x_xxxxxx_xxyzzz, g_0_x_xxxxxx_xxzzz, g_0_x_xxxxxx_xxzzzz, g_0_x_xxxxxx_xyyyy, g_0_x_xxxxxx_xyyyyy, g_0_x_xxxxxx_xyyyyz, g_0_x_xxxxxx_xyyyz, g_0_x_xxxxxx_xyyyzz, g_0_x_xxxxxx_xyyzz, g_0_x_xxxxxx_xyyzzz, g_0_x_xxxxxx_xyzzz, g_0_x_xxxxxx_xyzzzz, g_0_x_xxxxxx_xzzzz, g_0_x_xxxxxx_xzzzzz, g_0_x_xxxxxx_yyyyy, g_0_x_xxxxxx_yyyyz, g_0_x_xxxxxx_yyyzz, g_0_x_xxxxxx_yyzzz, g_0_x_xxxxxx_yzzzz, g_0_x_xxxxxx_zzzzz, g_0_x_xxxxxxx_xxxxx, g_0_x_xxxxxxx_xxxxy, g_0_x_xxxxxxx_xxxxz, g_0_x_xxxxxxx_xxxyy, g_0_x_xxxxxxx_xxxyz, g_0_x_xxxxxxx_xxxzz, g_0_x_xxxxxxx_xxyyy, g_0_x_xxxxxxx_xxyyz, g_0_x_xxxxxxx_xxyzz, g_0_x_xxxxxxx_xxzzz, g_0_x_xxxxxxx_xyyyy, g_0_x_xxxxxxx_xyyyz, g_0_x_xxxxxxx_xyyzz, g_0_x_xxxxxxx_xyzzz, g_0_x_xxxxxxx_xzzzz, g_0_x_xxxxxxx_yyyyy, g_0_x_xxxxxxx_yyyyz, g_0_x_xxxxxxx_yyyzz, g_0_x_xxxxxxx_yyzzz, g_0_x_xxxxxxx_yzzzz, g_0_x_xxxxxxx_zzzzz, g_xxxxxx_xxxxx, g_xxxxxx_xxxxy, g_xxxxxx_xxxxz, g_xxxxxx_xxxyy, g_xxxxxx_xxxyz, g_xxxxxx_xxxzz, g_xxxxxx_xxyyy, g_xxxxxx_xxyyz, g_xxxxxx_xxyzz, g_xxxxxx_xxzzz, g_xxxxxx_xyyyy, g_xxxxxx_xyyyz, g_xxxxxx_xyyzz, g_xxxxxx_xyzzz, g_xxxxxx_xzzzz, g_xxxxxx_yyyyy, g_xxxxxx_yyyyz, g_xxxxxx_yyyzz, g_xxxxxx_yyzzz, g_xxxxxx_yzzzz, g_xxxxxx_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxxx_xxxxx[k] = g_xxxxxx_xxxxx[k] - g_0_x_xxxxxx_xxxxx[k] * ab_x + g_0_x_xxxxxx_xxxxxx[k];

                g_0_x_xxxxxxx_xxxxy[k] = g_xxxxxx_xxxxy[k] - g_0_x_xxxxxx_xxxxy[k] * ab_x + g_0_x_xxxxxx_xxxxxy[k];

                g_0_x_xxxxxxx_xxxxz[k] = g_xxxxxx_xxxxz[k] - g_0_x_xxxxxx_xxxxz[k] * ab_x + g_0_x_xxxxxx_xxxxxz[k];

                g_0_x_xxxxxxx_xxxyy[k] = g_xxxxxx_xxxyy[k] - g_0_x_xxxxxx_xxxyy[k] * ab_x + g_0_x_xxxxxx_xxxxyy[k];

                g_0_x_xxxxxxx_xxxyz[k] = g_xxxxxx_xxxyz[k] - g_0_x_xxxxxx_xxxyz[k] * ab_x + g_0_x_xxxxxx_xxxxyz[k];

                g_0_x_xxxxxxx_xxxzz[k] = g_xxxxxx_xxxzz[k] - g_0_x_xxxxxx_xxxzz[k] * ab_x + g_0_x_xxxxxx_xxxxzz[k];

                g_0_x_xxxxxxx_xxyyy[k] = g_xxxxxx_xxyyy[k] - g_0_x_xxxxxx_xxyyy[k] * ab_x + g_0_x_xxxxxx_xxxyyy[k];

                g_0_x_xxxxxxx_xxyyz[k] = g_xxxxxx_xxyyz[k] - g_0_x_xxxxxx_xxyyz[k] * ab_x + g_0_x_xxxxxx_xxxyyz[k];

                g_0_x_xxxxxxx_xxyzz[k] = g_xxxxxx_xxyzz[k] - g_0_x_xxxxxx_xxyzz[k] * ab_x + g_0_x_xxxxxx_xxxyzz[k];

                g_0_x_xxxxxxx_xxzzz[k] = g_xxxxxx_xxzzz[k] - g_0_x_xxxxxx_xxzzz[k] * ab_x + g_0_x_xxxxxx_xxxzzz[k];

                g_0_x_xxxxxxx_xyyyy[k] = g_xxxxxx_xyyyy[k] - g_0_x_xxxxxx_xyyyy[k] * ab_x + g_0_x_xxxxxx_xxyyyy[k];

                g_0_x_xxxxxxx_xyyyz[k] = g_xxxxxx_xyyyz[k] - g_0_x_xxxxxx_xyyyz[k] * ab_x + g_0_x_xxxxxx_xxyyyz[k];

                g_0_x_xxxxxxx_xyyzz[k] = g_xxxxxx_xyyzz[k] - g_0_x_xxxxxx_xyyzz[k] * ab_x + g_0_x_xxxxxx_xxyyzz[k];

                g_0_x_xxxxxxx_xyzzz[k] = g_xxxxxx_xyzzz[k] - g_0_x_xxxxxx_xyzzz[k] * ab_x + g_0_x_xxxxxx_xxyzzz[k];

                g_0_x_xxxxxxx_xzzzz[k] = g_xxxxxx_xzzzz[k] - g_0_x_xxxxxx_xzzzz[k] * ab_x + g_0_x_xxxxxx_xxzzzz[k];

                g_0_x_xxxxxxx_yyyyy[k] = g_xxxxxx_yyyyy[k] - g_0_x_xxxxxx_yyyyy[k] * ab_x + g_0_x_xxxxxx_xyyyyy[k];

                g_0_x_xxxxxxx_yyyyz[k] = g_xxxxxx_yyyyz[k] - g_0_x_xxxxxx_yyyyz[k] * ab_x + g_0_x_xxxxxx_xyyyyz[k];

                g_0_x_xxxxxxx_yyyzz[k] = g_xxxxxx_yyyzz[k] - g_0_x_xxxxxx_yyyzz[k] * ab_x + g_0_x_xxxxxx_xyyyzz[k];

                g_0_x_xxxxxxx_yyzzz[k] = g_xxxxxx_yyzzz[k] - g_0_x_xxxxxx_yyzzz[k] * ab_x + g_0_x_xxxxxx_xyyzzz[k];

                g_0_x_xxxxxxx_yzzzz[k] = g_xxxxxx_yzzzz[k] - g_0_x_xxxxxx_yzzzz[k] * ab_x + g_0_x_xxxxxx_xyzzzz[k];

                g_0_x_xxxxxxx_zzzzz[k] = g_xxxxxx_zzzzz[k] - g_0_x_xxxxxx_zzzzz[k] * ab_x + g_0_x_xxxxxx_xzzzzz[k];
            }

            /// Set up 21-42 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxxy_xxxxx = cbuffer.data(kh_geom_01_off + 21 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxxxy = cbuffer.data(kh_geom_01_off + 22 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxxxz = cbuffer.data(kh_geom_01_off + 23 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxxyy = cbuffer.data(kh_geom_01_off + 24 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxxyz = cbuffer.data(kh_geom_01_off + 25 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxxzz = cbuffer.data(kh_geom_01_off + 26 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxyyy = cbuffer.data(kh_geom_01_off + 27 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxyyz = cbuffer.data(kh_geom_01_off + 28 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxyzz = cbuffer.data(kh_geom_01_off + 29 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xxzzz = cbuffer.data(kh_geom_01_off + 30 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xyyyy = cbuffer.data(kh_geom_01_off + 31 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xyyyz = cbuffer.data(kh_geom_01_off + 32 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xyyzz = cbuffer.data(kh_geom_01_off + 33 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xyzzz = cbuffer.data(kh_geom_01_off + 34 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_xzzzz = cbuffer.data(kh_geom_01_off + 35 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_yyyyy = cbuffer.data(kh_geom_01_off + 36 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_yyyyz = cbuffer.data(kh_geom_01_off + 37 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_yyyzz = cbuffer.data(kh_geom_01_off + 38 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_yyzzz = cbuffer.data(kh_geom_01_off + 39 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_yzzzz = cbuffer.data(kh_geom_01_off + 40 * ccomps * dcomps);

            auto g_0_x_xxxxxxy_zzzzz = cbuffer.data(kh_geom_01_off + 41 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxx_xxxxx, g_0_x_xxxxxx_xxxxxy, g_0_x_xxxxxx_xxxxy, g_0_x_xxxxxx_xxxxyy, g_0_x_xxxxxx_xxxxyz, g_0_x_xxxxxx_xxxxz, g_0_x_xxxxxx_xxxyy, g_0_x_xxxxxx_xxxyyy, g_0_x_xxxxxx_xxxyyz, g_0_x_xxxxxx_xxxyz, g_0_x_xxxxxx_xxxyzz, g_0_x_xxxxxx_xxxzz, g_0_x_xxxxxx_xxyyy, g_0_x_xxxxxx_xxyyyy, g_0_x_xxxxxx_xxyyyz, g_0_x_xxxxxx_xxyyz, g_0_x_xxxxxx_xxyyzz, g_0_x_xxxxxx_xxyzz, g_0_x_xxxxxx_xxyzzz, g_0_x_xxxxxx_xxzzz, g_0_x_xxxxxx_xyyyy, g_0_x_xxxxxx_xyyyyy, g_0_x_xxxxxx_xyyyyz, g_0_x_xxxxxx_xyyyz, g_0_x_xxxxxx_xyyyzz, g_0_x_xxxxxx_xyyzz, g_0_x_xxxxxx_xyyzzz, g_0_x_xxxxxx_xyzzz, g_0_x_xxxxxx_xyzzzz, g_0_x_xxxxxx_xzzzz, g_0_x_xxxxxx_yyyyy, g_0_x_xxxxxx_yyyyyy, g_0_x_xxxxxx_yyyyyz, g_0_x_xxxxxx_yyyyz, g_0_x_xxxxxx_yyyyzz, g_0_x_xxxxxx_yyyzz, g_0_x_xxxxxx_yyyzzz, g_0_x_xxxxxx_yyzzz, g_0_x_xxxxxx_yyzzzz, g_0_x_xxxxxx_yzzzz, g_0_x_xxxxxx_yzzzzz, g_0_x_xxxxxx_zzzzz, g_0_x_xxxxxxy_xxxxx, g_0_x_xxxxxxy_xxxxy, g_0_x_xxxxxxy_xxxxz, g_0_x_xxxxxxy_xxxyy, g_0_x_xxxxxxy_xxxyz, g_0_x_xxxxxxy_xxxzz, g_0_x_xxxxxxy_xxyyy, g_0_x_xxxxxxy_xxyyz, g_0_x_xxxxxxy_xxyzz, g_0_x_xxxxxxy_xxzzz, g_0_x_xxxxxxy_xyyyy, g_0_x_xxxxxxy_xyyyz, g_0_x_xxxxxxy_xyyzz, g_0_x_xxxxxxy_xyzzz, g_0_x_xxxxxxy_xzzzz, g_0_x_xxxxxxy_yyyyy, g_0_x_xxxxxxy_yyyyz, g_0_x_xxxxxxy_yyyzz, g_0_x_xxxxxxy_yyzzz, g_0_x_xxxxxxy_yzzzz, g_0_x_xxxxxxy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxxy_xxxxx[k] = -g_0_x_xxxxxx_xxxxx[k] * ab_y + g_0_x_xxxxxx_xxxxxy[k];

                g_0_x_xxxxxxy_xxxxy[k] = -g_0_x_xxxxxx_xxxxy[k] * ab_y + g_0_x_xxxxxx_xxxxyy[k];

                g_0_x_xxxxxxy_xxxxz[k] = -g_0_x_xxxxxx_xxxxz[k] * ab_y + g_0_x_xxxxxx_xxxxyz[k];

                g_0_x_xxxxxxy_xxxyy[k] = -g_0_x_xxxxxx_xxxyy[k] * ab_y + g_0_x_xxxxxx_xxxyyy[k];

                g_0_x_xxxxxxy_xxxyz[k] = -g_0_x_xxxxxx_xxxyz[k] * ab_y + g_0_x_xxxxxx_xxxyyz[k];

                g_0_x_xxxxxxy_xxxzz[k] = -g_0_x_xxxxxx_xxxzz[k] * ab_y + g_0_x_xxxxxx_xxxyzz[k];

                g_0_x_xxxxxxy_xxyyy[k] = -g_0_x_xxxxxx_xxyyy[k] * ab_y + g_0_x_xxxxxx_xxyyyy[k];

                g_0_x_xxxxxxy_xxyyz[k] = -g_0_x_xxxxxx_xxyyz[k] * ab_y + g_0_x_xxxxxx_xxyyyz[k];

                g_0_x_xxxxxxy_xxyzz[k] = -g_0_x_xxxxxx_xxyzz[k] * ab_y + g_0_x_xxxxxx_xxyyzz[k];

                g_0_x_xxxxxxy_xxzzz[k] = -g_0_x_xxxxxx_xxzzz[k] * ab_y + g_0_x_xxxxxx_xxyzzz[k];

                g_0_x_xxxxxxy_xyyyy[k] = -g_0_x_xxxxxx_xyyyy[k] * ab_y + g_0_x_xxxxxx_xyyyyy[k];

                g_0_x_xxxxxxy_xyyyz[k] = -g_0_x_xxxxxx_xyyyz[k] * ab_y + g_0_x_xxxxxx_xyyyyz[k];

                g_0_x_xxxxxxy_xyyzz[k] = -g_0_x_xxxxxx_xyyzz[k] * ab_y + g_0_x_xxxxxx_xyyyzz[k];

                g_0_x_xxxxxxy_xyzzz[k] = -g_0_x_xxxxxx_xyzzz[k] * ab_y + g_0_x_xxxxxx_xyyzzz[k];

                g_0_x_xxxxxxy_xzzzz[k] = -g_0_x_xxxxxx_xzzzz[k] * ab_y + g_0_x_xxxxxx_xyzzzz[k];

                g_0_x_xxxxxxy_yyyyy[k] = -g_0_x_xxxxxx_yyyyy[k] * ab_y + g_0_x_xxxxxx_yyyyyy[k];

                g_0_x_xxxxxxy_yyyyz[k] = -g_0_x_xxxxxx_yyyyz[k] * ab_y + g_0_x_xxxxxx_yyyyyz[k];

                g_0_x_xxxxxxy_yyyzz[k] = -g_0_x_xxxxxx_yyyzz[k] * ab_y + g_0_x_xxxxxx_yyyyzz[k];

                g_0_x_xxxxxxy_yyzzz[k] = -g_0_x_xxxxxx_yyzzz[k] * ab_y + g_0_x_xxxxxx_yyyzzz[k];

                g_0_x_xxxxxxy_yzzzz[k] = -g_0_x_xxxxxx_yzzzz[k] * ab_y + g_0_x_xxxxxx_yyzzzz[k];

                g_0_x_xxxxxxy_zzzzz[k] = -g_0_x_xxxxxx_zzzzz[k] * ab_y + g_0_x_xxxxxx_yzzzzz[k];
            }

            /// Set up 42-63 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxxz_xxxxx = cbuffer.data(kh_geom_01_off + 42 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxxxy = cbuffer.data(kh_geom_01_off + 43 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxxxz = cbuffer.data(kh_geom_01_off + 44 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxxyy = cbuffer.data(kh_geom_01_off + 45 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxxyz = cbuffer.data(kh_geom_01_off + 46 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxxzz = cbuffer.data(kh_geom_01_off + 47 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxyyy = cbuffer.data(kh_geom_01_off + 48 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxyyz = cbuffer.data(kh_geom_01_off + 49 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxyzz = cbuffer.data(kh_geom_01_off + 50 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xxzzz = cbuffer.data(kh_geom_01_off + 51 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xyyyy = cbuffer.data(kh_geom_01_off + 52 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xyyyz = cbuffer.data(kh_geom_01_off + 53 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xyyzz = cbuffer.data(kh_geom_01_off + 54 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xyzzz = cbuffer.data(kh_geom_01_off + 55 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_xzzzz = cbuffer.data(kh_geom_01_off + 56 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_yyyyy = cbuffer.data(kh_geom_01_off + 57 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_yyyyz = cbuffer.data(kh_geom_01_off + 58 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_yyyzz = cbuffer.data(kh_geom_01_off + 59 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_yyzzz = cbuffer.data(kh_geom_01_off + 60 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_yzzzz = cbuffer.data(kh_geom_01_off + 61 * ccomps * dcomps);

            auto g_0_x_xxxxxxz_zzzzz = cbuffer.data(kh_geom_01_off + 62 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxx_xxxxx, g_0_x_xxxxxx_xxxxxz, g_0_x_xxxxxx_xxxxy, g_0_x_xxxxxx_xxxxyz, g_0_x_xxxxxx_xxxxz, g_0_x_xxxxxx_xxxxzz, g_0_x_xxxxxx_xxxyy, g_0_x_xxxxxx_xxxyyz, g_0_x_xxxxxx_xxxyz, g_0_x_xxxxxx_xxxyzz, g_0_x_xxxxxx_xxxzz, g_0_x_xxxxxx_xxxzzz, g_0_x_xxxxxx_xxyyy, g_0_x_xxxxxx_xxyyyz, g_0_x_xxxxxx_xxyyz, g_0_x_xxxxxx_xxyyzz, g_0_x_xxxxxx_xxyzz, g_0_x_xxxxxx_xxyzzz, g_0_x_xxxxxx_xxzzz, g_0_x_xxxxxx_xxzzzz, g_0_x_xxxxxx_xyyyy, g_0_x_xxxxxx_xyyyyz, g_0_x_xxxxxx_xyyyz, g_0_x_xxxxxx_xyyyzz, g_0_x_xxxxxx_xyyzz, g_0_x_xxxxxx_xyyzzz, g_0_x_xxxxxx_xyzzz, g_0_x_xxxxxx_xyzzzz, g_0_x_xxxxxx_xzzzz, g_0_x_xxxxxx_xzzzzz, g_0_x_xxxxxx_yyyyy, g_0_x_xxxxxx_yyyyyz, g_0_x_xxxxxx_yyyyz, g_0_x_xxxxxx_yyyyzz, g_0_x_xxxxxx_yyyzz, g_0_x_xxxxxx_yyyzzz, g_0_x_xxxxxx_yyzzz, g_0_x_xxxxxx_yyzzzz, g_0_x_xxxxxx_yzzzz, g_0_x_xxxxxx_yzzzzz, g_0_x_xxxxxx_zzzzz, g_0_x_xxxxxx_zzzzzz, g_0_x_xxxxxxz_xxxxx, g_0_x_xxxxxxz_xxxxy, g_0_x_xxxxxxz_xxxxz, g_0_x_xxxxxxz_xxxyy, g_0_x_xxxxxxz_xxxyz, g_0_x_xxxxxxz_xxxzz, g_0_x_xxxxxxz_xxyyy, g_0_x_xxxxxxz_xxyyz, g_0_x_xxxxxxz_xxyzz, g_0_x_xxxxxxz_xxzzz, g_0_x_xxxxxxz_xyyyy, g_0_x_xxxxxxz_xyyyz, g_0_x_xxxxxxz_xyyzz, g_0_x_xxxxxxz_xyzzz, g_0_x_xxxxxxz_xzzzz, g_0_x_xxxxxxz_yyyyy, g_0_x_xxxxxxz_yyyyz, g_0_x_xxxxxxz_yyyzz, g_0_x_xxxxxxz_yyzzz, g_0_x_xxxxxxz_yzzzz, g_0_x_xxxxxxz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxxz_xxxxx[k] = -g_0_x_xxxxxx_xxxxx[k] * ab_z + g_0_x_xxxxxx_xxxxxz[k];

                g_0_x_xxxxxxz_xxxxy[k] = -g_0_x_xxxxxx_xxxxy[k] * ab_z + g_0_x_xxxxxx_xxxxyz[k];

                g_0_x_xxxxxxz_xxxxz[k] = -g_0_x_xxxxxx_xxxxz[k] * ab_z + g_0_x_xxxxxx_xxxxzz[k];

                g_0_x_xxxxxxz_xxxyy[k] = -g_0_x_xxxxxx_xxxyy[k] * ab_z + g_0_x_xxxxxx_xxxyyz[k];

                g_0_x_xxxxxxz_xxxyz[k] = -g_0_x_xxxxxx_xxxyz[k] * ab_z + g_0_x_xxxxxx_xxxyzz[k];

                g_0_x_xxxxxxz_xxxzz[k] = -g_0_x_xxxxxx_xxxzz[k] * ab_z + g_0_x_xxxxxx_xxxzzz[k];

                g_0_x_xxxxxxz_xxyyy[k] = -g_0_x_xxxxxx_xxyyy[k] * ab_z + g_0_x_xxxxxx_xxyyyz[k];

                g_0_x_xxxxxxz_xxyyz[k] = -g_0_x_xxxxxx_xxyyz[k] * ab_z + g_0_x_xxxxxx_xxyyzz[k];

                g_0_x_xxxxxxz_xxyzz[k] = -g_0_x_xxxxxx_xxyzz[k] * ab_z + g_0_x_xxxxxx_xxyzzz[k];

                g_0_x_xxxxxxz_xxzzz[k] = -g_0_x_xxxxxx_xxzzz[k] * ab_z + g_0_x_xxxxxx_xxzzzz[k];

                g_0_x_xxxxxxz_xyyyy[k] = -g_0_x_xxxxxx_xyyyy[k] * ab_z + g_0_x_xxxxxx_xyyyyz[k];

                g_0_x_xxxxxxz_xyyyz[k] = -g_0_x_xxxxxx_xyyyz[k] * ab_z + g_0_x_xxxxxx_xyyyzz[k];

                g_0_x_xxxxxxz_xyyzz[k] = -g_0_x_xxxxxx_xyyzz[k] * ab_z + g_0_x_xxxxxx_xyyzzz[k];

                g_0_x_xxxxxxz_xyzzz[k] = -g_0_x_xxxxxx_xyzzz[k] * ab_z + g_0_x_xxxxxx_xyzzzz[k];

                g_0_x_xxxxxxz_xzzzz[k] = -g_0_x_xxxxxx_xzzzz[k] * ab_z + g_0_x_xxxxxx_xzzzzz[k];

                g_0_x_xxxxxxz_yyyyy[k] = -g_0_x_xxxxxx_yyyyy[k] * ab_z + g_0_x_xxxxxx_yyyyyz[k];

                g_0_x_xxxxxxz_yyyyz[k] = -g_0_x_xxxxxx_yyyyz[k] * ab_z + g_0_x_xxxxxx_yyyyzz[k];

                g_0_x_xxxxxxz_yyyzz[k] = -g_0_x_xxxxxx_yyyzz[k] * ab_z + g_0_x_xxxxxx_yyyzzz[k];

                g_0_x_xxxxxxz_yyzzz[k] = -g_0_x_xxxxxx_yyzzz[k] * ab_z + g_0_x_xxxxxx_yyzzzz[k];

                g_0_x_xxxxxxz_yzzzz[k] = -g_0_x_xxxxxx_yzzzz[k] * ab_z + g_0_x_xxxxxx_yzzzzz[k];

                g_0_x_xxxxxxz_zzzzz[k] = -g_0_x_xxxxxx_zzzzz[k] * ab_z + g_0_x_xxxxxx_zzzzzz[k];
            }

            /// Set up 63-84 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxyy_xxxxx = cbuffer.data(kh_geom_01_off + 63 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxxxy = cbuffer.data(kh_geom_01_off + 64 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxxxz = cbuffer.data(kh_geom_01_off + 65 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxxyy = cbuffer.data(kh_geom_01_off + 66 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxxyz = cbuffer.data(kh_geom_01_off + 67 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxxzz = cbuffer.data(kh_geom_01_off + 68 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxyyy = cbuffer.data(kh_geom_01_off + 69 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxyyz = cbuffer.data(kh_geom_01_off + 70 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxyzz = cbuffer.data(kh_geom_01_off + 71 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xxzzz = cbuffer.data(kh_geom_01_off + 72 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xyyyy = cbuffer.data(kh_geom_01_off + 73 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xyyyz = cbuffer.data(kh_geom_01_off + 74 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xyyzz = cbuffer.data(kh_geom_01_off + 75 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xyzzz = cbuffer.data(kh_geom_01_off + 76 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_xzzzz = cbuffer.data(kh_geom_01_off + 77 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_yyyyy = cbuffer.data(kh_geom_01_off + 78 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_yyyyz = cbuffer.data(kh_geom_01_off + 79 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_yyyzz = cbuffer.data(kh_geom_01_off + 80 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_yyzzz = cbuffer.data(kh_geom_01_off + 81 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_yzzzz = cbuffer.data(kh_geom_01_off + 82 * ccomps * dcomps);

            auto g_0_x_xxxxxyy_zzzzz = cbuffer.data(kh_geom_01_off + 83 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxy_xxxxx, g_0_x_xxxxxy_xxxxxy, g_0_x_xxxxxy_xxxxy, g_0_x_xxxxxy_xxxxyy, g_0_x_xxxxxy_xxxxyz, g_0_x_xxxxxy_xxxxz, g_0_x_xxxxxy_xxxyy, g_0_x_xxxxxy_xxxyyy, g_0_x_xxxxxy_xxxyyz, g_0_x_xxxxxy_xxxyz, g_0_x_xxxxxy_xxxyzz, g_0_x_xxxxxy_xxxzz, g_0_x_xxxxxy_xxyyy, g_0_x_xxxxxy_xxyyyy, g_0_x_xxxxxy_xxyyyz, g_0_x_xxxxxy_xxyyz, g_0_x_xxxxxy_xxyyzz, g_0_x_xxxxxy_xxyzz, g_0_x_xxxxxy_xxyzzz, g_0_x_xxxxxy_xxzzz, g_0_x_xxxxxy_xyyyy, g_0_x_xxxxxy_xyyyyy, g_0_x_xxxxxy_xyyyyz, g_0_x_xxxxxy_xyyyz, g_0_x_xxxxxy_xyyyzz, g_0_x_xxxxxy_xyyzz, g_0_x_xxxxxy_xyyzzz, g_0_x_xxxxxy_xyzzz, g_0_x_xxxxxy_xyzzzz, g_0_x_xxxxxy_xzzzz, g_0_x_xxxxxy_yyyyy, g_0_x_xxxxxy_yyyyyy, g_0_x_xxxxxy_yyyyyz, g_0_x_xxxxxy_yyyyz, g_0_x_xxxxxy_yyyyzz, g_0_x_xxxxxy_yyyzz, g_0_x_xxxxxy_yyyzzz, g_0_x_xxxxxy_yyzzz, g_0_x_xxxxxy_yyzzzz, g_0_x_xxxxxy_yzzzz, g_0_x_xxxxxy_yzzzzz, g_0_x_xxxxxy_zzzzz, g_0_x_xxxxxyy_xxxxx, g_0_x_xxxxxyy_xxxxy, g_0_x_xxxxxyy_xxxxz, g_0_x_xxxxxyy_xxxyy, g_0_x_xxxxxyy_xxxyz, g_0_x_xxxxxyy_xxxzz, g_0_x_xxxxxyy_xxyyy, g_0_x_xxxxxyy_xxyyz, g_0_x_xxxxxyy_xxyzz, g_0_x_xxxxxyy_xxzzz, g_0_x_xxxxxyy_xyyyy, g_0_x_xxxxxyy_xyyyz, g_0_x_xxxxxyy_xyyzz, g_0_x_xxxxxyy_xyzzz, g_0_x_xxxxxyy_xzzzz, g_0_x_xxxxxyy_yyyyy, g_0_x_xxxxxyy_yyyyz, g_0_x_xxxxxyy_yyyzz, g_0_x_xxxxxyy_yyzzz, g_0_x_xxxxxyy_yzzzz, g_0_x_xxxxxyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxyy_xxxxx[k] = -g_0_x_xxxxxy_xxxxx[k] * ab_y + g_0_x_xxxxxy_xxxxxy[k];

                g_0_x_xxxxxyy_xxxxy[k] = -g_0_x_xxxxxy_xxxxy[k] * ab_y + g_0_x_xxxxxy_xxxxyy[k];

                g_0_x_xxxxxyy_xxxxz[k] = -g_0_x_xxxxxy_xxxxz[k] * ab_y + g_0_x_xxxxxy_xxxxyz[k];

                g_0_x_xxxxxyy_xxxyy[k] = -g_0_x_xxxxxy_xxxyy[k] * ab_y + g_0_x_xxxxxy_xxxyyy[k];

                g_0_x_xxxxxyy_xxxyz[k] = -g_0_x_xxxxxy_xxxyz[k] * ab_y + g_0_x_xxxxxy_xxxyyz[k];

                g_0_x_xxxxxyy_xxxzz[k] = -g_0_x_xxxxxy_xxxzz[k] * ab_y + g_0_x_xxxxxy_xxxyzz[k];

                g_0_x_xxxxxyy_xxyyy[k] = -g_0_x_xxxxxy_xxyyy[k] * ab_y + g_0_x_xxxxxy_xxyyyy[k];

                g_0_x_xxxxxyy_xxyyz[k] = -g_0_x_xxxxxy_xxyyz[k] * ab_y + g_0_x_xxxxxy_xxyyyz[k];

                g_0_x_xxxxxyy_xxyzz[k] = -g_0_x_xxxxxy_xxyzz[k] * ab_y + g_0_x_xxxxxy_xxyyzz[k];

                g_0_x_xxxxxyy_xxzzz[k] = -g_0_x_xxxxxy_xxzzz[k] * ab_y + g_0_x_xxxxxy_xxyzzz[k];

                g_0_x_xxxxxyy_xyyyy[k] = -g_0_x_xxxxxy_xyyyy[k] * ab_y + g_0_x_xxxxxy_xyyyyy[k];

                g_0_x_xxxxxyy_xyyyz[k] = -g_0_x_xxxxxy_xyyyz[k] * ab_y + g_0_x_xxxxxy_xyyyyz[k];

                g_0_x_xxxxxyy_xyyzz[k] = -g_0_x_xxxxxy_xyyzz[k] * ab_y + g_0_x_xxxxxy_xyyyzz[k];

                g_0_x_xxxxxyy_xyzzz[k] = -g_0_x_xxxxxy_xyzzz[k] * ab_y + g_0_x_xxxxxy_xyyzzz[k];

                g_0_x_xxxxxyy_xzzzz[k] = -g_0_x_xxxxxy_xzzzz[k] * ab_y + g_0_x_xxxxxy_xyzzzz[k];

                g_0_x_xxxxxyy_yyyyy[k] = -g_0_x_xxxxxy_yyyyy[k] * ab_y + g_0_x_xxxxxy_yyyyyy[k];

                g_0_x_xxxxxyy_yyyyz[k] = -g_0_x_xxxxxy_yyyyz[k] * ab_y + g_0_x_xxxxxy_yyyyyz[k];

                g_0_x_xxxxxyy_yyyzz[k] = -g_0_x_xxxxxy_yyyzz[k] * ab_y + g_0_x_xxxxxy_yyyyzz[k];

                g_0_x_xxxxxyy_yyzzz[k] = -g_0_x_xxxxxy_yyzzz[k] * ab_y + g_0_x_xxxxxy_yyyzzz[k];

                g_0_x_xxxxxyy_yzzzz[k] = -g_0_x_xxxxxy_yzzzz[k] * ab_y + g_0_x_xxxxxy_yyzzzz[k];

                g_0_x_xxxxxyy_zzzzz[k] = -g_0_x_xxxxxy_zzzzz[k] * ab_y + g_0_x_xxxxxy_yzzzzz[k];
            }

            /// Set up 84-105 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxyz_xxxxx = cbuffer.data(kh_geom_01_off + 84 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxxxy = cbuffer.data(kh_geom_01_off + 85 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxxxz = cbuffer.data(kh_geom_01_off + 86 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxxyy = cbuffer.data(kh_geom_01_off + 87 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxxyz = cbuffer.data(kh_geom_01_off + 88 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxxzz = cbuffer.data(kh_geom_01_off + 89 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxyyy = cbuffer.data(kh_geom_01_off + 90 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxyyz = cbuffer.data(kh_geom_01_off + 91 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxyzz = cbuffer.data(kh_geom_01_off + 92 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xxzzz = cbuffer.data(kh_geom_01_off + 93 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xyyyy = cbuffer.data(kh_geom_01_off + 94 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xyyyz = cbuffer.data(kh_geom_01_off + 95 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xyyzz = cbuffer.data(kh_geom_01_off + 96 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xyzzz = cbuffer.data(kh_geom_01_off + 97 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_xzzzz = cbuffer.data(kh_geom_01_off + 98 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_yyyyy = cbuffer.data(kh_geom_01_off + 99 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_yyyyz = cbuffer.data(kh_geom_01_off + 100 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_yyyzz = cbuffer.data(kh_geom_01_off + 101 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_yyzzz = cbuffer.data(kh_geom_01_off + 102 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_yzzzz = cbuffer.data(kh_geom_01_off + 103 * ccomps * dcomps);

            auto g_0_x_xxxxxyz_zzzzz = cbuffer.data(kh_geom_01_off + 104 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxyz_xxxxx, g_0_x_xxxxxyz_xxxxy, g_0_x_xxxxxyz_xxxxz, g_0_x_xxxxxyz_xxxyy, g_0_x_xxxxxyz_xxxyz, g_0_x_xxxxxyz_xxxzz, g_0_x_xxxxxyz_xxyyy, g_0_x_xxxxxyz_xxyyz, g_0_x_xxxxxyz_xxyzz, g_0_x_xxxxxyz_xxzzz, g_0_x_xxxxxyz_xyyyy, g_0_x_xxxxxyz_xyyyz, g_0_x_xxxxxyz_xyyzz, g_0_x_xxxxxyz_xyzzz, g_0_x_xxxxxyz_xzzzz, g_0_x_xxxxxyz_yyyyy, g_0_x_xxxxxyz_yyyyz, g_0_x_xxxxxyz_yyyzz, g_0_x_xxxxxyz_yyzzz, g_0_x_xxxxxyz_yzzzz, g_0_x_xxxxxyz_zzzzz, g_0_x_xxxxxz_xxxxx, g_0_x_xxxxxz_xxxxxy, g_0_x_xxxxxz_xxxxy, g_0_x_xxxxxz_xxxxyy, g_0_x_xxxxxz_xxxxyz, g_0_x_xxxxxz_xxxxz, g_0_x_xxxxxz_xxxyy, g_0_x_xxxxxz_xxxyyy, g_0_x_xxxxxz_xxxyyz, g_0_x_xxxxxz_xxxyz, g_0_x_xxxxxz_xxxyzz, g_0_x_xxxxxz_xxxzz, g_0_x_xxxxxz_xxyyy, g_0_x_xxxxxz_xxyyyy, g_0_x_xxxxxz_xxyyyz, g_0_x_xxxxxz_xxyyz, g_0_x_xxxxxz_xxyyzz, g_0_x_xxxxxz_xxyzz, g_0_x_xxxxxz_xxyzzz, g_0_x_xxxxxz_xxzzz, g_0_x_xxxxxz_xyyyy, g_0_x_xxxxxz_xyyyyy, g_0_x_xxxxxz_xyyyyz, g_0_x_xxxxxz_xyyyz, g_0_x_xxxxxz_xyyyzz, g_0_x_xxxxxz_xyyzz, g_0_x_xxxxxz_xyyzzz, g_0_x_xxxxxz_xyzzz, g_0_x_xxxxxz_xyzzzz, g_0_x_xxxxxz_xzzzz, g_0_x_xxxxxz_yyyyy, g_0_x_xxxxxz_yyyyyy, g_0_x_xxxxxz_yyyyyz, g_0_x_xxxxxz_yyyyz, g_0_x_xxxxxz_yyyyzz, g_0_x_xxxxxz_yyyzz, g_0_x_xxxxxz_yyyzzz, g_0_x_xxxxxz_yyzzz, g_0_x_xxxxxz_yyzzzz, g_0_x_xxxxxz_yzzzz, g_0_x_xxxxxz_yzzzzz, g_0_x_xxxxxz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxyz_xxxxx[k] = -g_0_x_xxxxxz_xxxxx[k] * ab_y + g_0_x_xxxxxz_xxxxxy[k];

                g_0_x_xxxxxyz_xxxxy[k] = -g_0_x_xxxxxz_xxxxy[k] * ab_y + g_0_x_xxxxxz_xxxxyy[k];

                g_0_x_xxxxxyz_xxxxz[k] = -g_0_x_xxxxxz_xxxxz[k] * ab_y + g_0_x_xxxxxz_xxxxyz[k];

                g_0_x_xxxxxyz_xxxyy[k] = -g_0_x_xxxxxz_xxxyy[k] * ab_y + g_0_x_xxxxxz_xxxyyy[k];

                g_0_x_xxxxxyz_xxxyz[k] = -g_0_x_xxxxxz_xxxyz[k] * ab_y + g_0_x_xxxxxz_xxxyyz[k];

                g_0_x_xxxxxyz_xxxzz[k] = -g_0_x_xxxxxz_xxxzz[k] * ab_y + g_0_x_xxxxxz_xxxyzz[k];

                g_0_x_xxxxxyz_xxyyy[k] = -g_0_x_xxxxxz_xxyyy[k] * ab_y + g_0_x_xxxxxz_xxyyyy[k];

                g_0_x_xxxxxyz_xxyyz[k] = -g_0_x_xxxxxz_xxyyz[k] * ab_y + g_0_x_xxxxxz_xxyyyz[k];

                g_0_x_xxxxxyz_xxyzz[k] = -g_0_x_xxxxxz_xxyzz[k] * ab_y + g_0_x_xxxxxz_xxyyzz[k];

                g_0_x_xxxxxyz_xxzzz[k] = -g_0_x_xxxxxz_xxzzz[k] * ab_y + g_0_x_xxxxxz_xxyzzz[k];

                g_0_x_xxxxxyz_xyyyy[k] = -g_0_x_xxxxxz_xyyyy[k] * ab_y + g_0_x_xxxxxz_xyyyyy[k];

                g_0_x_xxxxxyz_xyyyz[k] = -g_0_x_xxxxxz_xyyyz[k] * ab_y + g_0_x_xxxxxz_xyyyyz[k];

                g_0_x_xxxxxyz_xyyzz[k] = -g_0_x_xxxxxz_xyyzz[k] * ab_y + g_0_x_xxxxxz_xyyyzz[k];

                g_0_x_xxxxxyz_xyzzz[k] = -g_0_x_xxxxxz_xyzzz[k] * ab_y + g_0_x_xxxxxz_xyyzzz[k];

                g_0_x_xxxxxyz_xzzzz[k] = -g_0_x_xxxxxz_xzzzz[k] * ab_y + g_0_x_xxxxxz_xyzzzz[k];

                g_0_x_xxxxxyz_yyyyy[k] = -g_0_x_xxxxxz_yyyyy[k] * ab_y + g_0_x_xxxxxz_yyyyyy[k];

                g_0_x_xxxxxyz_yyyyz[k] = -g_0_x_xxxxxz_yyyyz[k] * ab_y + g_0_x_xxxxxz_yyyyyz[k];

                g_0_x_xxxxxyz_yyyzz[k] = -g_0_x_xxxxxz_yyyzz[k] * ab_y + g_0_x_xxxxxz_yyyyzz[k];

                g_0_x_xxxxxyz_yyzzz[k] = -g_0_x_xxxxxz_yyzzz[k] * ab_y + g_0_x_xxxxxz_yyyzzz[k];

                g_0_x_xxxxxyz_yzzzz[k] = -g_0_x_xxxxxz_yzzzz[k] * ab_y + g_0_x_xxxxxz_yyzzzz[k];

                g_0_x_xxxxxyz_zzzzz[k] = -g_0_x_xxxxxz_zzzzz[k] * ab_y + g_0_x_xxxxxz_yzzzzz[k];
            }

            /// Set up 105-126 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxxzz_xxxxx = cbuffer.data(kh_geom_01_off + 105 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxxxy = cbuffer.data(kh_geom_01_off + 106 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxxxz = cbuffer.data(kh_geom_01_off + 107 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxxyy = cbuffer.data(kh_geom_01_off + 108 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxxyz = cbuffer.data(kh_geom_01_off + 109 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxxzz = cbuffer.data(kh_geom_01_off + 110 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxyyy = cbuffer.data(kh_geom_01_off + 111 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxyyz = cbuffer.data(kh_geom_01_off + 112 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxyzz = cbuffer.data(kh_geom_01_off + 113 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xxzzz = cbuffer.data(kh_geom_01_off + 114 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xyyyy = cbuffer.data(kh_geom_01_off + 115 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xyyyz = cbuffer.data(kh_geom_01_off + 116 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xyyzz = cbuffer.data(kh_geom_01_off + 117 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xyzzz = cbuffer.data(kh_geom_01_off + 118 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_xzzzz = cbuffer.data(kh_geom_01_off + 119 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_yyyyy = cbuffer.data(kh_geom_01_off + 120 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_yyyyz = cbuffer.data(kh_geom_01_off + 121 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_yyyzz = cbuffer.data(kh_geom_01_off + 122 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_yyzzz = cbuffer.data(kh_geom_01_off + 123 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_yzzzz = cbuffer.data(kh_geom_01_off + 124 * ccomps * dcomps);

            auto g_0_x_xxxxxzz_zzzzz = cbuffer.data(kh_geom_01_off + 125 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxxz_xxxxx, g_0_x_xxxxxz_xxxxxz, g_0_x_xxxxxz_xxxxy, g_0_x_xxxxxz_xxxxyz, g_0_x_xxxxxz_xxxxz, g_0_x_xxxxxz_xxxxzz, g_0_x_xxxxxz_xxxyy, g_0_x_xxxxxz_xxxyyz, g_0_x_xxxxxz_xxxyz, g_0_x_xxxxxz_xxxyzz, g_0_x_xxxxxz_xxxzz, g_0_x_xxxxxz_xxxzzz, g_0_x_xxxxxz_xxyyy, g_0_x_xxxxxz_xxyyyz, g_0_x_xxxxxz_xxyyz, g_0_x_xxxxxz_xxyyzz, g_0_x_xxxxxz_xxyzz, g_0_x_xxxxxz_xxyzzz, g_0_x_xxxxxz_xxzzz, g_0_x_xxxxxz_xxzzzz, g_0_x_xxxxxz_xyyyy, g_0_x_xxxxxz_xyyyyz, g_0_x_xxxxxz_xyyyz, g_0_x_xxxxxz_xyyyzz, g_0_x_xxxxxz_xyyzz, g_0_x_xxxxxz_xyyzzz, g_0_x_xxxxxz_xyzzz, g_0_x_xxxxxz_xyzzzz, g_0_x_xxxxxz_xzzzz, g_0_x_xxxxxz_xzzzzz, g_0_x_xxxxxz_yyyyy, g_0_x_xxxxxz_yyyyyz, g_0_x_xxxxxz_yyyyz, g_0_x_xxxxxz_yyyyzz, g_0_x_xxxxxz_yyyzz, g_0_x_xxxxxz_yyyzzz, g_0_x_xxxxxz_yyzzz, g_0_x_xxxxxz_yyzzzz, g_0_x_xxxxxz_yzzzz, g_0_x_xxxxxz_yzzzzz, g_0_x_xxxxxz_zzzzz, g_0_x_xxxxxz_zzzzzz, g_0_x_xxxxxzz_xxxxx, g_0_x_xxxxxzz_xxxxy, g_0_x_xxxxxzz_xxxxz, g_0_x_xxxxxzz_xxxyy, g_0_x_xxxxxzz_xxxyz, g_0_x_xxxxxzz_xxxzz, g_0_x_xxxxxzz_xxyyy, g_0_x_xxxxxzz_xxyyz, g_0_x_xxxxxzz_xxyzz, g_0_x_xxxxxzz_xxzzz, g_0_x_xxxxxzz_xyyyy, g_0_x_xxxxxzz_xyyyz, g_0_x_xxxxxzz_xyyzz, g_0_x_xxxxxzz_xyzzz, g_0_x_xxxxxzz_xzzzz, g_0_x_xxxxxzz_yyyyy, g_0_x_xxxxxzz_yyyyz, g_0_x_xxxxxzz_yyyzz, g_0_x_xxxxxzz_yyzzz, g_0_x_xxxxxzz_yzzzz, g_0_x_xxxxxzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxxzz_xxxxx[k] = -g_0_x_xxxxxz_xxxxx[k] * ab_z + g_0_x_xxxxxz_xxxxxz[k];

                g_0_x_xxxxxzz_xxxxy[k] = -g_0_x_xxxxxz_xxxxy[k] * ab_z + g_0_x_xxxxxz_xxxxyz[k];

                g_0_x_xxxxxzz_xxxxz[k] = -g_0_x_xxxxxz_xxxxz[k] * ab_z + g_0_x_xxxxxz_xxxxzz[k];

                g_0_x_xxxxxzz_xxxyy[k] = -g_0_x_xxxxxz_xxxyy[k] * ab_z + g_0_x_xxxxxz_xxxyyz[k];

                g_0_x_xxxxxzz_xxxyz[k] = -g_0_x_xxxxxz_xxxyz[k] * ab_z + g_0_x_xxxxxz_xxxyzz[k];

                g_0_x_xxxxxzz_xxxzz[k] = -g_0_x_xxxxxz_xxxzz[k] * ab_z + g_0_x_xxxxxz_xxxzzz[k];

                g_0_x_xxxxxzz_xxyyy[k] = -g_0_x_xxxxxz_xxyyy[k] * ab_z + g_0_x_xxxxxz_xxyyyz[k];

                g_0_x_xxxxxzz_xxyyz[k] = -g_0_x_xxxxxz_xxyyz[k] * ab_z + g_0_x_xxxxxz_xxyyzz[k];

                g_0_x_xxxxxzz_xxyzz[k] = -g_0_x_xxxxxz_xxyzz[k] * ab_z + g_0_x_xxxxxz_xxyzzz[k];

                g_0_x_xxxxxzz_xxzzz[k] = -g_0_x_xxxxxz_xxzzz[k] * ab_z + g_0_x_xxxxxz_xxzzzz[k];

                g_0_x_xxxxxzz_xyyyy[k] = -g_0_x_xxxxxz_xyyyy[k] * ab_z + g_0_x_xxxxxz_xyyyyz[k];

                g_0_x_xxxxxzz_xyyyz[k] = -g_0_x_xxxxxz_xyyyz[k] * ab_z + g_0_x_xxxxxz_xyyyzz[k];

                g_0_x_xxxxxzz_xyyzz[k] = -g_0_x_xxxxxz_xyyzz[k] * ab_z + g_0_x_xxxxxz_xyyzzz[k];

                g_0_x_xxxxxzz_xyzzz[k] = -g_0_x_xxxxxz_xyzzz[k] * ab_z + g_0_x_xxxxxz_xyzzzz[k];

                g_0_x_xxxxxzz_xzzzz[k] = -g_0_x_xxxxxz_xzzzz[k] * ab_z + g_0_x_xxxxxz_xzzzzz[k];

                g_0_x_xxxxxzz_yyyyy[k] = -g_0_x_xxxxxz_yyyyy[k] * ab_z + g_0_x_xxxxxz_yyyyyz[k];

                g_0_x_xxxxxzz_yyyyz[k] = -g_0_x_xxxxxz_yyyyz[k] * ab_z + g_0_x_xxxxxz_yyyyzz[k];

                g_0_x_xxxxxzz_yyyzz[k] = -g_0_x_xxxxxz_yyyzz[k] * ab_z + g_0_x_xxxxxz_yyyzzz[k];

                g_0_x_xxxxxzz_yyzzz[k] = -g_0_x_xxxxxz_yyzzz[k] * ab_z + g_0_x_xxxxxz_yyzzzz[k];

                g_0_x_xxxxxzz_yzzzz[k] = -g_0_x_xxxxxz_yzzzz[k] * ab_z + g_0_x_xxxxxz_yzzzzz[k];

                g_0_x_xxxxxzz_zzzzz[k] = -g_0_x_xxxxxz_zzzzz[k] * ab_z + g_0_x_xxxxxz_zzzzzz[k];
            }

            /// Set up 126-147 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxyyy_xxxxx = cbuffer.data(kh_geom_01_off + 126 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxxxy = cbuffer.data(kh_geom_01_off + 127 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxxxz = cbuffer.data(kh_geom_01_off + 128 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxxyy = cbuffer.data(kh_geom_01_off + 129 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxxyz = cbuffer.data(kh_geom_01_off + 130 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxxzz = cbuffer.data(kh_geom_01_off + 131 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxyyy = cbuffer.data(kh_geom_01_off + 132 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxyyz = cbuffer.data(kh_geom_01_off + 133 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxyzz = cbuffer.data(kh_geom_01_off + 134 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xxzzz = cbuffer.data(kh_geom_01_off + 135 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xyyyy = cbuffer.data(kh_geom_01_off + 136 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xyyyz = cbuffer.data(kh_geom_01_off + 137 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xyyzz = cbuffer.data(kh_geom_01_off + 138 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xyzzz = cbuffer.data(kh_geom_01_off + 139 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_xzzzz = cbuffer.data(kh_geom_01_off + 140 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_yyyyy = cbuffer.data(kh_geom_01_off + 141 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_yyyyz = cbuffer.data(kh_geom_01_off + 142 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_yyyzz = cbuffer.data(kh_geom_01_off + 143 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_yyzzz = cbuffer.data(kh_geom_01_off + 144 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_yzzzz = cbuffer.data(kh_geom_01_off + 145 * ccomps * dcomps);

            auto g_0_x_xxxxyyy_zzzzz = cbuffer.data(kh_geom_01_off + 146 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxyy_xxxxx, g_0_x_xxxxyy_xxxxxy, g_0_x_xxxxyy_xxxxy, g_0_x_xxxxyy_xxxxyy, g_0_x_xxxxyy_xxxxyz, g_0_x_xxxxyy_xxxxz, g_0_x_xxxxyy_xxxyy, g_0_x_xxxxyy_xxxyyy, g_0_x_xxxxyy_xxxyyz, g_0_x_xxxxyy_xxxyz, g_0_x_xxxxyy_xxxyzz, g_0_x_xxxxyy_xxxzz, g_0_x_xxxxyy_xxyyy, g_0_x_xxxxyy_xxyyyy, g_0_x_xxxxyy_xxyyyz, g_0_x_xxxxyy_xxyyz, g_0_x_xxxxyy_xxyyzz, g_0_x_xxxxyy_xxyzz, g_0_x_xxxxyy_xxyzzz, g_0_x_xxxxyy_xxzzz, g_0_x_xxxxyy_xyyyy, g_0_x_xxxxyy_xyyyyy, g_0_x_xxxxyy_xyyyyz, g_0_x_xxxxyy_xyyyz, g_0_x_xxxxyy_xyyyzz, g_0_x_xxxxyy_xyyzz, g_0_x_xxxxyy_xyyzzz, g_0_x_xxxxyy_xyzzz, g_0_x_xxxxyy_xyzzzz, g_0_x_xxxxyy_xzzzz, g_0_x_xxxxyy_yyyyy, g_0_x_xxxxyy_yyyyyy, g_0_x_xxxxyy_yyyyyz, g_0_x_xxxxyy_yyyyz, g_0_x_xxxxyy_yyyyzz, g_0_x_xxxxyy_yyyzz, g_0_x_xxxxyy_yyyzzz, g_0_x_xxxxyy_yyzzz, g_0_x_xxxxyy_yyzzzz, g_0_x_xxxxyy_yzzzz, g_0_x_xxxxyy_yzzzzz, g_0_x_xxxxyy_zzzzz, g_0_x_xxxxyyy_xxxxx, g_0_x_xxxxyyy_xxxxy, g_0_x_xxxxyyy_xxxxz, g_0_x_xxxxyyy_xxxyy, g_0_x_xxxxyyy_xxxyz, g_0_x_xxxxyyy_xxxzz, g_0_x_xxxxyyy_xxyyy, g_0_x_xxxxyyy_xxyyz, g_0_x_xxxxyyy_xxyzz, g_0_x_xxxxyyy_xxzzz, g_0_x_xxxxyyy_xyyyy, g_0_x_xxxxyyy_xyyyz, g_0_x_xxxxyyy_xyyzz, g_0_x_xxxxyyy_xyzzz, g_0_x_xxxxyyy_xzzzz, g_0_x_xxxxyyy_yyyyy, g_0_x_xxxxyyy_yyyyz, g_0_x_xxxxyyy_yyyzz, g_0_x_xxxxyyy_yyzzz, g_0_x_xxxxyyy_yzzzz, g_0_x_xxxxyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxyyy_xxxxx[k] = -g_0_x_xxxxyy_xxxxx[k] * ab_y + g_0_x_xxxxyy_xxxxxy[k];

                g_0_x_xxxxyyy_xxxxy[k] = -g_0_x_xxxxyy_xxxxy[k] * ab_y + g_0_x_xxxxyy_xxxxyy[k];

                g_0_x_xxxxyyy_xxxxz[k] = -g_0_x_xxxxyy_xxxxz[k] * ab_y + g_0_x_xxxxyy_xxxxyz[k];

                g_0_x_xxxxyyy_xxxyy[k] = -g_0_x_xxxxyy_xxxyy[k] * ab_y + g_0_x_xxxxyy_xxxyyy[k];

                g_0_x_xxxxyyy_xxxyz[k] = -g_0_x_xxxxyy_xxxyz[k] * ab_y + g_0_x_xxxxyy_xxxyyz[k];

                g_0_x_xxxxyyy_xxxzz[k] = -g_0_x_xxxxyy_xxxzz[k] * ab_y + g_0_x_xxxxyy_xxxyzz[k];

                g_0_x_xxxxyyy_xxyyy[k] = -g_0_x_xxxxyy_xxyyy[k] * ab_y + g_0_x_xxxxyy_xxyyyy[k];

                g_0_x_xxxxyyy_xxyyz[k] = -g_0_x_xxxxyy_xxyyz[k] * ab_y + g_0_x_xxxxyy_xxyyyz[k];

                g_0_x_xxxxyyy_xxyzz[k] = -g_0_x_xxxxyy_xxyzz[k] * ab_y + g_0_x_xxxxyy_xxyyzz[k];

                g_0_x_xxxxyyy_xxzzz[k] = -g_0_x_xxxxyy_xxzzz[k] * ab_y + g_0_x_xxxxyy_xxyzzz[k];

                g_0_x_xxxxyyy_xyyyy[k] = -g_0_x_xxxxyy_xyyyy[k] * ab_y + g_0_x_xxxxyy_xyyyyy[k];

                g_0_x_xxxxyyy_xyyyz[k] = -g_0_x_xxxxyy_xyyyz[k] * ab_y + g_0_x_xxxxyy_xyyyyz[k];

                g_0_x_xxxxyyy_xyyzz[k] = -g_0_x_xxxxyy_xyyzz[k] * ab_y + g_0_x_xxxxyy_xyyyzz[k];

                g_0_x_xxxxyyy_xyzzz[k] = -g_0_x_xxxxyy_xyzzz[k] * ab_y + g_0_x_xxxxyy_xyyzzz[k];

                g_0_x_xxxxyyy_xzzzz[k] = -g_0_x_xxxxyy_xzzzz[k] * ab_y + g_0_x_xxxxyy_xyzzzz[k];

                g_0_x_xxxxyyy_yyyyy[k] = -g_0_x_xxxxyy_yyyyy[k] * ab_y + g_0_x_xxxxyy_yyyyyy[k];

                g_0_x_xxxxyyy_yyyyz[k] = -g_0_x_xxxxyy_yyyyz[k] * ab_y + g_0_x_xxxxyy_yyyyyz[k];

                g_0_x_xxxxyyy_yyyzz[k] = -g_0_x_xxxxyy_yyyzz[k] * ab_y + g_0_x_xxxxyy_yyyyzz[k];

                g_0_x_xxxxyyy_yyzzz[k] = -g_0_x_xxxxyy_yyzzz[k] * ab_y + g_0_x_xxxxyy_yyyzzz[k];

                g_0_x_xxxxyyy_yzzzz[k] = -g_0_x_xxxxyy_yzzzz[k] * ab_y + g_0_x_xxxxyy_yyzzzz[k];

                g_0_x_xxxxyyy_zzzzz[k] = -g_0_x_xxxxyy_zzzzz[k] * ab_y + g_0_x_xxxxyy_yzzzzz[k];
            }

            /// Set up 147-168 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxyyz_xxxxx = cbuffer.data(kh_geom_01_off + 147 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxxxy = cbuffer.data(kh_geom_01_off + 148 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxxxz = cbuffer.data(kh_geom_01_off + 149 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxxyy = cbuffer.data(kh_geom_01_off + 150 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxxyz = cbuffer.data(kh_geom_01_off + 151 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxxzz = cbuffer.data(kh_geom_01_off + 152 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxyyy = cbuffer.data(kh_geom_01_off + 153 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxyyz = cbuffer.data(kh_geom_01_off + 154 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxyzz = cbuffer.data(kh_geom_01_off + 155 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xxzzz = cbuffer.data(kh_geom_01_off + 156 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xyyyy = cbuffer.data(kh_geom_01_off + 157 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xyyyz = cbuffer.data(kh_geom_01_off + 158 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xyyzz = cbuffer.data(kh_geom_01_off + 159 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xyzzz = cbuffer.data(kh_geom_01_off + 160 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_xzzzz = cbuffer.data(kh_geom_01_off + 161 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_yyyyy = cbuffer.data(kh_geom_01_off + 162 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_yyyyz = cbuffer.data(kh_geom_01_off + 163 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_yyyzz = cbuffer.data(kh_geom_01_off + 164 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_yyzzz = cbuffer.data(kh_geom_01_off + 165 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_yzzzz = cbuffer.data(kh_geom_01_off + 166 * ccomps * dcomps);

            auto g_0_x_xxxxyyz_zzzzz = cbuffer.data(kh_geom_01_off + 167 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxyyz_xxxxx, g_0_x_xxxxyyz_xxxxy, g_0_x_xxxxyyz_xxxxz, g_0_x_xxxxyyz_xxxyy, g_0_x_xxxxyyz_xxxyz, g_0_x_xxxxyyz_xxxzz, g_0_x_xxxxyyz_xxyyy, g_0_x_xxxxyyz_xxyyz, g_0_x_xxxxyyz_xxyzz, g_0_x_xxxxyyz_xxzzz, g_0_x_xxxxyyz_xyyyy, g_0_x_xxxxyyz_xyyyz, g_0_x_xxxxyyz_xyyzz, g_0_x_xxxxyyz_xyzzz, g_0_x_xxxxyyz_xzzzz, g_0_x_xxxxyyz_yyyyy, g_0_x_xxxxyyz_yyyyz, g_0_x_xxxxyyz_yyyzz, g_0_x_xxxxyyz_yyzzz, g_0_x_xxxxyyz_yzzzz, g_0_x_xxxxyyz_zzzzz, g_0_x_xxxxyz_xxxxx, g_0_x_xxxxyz_xxxxxy, g_0_x_xxxxyz_xxxxy, g_0_x_xxxxyz_xxxxyy, g_0_x_xxxxyz_xxxxyz, g_0_x_xxxxyz_xxxxz, g_0_x_xxxxyz_xxxyy, g_0_x_xxxxyz_xxxyyy, g_0_x_xxxxyz_xxxyyz, g_0_x_xxxxyz_xxxyz, g_0_x_xxxxyz_xxxyzz, g_0_x_xxxxyz_xxxzz, g_0_x_xxxxyz_xxyyy, g_0_x_xxxxyz_xxyyyy, g_0_x_xxxxyz_xxyyyz, g_0_x_xxxxyz_xxyyz, g_0_x_xxxxyz_xxyyzz, g_0_x_xxxxyz_xxyzz, g_0_x_xxxxyz_xxyzzz, g_0_x_xxxxyz_xxzzz, g_0_x_xxxxyz_xyyyy, g_0_x_xxxxyz_xyyyyy, g_0_x_xxxxyz_xyyyyz, g_0_x_xxxxyz_xyyyz, g_0_x_xxxxyz_xyyyzz, g_0_x_xxxxyz_xyyzz, g_0_x_xxxxyz_xyyzzz, g_0_x_xxxxyz_xyzzz, g_0_x_xxxxyz_xyzzzz, g_0_x_xxxxyz_xzzzz, g_0_x_xxxxyz_yyyyy, g_0_x_xxxxyz_yyyyyy, g_0_x_xxxxyz_yyyyyz, g_0_x_xxxxyz_yyyyz, g_0_x_xxxxyz_yyyyzz, g_0_x_xxxxyz_yyyzz, g_0_x_xxxxyz_yyyzzz, g_0_x_xxxxyz_yyzzz, g_0_x_xxxxyz_yyzzzz, g_0_x_xxxxyz_yzzzz, g_0_x_xxxxyz_yzzzzz, g_0_x_xxxxyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxyyz_xxxxx[k] = -g_0_x_xxxxyz_xxxxx[k] * ab_y + g_0_x_xxxxyz_xxxxxy[k];

                g_0_x_xxxxyyz_xxxxy[k] = -g_0_x_xxxxyz_xxxxy[k] * ab_y + g_0_x_xxxxyz_xxxxyy[k];

                g_0_x_xxxxyyz_xxxxz[k] = -g_0_x_xxxxyz_xxxxz[k] * ab_y + g_0_x_xxxxyz_xxxxyz[k];

                g_0_x_xxxxyyz_xxxyy[k] = -g_0_x_xxxxyz_xxxyy[k] * ab_y + g_0_x_xxxxyz_xxxyyy[k];

                g_0_x_xxxxyyz_xxxyz[k] = -g_0_x_xxxxyz_xxxyz[k] * ab_y + g_0_x_xxxxyz_xxxyyz[k];

                g_0_x_xxxxyyz_xxxzz[k] = -g_0_x_xxxxyz_xxxzz[k] * ab_y + g_0_x_xxxxyz_xxxyzz[k];

                g_0_x_xxxxyyz_xxyyy[k] = -g_0_x_xxxxyz_xxyyy[k] * ab_y + g_0_x_xxxxyz_xxyyyy[k];

                g_0_x_xxxxyyz_xxyyz[k] = -g_0_x_xxxxyz_xxyyz[k] * ab_y + g_0_x_xxxxyz_xxyyyz[k];

                g_0_x_xxxxyyz_xxyzz[k] = -g_0_x_xxxxyz_xxyzz[k] * ab_y + g_0_x_xxxxyz_xxyyzz[k];

                g_0_x_xxxxyyz_xxzzz[k] = -g_0_x_xxxxyz_xxzzz[k] * ab_y + g_0_x_xxxxyz_xxyzzz[k];

                g_0_x_xxxxyyz_xyyyy[k] = -g_0_x_xxxxyz_xyyyy[k] * ab_y + g_0_x_xxxxyz_xyyyyy[k];

                g_0_x_xxxxyyz_xyyyz[k] = -g_0_x_xxxxyz_xyyyz[k] * ab_y + g_0_x_xxxxyz_xyyyyz[k];

                g_0_x_xxxxyyz_xyyzz[k] = -g_0_x_xxxxyz_xyyzz[k] * ab_y + g_0_x_xxxxyz_xyyyzz[k];

                g_0_x_xxxxyyz_xyzzz[k] = -g_0_x_xxxxyz_xyzzz[k] * ab_y + g_0_x_xxxxyz_xyyzzz[k];

                g_0_x_xxxxyyz_xzzzz[k] = -g_0_x_xxxxyz_xzzzz[k] * ab_y + g_0_x_xxxxyz_xyzzzz[k];

                g_0_x_xxxxyyz_yyyyy[k] = -g_0_x_xxxxyz_yyyyy[k] * ab_y + g_0_x_xxxxyz_yyyyyy[k];

                g_0_x_xxxxyyz_yyyyz[k] = -g_0_x_xxxxyz_yyyyz[k] * ab_y + g_0_x_xxxxyz_yyyyyz[k];

                g_0_x_xxxxyyz_yyyzz[k] = -g_0_x_xxxxyz_yyyzz[k] * ab_y + g_0_x_xxxxyz_yyyyzz[k];

                g_0_x_xxxxyyz_yyzzz[k] = -g_0_x_xxxxyz_yyzzz[k] * ab_y + g_0_x_xxxxyz_yyyzzz[k];

                g_0_x_xxxxyyz_yzzzz[k] = -g_0_x_xxxxyz_yzzzz[k] * ab_y + g_0_x_xxxxyz_yyzzzz[k];

                g_0_x_xxxxyyz_zzzzz[k] = -g_0_x_xxxxyz_zzzzz[k] * ab_y + g_0_x_xxxxyz_yzzzzz[k];
            }

            /// Set up 168-189 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxyzz_xxxxx = cbuffer.data(kh_geom_01_off + 168 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxxxy = cbuffer.data(kh_geom_01_off + 169 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxxxz = cbuffer.data(kh_geom_01_off + 170 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxxyy = cbuffer.data(kh_geom_01_off + 171 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxxyz = cbuffer.data(kh_geom_01_off + 172 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxxzz = cbuffer.data(kh_geom_01_off + 173 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxyyy = cbuffer.data(kh_geom_01_off + 174 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxyyz = cbuffer.data(kh_geom_01_off + 175 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxyzz = cbuffer.data(kh_geom_01_off + 176 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xxzzz = cbuffer.data(kh_geom_01_off + 177 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xyyyy = cbuffer.data(kh_geom_01_off + 178 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xyyyz = cbuffer.data(kh_geom_01_off + 179 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xyyzz = cbuffer.data(kh_geom_01_off + 180 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xyzzz = cbuffer.data(kh_geom_01_off + 181 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_xzzzz = cbuffer.data(kh_geom_01_off + 182 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_yyyyy = cbuffer.data(kh_geom_01_off + 183 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_yyyyz = cbuffer.data(kh_geom_01_off + 184 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_yyyzz = cbuffer.data(kh_geom_01_off + 185 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_yyzzz = cbuffer.data(kh_geom_01_off + 186 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_yzzzz = cbuffer.data(kh_geom_01_off + 187 * ccomps * dcomps);

            auto g_0_x_xxxxyzz_zzzzz = cbuffer.data(kh_geom_01_off + 188 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxyzz_xxxxx, g_0_x_xxxxyzz_xxxxy, g_0_x_xxxxyzz_xxxxz, g_0_x_xxxxyzz_xxxyy, g_0_x_xxxxyzz_xxxyz, g_0_x_xxxxyzz_xxxzz, g_0_x_xxxxyzz_xxyyy, g_0_x_xxxxyzz_xxyyz, g_0_x_xxxxyzz_xxyzz, g_0_x_xxxxyzz_xxzzz, g_0_x_xxxxyzz_xyyyy, g_0_x_xxxxyzz_xyyyz, g_0_x_xxxxyzz_xyyzz, g_0_x_xxxxyzz_xyzzz, g_0_x_xxxxyzz_xzzzz, g_0_x_xxxxyzz_yyyyy, g_0_x_xxxxyzz_yyyyz, g_0_x_xxxxyzz_yyyzz, g_0_x_xxxxyzz_yyzzz, g_0_x_xxxxyzz_yzzzz, g_0_x_xxxxyzz_zzzzz, g_0_x_xxxxzz_xxxxx, g_0_x_xxxxzz_xxxxxy, g_0_x_xxxxzz_xxxxy, g_0_x_xxxxzz_xxxxyy, g_0_x_xxxxzz_xxxxyz, g_0_x_xxxxzz_xxxxz, g_0_x_xxxxzz_xxxyy, g_0_x_xxxxzz_xxxyyy, g_0_x_xxxxzz_xxxyyz, g_0_x_xxxxzz_xxxyz, g_0_x_xxxxzz_xxxyzz, g_0_x_xxxxzz_xxxzz, g_0_x_xxxxzz_xxyyy, g_0_x_xxxxzz_xxyyyy, g_0_x_xxxxzz_xxyyyz, g_0_x_xxxxzz_xxyyz, g_0_x_xxxxzz_xxyyzz, g_0_x_xxxxzz_xxyzz, g_0_x_xxxxzz_xxyzzz, g_0_x_xxxxzz_xxzzz, g_0_x_xxxxzz_xyyyy, g_0_x_xxxxzz_xyyyyy, g_0_x_xxxxzz_xyyyyz, g_0_x_xxxxzz_xyyyz, g_0_x_xxxxzz_xyyyzz, g_0_x_xxxxzz_xyyzz, g_0_x_xxxxzz_xyyzzz, g_0_x_xxxxzz_xyzzz, g_0_x_xxxxzz_xyzzzz, g_0_x_xxxxzz_xzzzz, g_0_x_xxxxzz_yyyyy, g_0_x_xxxxzz_yyyyyy, g_0_x_xxxxzz_yyyyyz, g_0_x_xxxxzz_yyyyz, g_0_x_xxxxzz_yyyyzz, g_0_x_xxxxzz_yyyzz, g_0_x_xxxxzz_yyyzzz, g_0_x_xxxxzz_yyzzz, g_0_x_xxxxzz_yyzzzz, g_0_x_xxxxzz_yzzzz, g_0_x_xxxxzz_yzzzzz, g_0_x_xxxxzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxyzz_xxxxx[k] = -g_0_x_xxxxzz_xxxxx[k] * ab_y + g_0_x_xxxxzz_xxxxxy[k];

                g_0_x_xxxxyzz_xxxxy[k] = -g_0_x_xxxxzz_xxxxy[k] * ab_y + g_0_x_xxxxzz_xxxxyy[k];

                g_0_x_xxxxyzz_xxxxz[k] = -g_0_x_xxxxzz_xxxxz[k] * ab_y + g_0_x_xxxxzz_xxxxyz[k];

                g_0_x_xxxxyzz_xxxyy[k] = -g_0_x_xxxxzz_xxxyy[k] * ab_y + g_0_x_xxxxzz_xxxyyy[k];

                g_0_x_xxxxyzz_xxxyz[k] = -g_0_x_xxxxzz_xxxyz[k] * ab_y + g_0_x_xxxxzz_xxxyyz[k];

                g_0_x_xxxxyzz_xxxzz[k] = -g_0_x_xxxxzz_xxxzz[k] * ab_y + g_0_x_xxxxzz_xxxyzz[k];

                g_0_x_xxxxyzz_xxyyy[k] = -g_0_x_xxxxzz_xxyyy[k] * ab_y + g_0_x_xxxxzz_xxyyyy[k];

                g_0_x_xxxxyzz_xxyyz[k] = -g_0_x_xxxxzz_xxyyz[k] * ab_y + g_0_x_xxxxzz_xxyyyz[k];

                g_0_x_xxxxyzz_xxyzz[k] = -g_0_x_xxxxzz_xxyzz[k] * ab_y + g_0_x_xxxxzz_xxyyzz[k];

                g_0_x_xxxxyzz_xxzzz[k] = -g_0_x_xxxxzz_xxzzz[k] * ab_y + g_0_x_xxxxzz_xxyzzz[k];

                g_0_x_xxxxyzz_xyyyy[k] = -g_0_x_xxxxzz_xyyyy[k] * ab_y + g_0_x_xxxxzz_xyyyyy[k];

                g_0_x_xxxxyzz_xyyyz[k] = -g_0_x_xxxxzz_xyyyz[k] * ab_y + g_0_x_xxxxzz_xyyyyz[k];

                g_0_x_xxxxyzz_xyyzz[k] = -g_0_x_xxxxzz_xyyzz[k] * ab_y + g_0_x_xxxxzz_xyyyzz[k];

                g_0_x_xxxxyzz_xyzzz[k] = -g_0_x_xxxxzz_xyzzz[k] * ab_y + g_0_x_xxxxzz_xyyzzz[k];

                g_0_x_xxxxyzz_xzzzz[k] = -g_0_x_xxxxzz_xzzzz[k] * ab_y + g_0_x_xxxxzz_xyzzzz[k];

                g_0_x_xxxxyzz_yyyyy[k] = -g_0_x_xxxxzz_yyyyy[k] * ab_y + g_0_x_xxxxzz_yyyyyy[k];

                g_0_x_xxxxyzz_yyyyz[k] = -g_0_x_xxxxzz_yyyyz[k] * ab_y + g_0_x_xxxxzz_yyyyyz[k];

                g_0_x_xxxxyzz_yyyzz[k] = -g_0_x_xxxxzz_yyyzz[k] * ab_y + g_0_x_xxxxzz_yyyyzz[k];

                g_0_x_xxxxyzz_yyzzz[k] = -g_0_x_xxxxzz_yyzzz[k] * ab_y + g_0_x_xxxxzz_yyyzzz[k];

                g_0_x_xxxxyzz_yzzzz[k] = -g_0_x_xxxxzz_yzzzz[k] * ab_y + g_0_x_xxxxzz_yyzzzz[k];

                g_0_x_xxxxyzz_zzzzz[k] = -g_0_x_xxxxzz_zzzzz[k] * ab_y + g_0_x_xxxxzz_yzzzzz[k];
            }

            /// Set up 189-210 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxxzzz_xxxxx = cbuffer.data(kh_geom_01_off + 189 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxxxy = cbuffer.data(kh_geom_01_off + 190 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxxxz = cbuffer.data(kh_geom_01_off + 191 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxxyy = cbuffer.data(kh_geom_01_off + 192 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxxyz = cbuffer.data(kh_geom_01_off + 193 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxxzz = cbuffer.data(kh_geom_01_off + 194 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxyyy = cbuffer.data(kh_geom_01_off + 195 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxyyz = cbuffer.data(kh_geom_01_off + 196 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxyzz = cbuffer.data(kh_geom_01_off + 197 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xxzzz = cbuffer.data(kh_geom_01_off + 198 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xyyyy = cbuffer.data(kh_geom_01_off + 199 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xyyyz = cbuffer.data(kh_geom_01_off + 200 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xyyzz = cbuffer.data(kh_geom_01_off + 201 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xyzzz = cbuffer.data(kh_geom_01_off + 202 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_xzzzz = cbuffer.data(kh_geom_01_off + 203 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_yyyyy = cbuffer.data(kh_geom_01_off + 204 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_yyyyz = cbuffer.data(kh_geom_01_off + 205 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_yyyzz = cbuffer.data(kh_geom_01_off + 206 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_yyzzz = cbuffer.data(kh_geom_01_off + 207 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_yzzzz = cbuffer.data(kh_geom_01_off + 208 * ccomps * dcomps);

            auto g_0_x_xxxxzzz_zzzzz = cbuffer.data(kh_geom_01_off + 209 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxxzz_xxxxx, g_0_x_xxxxzz_xxxxxz, g_0_x_xxxxzz_xxxxy, g_0_x_xxxxzz_xxxxyz, g_0_x_xxxxzz_xxxxz, g_0_x_xxxxzz_xxxxzz, g_0_x_xxxxzz_xxxyy, g_0_x_xxxxzz_xxxyyz, g_0_x_xxxxzz_xxxyz, g_0_x_xxxxzz_xxxyzz, g_0_x_xxxxzz_xxxzz, g_0_x_xxxxzz_xxxzzz, g_0_x_xxxxzz_xxyyy, g_0_x_xxxxzz_xxyyyz, g_0_x_xxxxzz_xxyyz, g_0_x_xxxxzz_xxyyzz, g_0_x_xxxxzz_xxyzz, g_0_x_xxxxzz_xxyzzz, g_0_x_xxxxzz_xxzzz, g_0_x_xxxxzz_xxzzzz, g_0_x_xxxxzz_xyyyy, g_0_x_xxxxzz_xyyyyz, g_0_x_xxxxzz_xyyyz, g_0_x_xxxxzz_xyyyzz, g_0_x_xxxxzz_xyyzz, g_0_x_xxxxzz_xyyzzz, g_0_x_xxxxzz_xyzzz, g_0_x_xxxxzz_xyzzzz, g_0_x_xxxxzz_xzzzz, g_0_x_xxxxzz_xzzzzz, g_0_x_xxxxzz_yyyyy, g_0_x_xxxxzz_yyyyyz, g_0_x_xxxxzz_yyyyz, g_0_x_xxxxzz_yyyyzz, g_0_x_xxxxzz_yyyzz, g_0_x_xxxxzz_yyyzzz, g_0_x_xxxxzz_yyzzz, g_0_x_xxxxzz_yyzzzz, g_0_x_xxxxzz_yzzzz, g_0_x_xxxxzz_yzzzzz, g_0_x_xxxxzz_zzzzz, g_0_x_xxxxzz_zzzzzz, g_0_x_xxxxzzz_xxxxx, g_0_x_xxxxzzz_xxxxy, g_0_x_xxxxzzz_xxxxz, g_0_x_xxxxzzz_xxxyy, g_0_x_xxxxzzz_xxxyz, g_0_x_xxxxzzz_xxxzz, g_0_x_xxxxzzz_xxyyy, g_0_x_xxxxzzz_xxyyz, g_0_x_xxxxzzz_xxyzz, g_0_x_xxxxzzz_xxzzz, g_0_x_xxxxzzz_xyyyy, g_0_x_xxxxzzz_xyyyz, g_0_x_xxxxzzz_xyyzz, g_0_x_xxxxzzz_xyzzz, g_0_x_xxxxzzz_xzzzz, g_0_x_xxxxzzz_yyyyy, g_0_x_xxxxzzz_yyyyz, g_0_x_xxxxzzz_yyyzz, g_0_x_xxxxzzz_yyzzz, g_0_x_xxxxzzz_yzzzz, g_0_x_xxxxzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxxzzz_xxxxx[k] = -g_0_x_xxxxzz_xxxxx[k] * ab_z + g_0_x_xxxxzz_xxxxxz[k];

                g_0_x_xxxxzzz_xxxxy[k] = -g_0_x_xxxxzz_xxxxy[k] * ab_z + g_0_x_xxxxzz_xxxxyz[k];

                g_0_x_xxxxzzz_xxxxz[k] = -g_0_x_xxxxzz_xxxxz[k] * ab_z + g_0_x_xxxxzz_xxxxzz[k];

                g_0_x_xxxxzzz_xxxyy[k] = -g_0_x_xxxxzz_xxxyy[k] * ab_z + g_0_x_xxxxzz_xxxyyz[k];

                g_0_x_xxxxzzz_xxxyz[k] = -g_0_x_xxxxzz_xxxyz[k] * ab_z + g_0_x_xxxxzz_xxxyzz[k];

                g_0_x_xxxxzzz_xxxzz[k] = -g_0_x_xxxxzz_xxxzz[k] * ab_z + g_0_x_xxxxzz_xxxzzz[k];

                g_0_x_xxxxzzz_xxyyy[k] = -g_0_x_xxxxzz_xxyyy[k] * ab_z + g_0_x_xxxxzz_xxyyyz[k];

                g_0_x_xxxxzzz_xxyyz[k] = -g_0_x_xxxxzz_xxyyz[k] * ab_z + g_0_x_xxxxzz_xxyyzz[k];

                g_0_x_xxxxzzz_xxyzz[k] = -g_0_x_xxxxzz_xxyzz[k] * ab_z + g_0_x_xxxxzz_xxyzzz[k];

                g_0_x_xxxxzzz_xxzzz[k] = -g_0_x_xxxxzz_xxzzz[k] * ab_z + g_0_x_xxxxzz_xxzzzz[k];

                g_0_x_xxxxzzz_xyyyy[k] = -g_0_x_xxxxzz_xyyyy[k] * ab_z + g_0_x_xxxxzz_xyyyyz[k];

                g_0_x_xxxxzzz_xyyyz[k] = -g_0_x_xxxxzz_xyyyz[k] * ab_z + g_0_x_xxxxzz_xyyyzz[k];

                g_0_x_xxxxzzz_xyyzz[k] = -g_0_x_xxxxzz_xyyzz[k] * ab_z + g_0_x_xxxxzz_xyyzzz[k];

                g_0_x_xxxxzzz_xyzzz[k] = -g_0_x_xxxxzz_xyzzz[k] * ab_z + g_0_x_xxxxzz_xyzzzz[k];

                g_0_x_xxxxzzz_xzzzz[k] = -g_0_x_xxxxzz_xzzzz[k] * ab_z + g_0_x_xxxxzz_xzzzzz[k];

                g_0_x_xxxxzzz_yyyyy[k] = -g_0_x_xxxxzz_yyyyy[k] * ab_z + g_0_x_xxxxzz_yyyyyz[k];

                g_0_x_xxxxzzz_yyyyz[k] = -g_0_x_xxxxzz_yyyyz[k] * ab_z + g_0_x_xxxxzz_yyyyzz[k];

                g_0_x_xxxxzzz_yyyzz[k] = -g_0_x_xxxxzz_yyyzz[k] * ab_z + g_0_x_xxxxzz_yyyzzz[k];

                g_0_x_xxxxzzz_yyzzz[k] = -g_0_x_xxxxzz_yyzzz[k] * ab_z + g_0_x_xxxxzz_yyzzzz[k];

                g_0_x_xxxxzzz_yzzzz[k] = -g_0_x_xxxxzz_yzzzz[k] * ab_z + g_0_x_xxxxzz_yzzzzz[k];

                g_0_x_xxxxzzz_zzzzz[k] = -g_0_x_xxxxzz_zzzzz[k] * ab_z + g_0_x_xxxxzz_zzzzzz[k];
            }

            /// Set up 210-231 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 210 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 211 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 212 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 213 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 214 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 215 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 216 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 217 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 218 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 219 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 220 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 221 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 222 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 223 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 224 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 225 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 226 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 227 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 228 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 229 * ccomps * dcomps);

            auto g_0_x_xxxyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 230 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxyyy_xxxxx, g_0_x_xxxyyy_xxxxxy, g_0_x_xxxyyy_xxxxy, g_0_x_xxxyyy_xxxxyy, g_0_x_xxxyyy_xxxxyz, g_0_x_xxxyyy_xxxxz, g_0_x_xxxyyy_xxxyy, g_0_x_xxxyyy_xxxyyy, g_0_x_xxxyyy_xxxyyz, g_0_x_xxxyyy_xxxyz, g_0_x_xxxyyy_xxxyzz, g_0_x_xxxyyy_xxxzz, g_0_x_xxxyyy_xxyyy, g_0_x_xxxyyy_xxyyyy, g_0_x_xxxyyy_xxyyyz, g_0_x_xxxyyy_xxyyz, g_0_x_xxxyyy_xxyyzz, g_0_x_xxxyyy_xxyzz, g_0_x_xxxyyy_xxyzzz, g_0_x_xxxyyy_xxzzz, g_0_x_xxxyyy_xyyyy, g_0_x_xxxyyy_xyyyyy, g_0_x_xxxyyy_xyyyyz, g_0_x_xxxyyy_xyyyz, g_0_x_xxxyyy_xyyyzz, g_0_x_xxxyyy_xyyzz, g_0_x_xxxyyy_xyyzzz, g_0_x_xxxyyy_xyzzz, g_0_x_xxxyyy_xyzzzz, g_0_x_xxxyyy_xzzzz, g_0_x_xxxyyy_yyyyy, g_0_x_xxxyyy_yyyyyy, g_0_x_xxxyyy_yyyyyz, g_0_x_xxxyyy_yyyyz, g_0_x_xxxyyy_yyyyzz, g_0_x_xxxyyy_yyyzz, g_0_x_xxxyyy_yyyzzz, g_0_x_xxxyyy_yyzzz, g_0_x_xxxyyy_yyzzzz, g_0_x_xxxyyy_yzzzz, g_0_x_xxxyyy_yzzzzz, g_0_x_xxxyyy_zzzzz, g_0_x_xxxyyyy_xxxxx, g_0_x_xxxyyyy_xxxxy, g_0_x_xxxyyyy_xxxxz, g_0_x_xxxyyyy_xxxyy, g_0_x_xxxyyyy_xxxyz, g_0_x_xxxyyyy_xxxzz, g_0_x_xxxyyyy_xxyyy, g_0_x_xxxyyyy_xxyyz, g_0_x_xxxyyyy_xxyzz, g_0_x_xxxyyyy_xxzzz, g_0_x_xxxyyyy_xyyyy, g_0_x_xxxyyyy_xyyyz, g_0_x_xxxyyyy_xyyzz, g_0_x_xxxyyyy_xyzzz, g_0_x_xxxyyyy_xzzzz, g_0_x_xxxyyyy_yyyyy, g_0_x_xxxyyyy_yyyyz, g_0_x_xxxyyyy_yyyzz, g_0_x_xxxyyyy_yyzzz, g_0_x_xxxyyyy_yzzzz, g_0_x_xxxyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxyyyy_xxxxx[k] = -g_0_x_xxxyyy_xxxxx[k] * ab_y + g_0_x_xxxyyy_xxxxxy[k];

                g_0_x_xxxyyyy_xxxxy[k] = -g_0_x_xxxyyy_xxxxy[k] * ab_y + g_0_x_xxxyyy_xxxxyy[k];

                g_0_x_xxxyyyy_xxxxz[k] = -g_0_x_xxxyyy_xxxxz[k] * ab_y + g_0_x_xxxyyy_xxxxyz[k];

                g_0_x_xxxyyyy_xxxyy[k] = -g_0_x_xxxyyy_xxxyy[k] * ab_y + g_0_x_xxxyyy_xxxyyy[k];

                g_0_x_xxxyyyy_xxxyz[k] = -g_0_x_xxxyyy_xxxyz[k] * ab_y + g_0_x_xxxyyy_xxxyyz[k];

                g_0_x_xxxyyyy_xxxzz[k] = -g_0_x_xxxyyy_xxxzz[k] * ab_y + g_0_x_xxxyyy_xxxyzz[k];

                g_0_x_xxxyyyy_xxyyy[k] = -g_0_x_xxxyyy_xxyyy[k] * ab_y + g_0_x_xxxyyy_xxyyyy[k];

                g_0_x_xxxyyyy_xxyyz[k] = -g_0_x_xxxyyy_xxyyz[k] * ab_y + g_0_x_xxxyyy_xxyyyz[k];

                g_0_x_xxxyyyy_xxyzz[k] = -g_0_x_xxxyyy_xxyzz[k] * ab_y + g_0_x_xxxyyy_xxyyzz[k];

                g_0_x_xxxyyyy_xxzzz[k] = -g_0_x_xxxyyy_xxzzz[k] * ab_y + g_0_x_xxxyyy_xxyzzz[k];

                g_0_x_xxxyyyy_xyyyy[k] = -g_0_x_xxxyyy_xyyyy[k] * ab_y + g_0_x_xxxyyy_xyyyyy[k];

                g_0_x_xxxyyyy_xyyyz[k] = -g_0_x_xxxyyy_xyyyz[k] * ab_y + g_0_x_xxxyyy_xyyyyz[k];

                g_0_x_xxxyyyy_xyyzz[k] = -g_0_x_xxxyyy_xyyzz[k] * ab_y + g_0_x_xxxyyy_xyyyzz[k];

                g_0_x_xxxyyyy_xyzzz[k] = -g_0_x_xxxyyy_xyzzz[k] * ab_y + g_0_x_xxxyyy_xyyzzz[k];

                g_0_x_xxxyyyy_xzzzz[k] = -g_0_x_xxxyyy_xzzzz[k] * ab_y + g_0_x_xxxyyy_xyzzzz[k];

                g_0_x_xxxyyyy_yyyyy[k] = -g_0_x_xxxyyy_yyyyy[k] * ab_y + g_0_x_xxxyyy_yyyyyy[k];

                g_0_x_xxxyyyy_yyyyz[k] = -g_0_x_xxxyyy_yyyyz[k] * ab_y + g_0_x_xxxyyy_yyyyyz[k];

                g_0_x_xxxyyyy_yyyzz[k] = -g_0_x_xxxyyy_yyyzz[k] * ab_y + g_0_x_xxxyyy_yyyyzz[k];

                g_0_x_xxxyyyy_yyzzz[k] = -g_0_x_xxxyyy_yyzzz[k] * ab_y + g_0_x_xxxyyy_yyyzzz[k];

                g_0_x_xxxyyyy_yzzzz[k] = -g_0_x_xxxyyy_yzzzz[k] * ab_y + g_0_x_xxxyyy_yyzzzz[k];

                g_0_x_xxxyyyy_zzzzz[k] = -g_0_x_xxxyyy_zzzzz[k] * ab_y + g_0_x_xxxyyy_yzzzzz[k];
            }

            /// Set up 231-252 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 231 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 232 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 233 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 234 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 235 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 236 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 237 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 238 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 239 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 240 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 241 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 242 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 243 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 244 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 245 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 246 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 247 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 248 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 249 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 250 * ccomps * dcomps);

            auto g_0_x_xxxyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 251 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxyyyz_xxxxx, g_0_x_xxxyyyz_xxxxy, g_0_x_xxxyyyz_xxxxz, g_0_x_xxxyyyz_xxxyy, g_0_x_xxxyyyz_xxxyz, g_0_x_xxxyyyz_xxxzz, g_0_x_xxxyyyz_xxyyy, g_0_x_xxxyyyz_xxyyz, g_0_x_xxxyyyz_xxyzz, g_0_x_xxxyyyz_xxzzz, g_0_x_xxxyyyz_xyyyy, g_0_x_xxxyyyz_xyyyz, g_0_x_xxxyyyz_xyyzz, g_0_x_xxxyyyz_xyzzz, g_0_x_xxxyyyz_xzzzz, g_0_x_xxxyyyz_yyyyy, g_0_x_xxxyyyz_yyyyz, g_0_x_xxxyyyz_yyyzz, g_0_x_xxxyyyz_yyzzz, g_0_x_xxxyyyz_yzzzz, g_0_x_xxxyyyz_zzzzz, g_0_x_xxxyyz_xxxxx, g_0_x_xxxyyz_xxxxxy, g_0_x_xxxyyz_xxxxy, g_0_x_xxxyyz_xxxxyy, g_0_x_xxxyyz_xxxxyz, g_0_x_xxxyyz_xxxxz, g_0_x_xxxyyz_xxxyy, g_0_x_xxxyyz_xxxyyy, g_0_x_xxxyyz_xxxyyz, g_0_x_xxxyyz_xxxyz, g_0_x_xxxyyz_xxxyzz, g_0_x_xxxyyz_xxxzz, g_0_x_xxxyyz_xxyyy, g_0_x_xxxyyz_xxyyyy, g_0_x_xxxyyz_xxyyyz, g_0_x_xxxyyz_xxyyz, g_0_x_xxxyyz_xxyyzz, g_0_x_xxxyyz_xxyzz, g_0_x_xxxyyz_xxyzzz, g_0_x_xxxyyz_xxzzz, g_0_x_xxxyyz_xyyyy, g_0_x_xxxyyz_xyyyyy, g_0_x_xxxyyz_xyyyyz, g_0_x_xxxyyz_xyyyz, g_0_x_xxxyyz_xyyyzz, g_0_x_xxxyyz_xyyzz, g_0_x_xxxyyz_xyyzzz, g_0_x_xxxyyz_xyzzz, g_0_x_xxxyyz_xyzzzz, g_0_x_xxxyyz_xzzzz, g_0_x_xxxyyz_yyyyy, g_0_x_xxxyyz_yyyyyy, g_0_x_xxxyyz_yyyyyz, g_0_x_xxxyyz_yyyyz, g_0_x_xxxyyz_yyyyzz, g_0_x_xxxyyz_yyyzz, g_0_x_xxxyyz_yyyzzz, g_0_x_xxxyyz_yyzzz, g_0_x_xxxyyz_yyzzzz, g_0_x_xxxyyz_yzzzz, g_0_x_xxxyyz_yzzzzz, g_0_x_xxxyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxyyyz_xxxxx[k] = -g_0_x_xxxyyz_xxxxx[k] * ab_y + g_0_x_xxxyyz_xxxxxy[k];

                g_0_x_xxxyyyz_xxxxy[k] = -g_0_x_xxxyyz_xxxxy[k] * ab_y + g_0_x_xxxyyz_xxxxyy[k];

                g_0_x_xxxyyyz_xxxxz[k] = -g_0_x_xxxyyz_xxxxz[k] * ab_y + g_0_x_xxxyyz_xxxxyz[k];

                g_0_x_xxxyyyz_xxxyy[k] = -g_0_x_xxxyyz_xxxyy[k] * ab_y + g_0_x_xxxyyz_xxxyyy[k];

                g_0_x_xxxyyyz_xxxyz[k] = -g_0_x_xxxyyz_xxxyz[k] * ab_y + g_0_x_xxxyyz_xxxyyz[k];

                g_0_x_xxxyyyz_xxxzz[k] = -g_0_x_xxxyyz_xxxzz[k] * ab_y + g_0_x_xxxyyz_xxxyzz[k];

                g_0_x_xxxyyyz_xxyyy[k] = -g_0_x_xxxyyz_xxyyy[k] * ab_y + g_0_x_xxxyyz_xxyyyy[k];

                g_0_x_xxxyyyz_xxyyz[k] = -g_0_x_xxxyyz_xxyyz[k] * ab_y + g_0_x_xxxyyz_xxyyyz[k];

                g_0_x_xxxyyyz_xxyzz[k] = -g_0_x_xxxyyz_xxyzz[k] * ab_y + g_0_x_xxxyyz_xxyyzz[k];

                g_0_x_xxxyyyz_xxzzz[k] = -g_0_x_xxxyyz_xxzzz[k] * ab_y + g_0_x_xxxyyz_xxyzzz[k];

                g_0_x_xxxyyyz_xyyyy[k] = -g_0_x_xxxyyz_xyyyy[k] * ab_y + g_0_x_xxxyyz_xyyyyy[k];

                g_0_x_xxxyyyz_xyyyz[k] = -g_0_x_xxxyyz_xyyyz[k] * ab_y + g_0_x_xxxyyz_xyyyyz[k];

                g_0_x_xxxyyyz_xyyzz[k] = -g_0_x_xxxyyz_xyyzz[k] * ab_y + g_0_x_xxxyyz_xyyyzz[k];

                g_0_x_xxxyyyz_xyzzz[k] = -g_0_x_xxxyyz_xyzzz[k] * ab_y + g_0_x_xxxyyz_xyyzzz[k];

                g_0_x_xxxyyyz_xzzzz[k] = -g_0_x_xxxyyz_xzzzz[k] * ab_y + g_0_x_xxxyyz_xyzzzz[k];

                g_0_x_xxxyyyz_yyyyy[k] = -g_0_x_xxxyyz_yyyyy[k] * ab_y + g_0_x_xxxyyz_yyyyyy[k];

                g_0_x_xxxyyyz_yyyyz[k] = -g_0_x_xxxyyz_yyyyz[k] * ab_y + g_0_x_xxxyyz_yyyyyz[k];

                g_0_x_xxxyyyz_yyyzz[k] = -g_0_x_xxxyyz_yyyzz[k] * ab_y + g_0_x_xxxyyz_yyyyzz[k];

                g_0_x_xxxyyyz_yyzzz[k] = -g_0_x_xxxyyz_yyzzz[k] * ab_y + g_0_x_xxxyyz_yyyzzz[k];

                g_0_x_xxxyyyz_yzzzz[k] = -g_0_x_xxxyyz_yzzzz[k] * ab_y + g_0_x_xxxyyz_yyzzzz[k];

                g_0_x_xxxyyyz_zzzzz[k] = -g_0_x_xxxyyz_zzzzz[k] * ab_y + g_0_x_xxxyyz_yzzzzz[k];
            }

            /// Set up 252-273 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 252 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 253 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 254 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 255 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 256 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 257 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 258 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 259 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 260 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 261 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 262 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 263 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 264 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 265 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 266 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 267 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 268 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 269 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 270 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 271 * ccomps * dcomps);

            auto g_0_x_xxxyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 272 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxyyzz_xxxxx, g_0_x_xxxyyzz_xxxxy, g_0_x_xxxyyzz_xxxxz, g_0_x_xxxyyzz_xxxyy, g_0_x_xxxyyzz_xxxyz, g_0_x_xxxyyzz_xxxzz, g_0_x_xxxyyzz_xxyyy, g_0_x_xxxyyzz_xxyyz, g_0_x_xxxyyzz_xxyzz, g_0_x_xxxyyzz_xxzzz, g_0_x_xxxyyzz_xyyyy, g_0_x_xxxyyzz_xyyyz, g_0_x_xxxyyzz_xyyzz, g_0_x_xxxyyzz_xyzzz, g_0_x_xxxyyzz_xzzzz, g_0_x_xxxyyzz_yyyyy, g_0_x_xxxyyzz_yyyyz, g_0_x_xxxyyzz_yyyzz, g_0_x_xxxyyzz_yyzzz, g_0_x_xxxyyzz_yzzzz, g_0_x_xxxyyzz_zzzzz, g_0_x_xxxyzz_xxxxx, g_0_x_xxxyzz_xxxxxy, g_0_x_xxxyzz_xxxxy, g_0_x_xxxyzz_xxxxyy, g_0_x_xxxyzz_xxxxyz, g_0_x_xxxyzz_xxxxz, g_0_x_xxxyzz_xxxyy, g_0_x_xxxyzz_xxxyyy, g_0_x_xxxyzz_xxxyyz, g_0_x_xxxyzz_xxxyz, g_0_x_xxxyzz_xxxyzz, g_0_x_xxxyzz_xxxzz, g_0_x_xxxyzz_xxyyy, g_0_x_xxxyzz_xxyyyy, g_0_x_xxxyzz_xxyyyz, g_0_x_xxxyzz_xxyyz, g_0_x_xxxyzz_xxyyzz, g_0_x_xxxyzz_xxyzz, g_0_x_xxxyzz_xxyzzz, g_0_x_xxxyzz_xxzzz, g_0_x_xxxyzz_xyyyy, g_0_x_xxxyzz_xyyyyy, g_0_x_xxxyzz_xyyyyz, g_0_x_xxxyzz_xyyyz, g_0_x_xxxyzz_xyyyzz, g_0_x_xxxyzz_xyyzz, g_0_x_xxxyzz_xyyzzz, g_0_x_xxxyzz_xyzzz, g_0_x_xxxyzz_xyzzzz, g_0_x_xxxyzz_xzzzz, g_0_x_xxxyzz_yyyyy, g_0_x_xxxyzz_yyyyyy, g_0_x_xxxyzz_yyyyyz, g_0_x_xxxyzz_yyyyz, g_0_x_xxxyzz_yyyyzz, g_0_x_xxxyzz_yyyzz, g_0_x_xxxyzz_yyyzzz, g_0_x_xxxyzz_yyzzz, g_0_x_xxxyzz_yyzzzz, g_0_x_xxxyzz_yzzzz, g_0_x_xxxyzz_yzzzzz, g_0_x_xxxyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxyyzz_xxxxx[k] = -g_0_x_xxxyzz_xxxxx[k] * ab_y + g_0_x_xxxyzz_xxxxxy[k];

                g_0_x_xxxyyzz_xxxxy[k] = -g_0_x_xxxyzz_xxxxy[k] * ab_y + g_0_x_xxxyzz_xxxxyy[k];

                g_0_x_xxxyyzz_xxxxz[k] = -g_0_x_xxxyzz_xxxxz[k] * ab_y + g_0_x_xxxyzz_xxxxyz[k];

                g_0_x_xxxyyzz_xxxyy[k] = -g_0_x_xxxyzz_xxxyy[k] * ab_y + g_0_x_xxxyzz_xxxyyy[k];

                g_0_x_xxxyyzz_xxxyz[k] = -g_0_x_xxxyzz_xxxyz[k] * ab_y + g_0_x_xxxyzz_xxxyyz[k];

                g_0_x_xxxyyzz_xxxzz[k] = -g_0_x_xxxyzz_xxxzz[k] * ab_y + g_0_x_xxxyzz_xxxyzz[k];

                g_0_x_xxxyyzz_xxyyy[k] = -g_0_x_xxxyzz_xxyyy[k] * ab_y + g_0_x_xxxyzz_xxyyyy[k];

                g_0_x_xxxyyzz_xxyyz[k] = -g_0_x_xxxyzz_xxyyz[k] * ab_y + g_0_x_xxxyzz_xxyyyz[k];

                g_0_x_xxxyyzz_xxyzz[k] = -g_0_x_xxxyzz_xxyzz[k] * ab_y + g_0_x_xxxyzz_xxyyzz[k];

                g_0_x_xxxyyzz_xxzzz[k] = -g_0_x_xxxyzz_xxzzz[k] * ab_y + g_0_x_xxxyzz_xxyzzz[k];

                g_0_x_xxxyyzz_xyyyy[k] = -g_0_x_xxxyzz_xyyyy[k] * ab_y + g_0_x_xxxyzz_xyyyyy[k];

                g_0_x_xxxyyzz_xyyyz[k] = -g_0_x_xxxyzz_xyyyz[k] * ab_y + g_0_x_xxxyzz_xyyyyz[k];

                g_0_x_xxxyyzz_xyyzz[k] = -g_0_x_xxxyzz_xyyzz[k] * ab_y + g_0_x_xxxyzz_xyyyzz[k];

                g_0_x_xxxyyzz_xyzzz[k] = -g_0_x_xxxyzz_xyzzz[k] * ab_y + g_0_x_xxxyzz_xyyzzz[k];

                g_0_x_xxxyyzz_xzzzz[k] = -g_0_x_xxxyzz_xzzzz[k] * ab_y + g_0_x_xxxyzz_xyzzzz[k];

                g_0_x_xxxyyzz_yyyyy[k] = -g_0_x_xxxyzz_yyyyy[k] * ab_y + g_0_x_xxxyzz_yyyyyy[k];

                g_0_x_xxxyyzz_yyyyz[k] = -g_0_x_xxxyzz_yyyyz[k] * ab_y + g_0_x_xxxyzz_yyyyyz[k];

                g_0_x_xxxyyzz_yyyzz[k] = -g_0_x_xxxyzz_yyyzz[k] * ab_y + g_0_x_xxxyzz_yyyyzz[k];

                g_0_x_xxxyyzz_yyzzz[k] = -g_0_x_xxxyzz_yyzzz[k] * ab_y + g_0_x_xxxyzz_yyyzzz[k];

                g_0_x_xxxyyzz_yzzzz[k] = -g_0_x_xxxyzz_yzzzz[k] * ab_y + g_0_x_xxxyzz_yyzzzz[k];

                g_0_x_xxxyyzz_zzzzz[k] = -g_0_x_xxxyzz_zzzzz[k] * ab_y + g_0_x_xxxyzz_yzzzzz[k];
            }

            /// Set up 273-294 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 273 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 274 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 275 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 276 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 277 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 278 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 279 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 280 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 281 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 282 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 283 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 284 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 285 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 286 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 287 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 288 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 289 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 290 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 291 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 292 * ccomps * dcomps);

            auto g_0_x_xxxyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 293 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxyzzz_xxxxx, g_0_x_xxxyzzz_xxxxy, g_0_x_xxxyzzz_xxxxz, g_0_x_xxxyzzz_xxxyy, g_0_x_xxxyzzz_xxxyz, g_0_x_xxxyzzz_xxxzz, g_0_x_xxxyzzz_xxyyy, g_0_x_xxxyzzz_xxyyz, g_0_x_xxxyzzz_xxyzz, g_0_x_xxxyzzz_xxzzz, g_0_x_xxxyzzz_xyyyy, g_0_x_xxxyzzz_xyyyz, g_0_x_xxxyzzz_xyyzz, g_0_x_xxxyzzz_xyzzz, g_0_x_xxxyzzz_xzzzz, g_0_x_xxxyzzz_yyyyy, g_0_x_xxxyzzz_yyyyz, g_0_x_xxxyzzz_yyyzz, g_0_x_xxxyzzz_yyzzz, g_0_x_xxxyzzz_yzzzz, g_0_x_xxxyzzz_zzzzz, g_0_x_xxxzzz_xxxxx, g_0_x_xxxzzz_xxxxxy, g_0_x_xxxzzz_xxxxy, g_0_x_xxxzzz_xxxxyy, g_0_x_xxxzzz_xxxxyz, g_0_x_xxxzzz_xxxxz, g_0_x_xxxzzz_xxxyy, g_0_x_xxxzzz_xxxyyy, g_0_x_xxxzzz_xxxyyz, g_0_x_xxxzzz_xxxyz, g_0_x_xxxzzz_xxxyzz, g_0_x_xxxzzz_xxxzz, g_0_x_xxxzzz_xxyyy, g_0_x_xxxzzz_xxyyyy, g_0_x_xxxzzz_xxyyyz, g_0_x_xxxzzz_xxyyz, g_0_x_xxxzzz_xxyyzz, g_0_x_xxxzzz_xxyzz, g_0_x_xxxzzz_xxyzzz, g_0_x_xxxzzz_xxzzz, g_0_x_xxxzzz_xyyyy, g_0_x_xxxzzz_xyyyyy, g_0_x_xxxzzz_xyyyyz, g_0_x_xxxzzz_xyyyz, g_0_x_xxxzzz_xyyyzz, g_0_x_xxxzzz_xyyzz, g_0_x_xxxzzz_xyyzzz, g_0_x_xxxzzz_xyzzz, g_0_x_xxxzzz_xyzzzz, g_0_x_xxxzzz_xzzzz, g_0_x_xxxzzz_yyyyy, g_0_x_xxxzzz_yyyyyy, g_0_x_xxxzzz_yyyyyz, g_0_x_xxxzzz_yyyyz, g_0_x_xxxzzz_yyyyzz, g_0_x_xxxzzz_yyyzz, g_0_x_xxxzzz_yyyzzz, g_0_x_xxxzzz_yyzzz, g_0_x_xxxzzz_yyzzzz, g_0_x_xxxzzz_yzzzz, g_0_x_xxxzzz_yzzzzz, g_0_x_xxxzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxyzzz_xxxxx[k] = -g_0_x_xxxzzz_xxxxx[k] * ab_y + g_0_x_xxxzzz_xxxxxy[k];

                g_0_x_xxxyzzz_xxxxy[k] = -g_0_x_xxxzzz_xxxxy[k] * ab_y + g_0_x_xxxzzz_xxxxyy[k];

                g_0_x_xxxyzzz_xxxxz[k] = -g_0_x_xxxzzz_xxxxz[k] * ab_y + g_0_x_xxxzzz_xxxxyz[k];

                g_0_x_xxxyzzz_xxxyy[k] = -g_0_x_xxxzzz_xxxyy[k] * ab_y + g_0_x_xxxzzz_xxxyyy[k];

                g_0_x_xxxyzzz_xxxyz[k] = -g_0_x_xxxzzz_xxxyz[k] * ab_y + g_0_x_xxxzzz_xxxyyz[k];

                g_0_x_xxxyzzz_xxxzz[k] = -g_0_x_xxxzzz_xxxzz[k] * ab_y + g_0_x_xxxzzz_xxxyzz[k];

                g_0_x_xxxyzzz_xxyyy[k] = -g_0_x_xxxzzz_xxyyy[k] * ab_y + g_0_x_xxxzzz_xxyyyy[k];

                g_0_x_xxxyzzz_xxyyz[k] = -g_0_x_xxxzzz_xxyyz[k] * ab_y + g_0_x_xxxzzz_xxyyyz[k];

                g_0_x_xxxyzzz_xxyzz[k] = -g_0_x_xxxzzz_xxyzz[k] * ab_y + g_0_x_xxxzzz_xxyyzz[k];

                g_0_x_xxxyzzz_xxzzz[k] = -g_0_x_xxxzzz_xxzzz[k] * ab_y + g_0_x_xxxzzz_xxyzzz[k];

                g_0_x_xxxyzzz_xyyyy[k] = -g_0_x_xxxzzz_xyyyy[k] * ab_y + g_0_x_xxxzzz_xyyyyy[k];

                g_0_x_xxxyzzz_xyyyz[k] = -g_0_x_xxxzzz_xyyyz[k] * ab_y + g_0_x_xxxzzz_xyyyyz[k];

                g_0_x_xxxyzzz_xyyzz[k] = -g_0_x_xxxzzz_xyyzz[k] * ab_y + g_0_x_xxxzzz_xyyyzz[k];

                g_0_x_xxxyzzz_xyzzz[k] = -g_0_x_xxxzzz_xyzzz[k] * ab_y + g_0_x_xxxzzz_xyyzzz[k];

                g_0_x_xxxyzzz_xzzzz[k] = -g_0_x_xxxzzz_xzzzz[k] * ab_y + g_0_x_xxxzzz_xyzzzz[k];

                g_0_x_xxxyzzz_yyyyy[k] = -g_0_x_xxxzzz_yyyyy[k] * ab_y + g_0_x_xxxzzz_yyyyyy[k];

                g_0_x_xxxyzzz_yyyyz[k] = -g_0_x_xxxzzz_yyyyz[k] * ab_y + g_0_x_xxxzzz_yyyyyz[k];

                g_0_x_xxxyzzz_yyyzz[k] = -g_0_x_xxxzzz_yyyzz[k] * ab_y + g_0_x_xxxzzz_yyyyzz[k];

                g_0_x_xxxyzzz_yyzzz[k] = -g_0_x_xxxzzz_yyzzz[k] * ab_y + g_0_x_xxxzzz_yyyzzz[k];

                g_0_x_xxxyzzz_yzzzz[k] = -g_0_x_xxxzzz_yzzzz[k] * ab_y + g_0_x_xxxzzz_yyzzzz[k];

                g_0_x_xxxyzzz_zzzzz[k] = -g_0_x_xxxzzz_zzzzz[k] * ab_y + g_0_x_xxxzzz_yzzzzz[k];
            }

            /// Set up 294-315 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxxzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 294 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 295 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 296 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 297 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 298 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 299 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 300 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 301 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 302 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 303 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 304 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 305 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 306 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 307 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 308 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 309 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 310 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 311 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 312 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 313 * ccomps * dcomps);

            auto g_0_x_xxxzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 314 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxxzzz_xxxxx, g_0_x_xxxzzz_xxxxxz, g_0_x_xxxzzz_xxxxy, g_0_x_xxxzzz_xxxxyz, g_0_x_xxxzzz_xxxxz, g_0_x_xxxzzz_xxxxzz, g_0_x_xxxzzz_xxxyy, g_0_x_xxxzzz_xxxyyz, g_0_x_xxxzzz_xxxyz, g_0_x_xxxzzz_xxxyzz, g_0_x_xxxzzz_xxxzz, g_0_x_xxxzzz_xxxzzz, g_0_x_xxxzzz_xxyyy, g_0_x_xxxzzz_xxyyyz, g_0_x_xxxzzz_xxyyz, g_0_x_xxxzzz_xxyyzz, g_0_x_xxxzzz_xxyzz, g_0_x_xxxzzz_xxyzzz, g_0_x_xxxzzz_xxzzz, g_0_x_xxxzzz_xxzzzz, g_0_x_xxxzzz_xyyyy, g_0_x_xxxzzz_xyyyyz, g_0_x_xxxzzz_xyyyz, g_0_x_xxxzzz_xyyyzz, g_0_x_xxxzzz_xyyzz, g_0_x_xxxzzz_xyyzzz, g_0_x_xxxzzz_xyzzz, g_0_x_xxxzzz_xyzzzz, g_0_x_xxxzzz_xzzzz, g_0_x_xxxzzz_xzzzzz, g_0_x_xxxzzz_yyyyy, g_0_x_xxxzzz_yyyyyz, g_0_x_xxxzzz_yyyyz, g_0_x_xxxzzz_yyyyzz, g_0_x_xxxzzz_yyyzz, g_0_x_xxxzzz_yyyzzz, g_0_x_xxxzzz_yyzzz, g_0_x_xxxzzz_yyzzzz, g_0_x_xxxzzz_yzzzz, g_0_x_xxxzzz_yzzzzz, g_0_x_xxxzzz_zzzzz, g_0_x_xxxzzz_zzzzzz, g_0_x_xxxzzzz_xxxxx, g_0_x_xxxzzzz_xxxxy, g_0_x_xxxzzzz_xxxxz, g_0_x_xxxzzzz_xxxyy, g_0_x_xxxzzzz_xxxyz, g_0_x_xxxzzzz_xxxzz, g_0_x_xxxzzzz_xxyyy, g_0_x_xxxzzzz_xxyyz, g_0_x_xxxzzzz_xxyzz, g_0_x_xxxzzzz_xxzzz, g_0_x_xxxzzzz_xyyyy, g_0_x_xxxzzzz_xyyyz, g_0_x_xxxzzzz_xyyzz, g_0_x_xxxzzzz_xyzzz, g_0_x_xxxzzzz_xzzzz, g_0_x_xxxzzzz_yyyyy, g_0_x_xxxzzzz_yyyyz, g_0_x_xxxzzzz_yyyzz, g_0_x_xxxzzzz_yyzzz, g_0_x_xxxzzzz_yzzzz, g_0_x_xxxzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxxzzzz_xxxxx[k] = -g_0_x_xxxzzz_xxxxx[k] * ab_z + g_0_x_xxxzzz_xxxxxz[k];

                g_0_x_xxxzzzz_xxxxy[k] = -g_0_x_xxxzzz_xxxxy[k] * ab_z + g_0_x_xxxzzz_xxxxyz[k];

                g_0_x_xxxzzzz_xxxxz[k] = -g_0_x_xxxzzz_xxxxz[k] * ab_z + g_0_x_xxxzzz_xxxxzz[k];

                g_0_x_xxxzzzz_xxxyy[k] = -g_0_x_xxxzzz_xxxyy[k] * ab_z + g_0_x_xxxzzz_xxxyyz[k];

                g_0_x_xxxzzzz_xxxyz[k] = -g_0_x_xxxzzz_xxxyz[k] * ab_z + g_0_x_xxxzzz_xxxyzz[k];

                g_0_x_xxxzzzz_xxxzz[k] = -g_0_x_xxxzzz_xxxzz[k] * ab_z + g_0_x_xxxzzz_xxxzzz[k];

                g_0_x_xxxzzzz_xxyyy[k] = -g_0_x_xxxzzz_xxyyy[k] * ab_z + g_0_x_xxxzzz_xxyyyz[k];

                g_0_x_xxxzzzz_xxyyz[k] = -g_0_x_xxxzzz_xxyyz[k] * ab_z + g_0_x_xxxzzz_xxyyzz[k];

                g_0_x_xxxzzzz_xxyzz[k] = -g_0_x_xxxzzz_xxyzz[k] * ab_z + g_0_x_xxxzzz_xxyzzz[k];

                g_0_x_xxxzzzz_xxzzz[k] = -g_0_x_xxxzzz_xxzzz[k] * ab_z + g_0_x_xxxzzz_xxzzzz[k];

                g_0_x_xxxzzzz_xyyyy[k] = -g_0_x_xxxzzz_xyyyy[k] * ab_z + g_0_x_xxxzzz_xyyyyz[k];

                g_0_x_xxxzzzz_xyyyz[k] = -g_0_x_xxxzzz_xyyyz[k] * ab_z + g_0_x_xxxzzz_xyyyzz[k];

                g_0_x_xxxzzzz_xyyzz[k] = -g_0_x_xxxzzz_xyyzz[k] * ab_z + g_0_x_xxxzzz_xyyzzz[k];

                g_0_x_xxxzzzz_xyzzz[k] = -g_0_x_xxxzzz_xyzzz[k] * ab_z + g_0_x_xxxzzz_xyzzzz[k];

                g_0_x_xxxzzzz_xzzzz[k] = -g_0_x_xxxzzz_xzzzz[k] * ab_z + g_0_x_xxxzzz_xzzzzz[k];

                g_0_x_xxxzzzz_yyyyy[k] = -g_0_x_xxxzzz_yyyyy[k] * ab_z + g_0_x_xxxzzz_yyyyyz[k];

                g_0_x_xxxzzzz_yyyyz[k] = -g_0_x_xxxzzz_yyyyz[k] * ab_z + g_0_x_xxxzzz_yyyyzz[k];

                g_0_x_xxxzzzz_yyyzz[k] = -g_0_x_xxxzzz_yyyzz[k] * ab_z + g_0_x_xxxzzz_yyyzzz[k];

                g_0_x_xxxzzzz_yyzzz[k] = -g_0_x_xxxzzz_yyzzz[k] * ab_z + g_0_x_xxxzzz_yyzzzz[k];

                g_0_x_xxxzzzz_yzzzz[k] = -g_0_x_xxxzzz_yzzzz[k] * ab_z + g_0_x_xxxzzz_yzzzzz[k];

                g_0_x_xxxzzzz_zzzzz[k] = -g_0_x_xxxzzz_zzzzz[k] * ab_z + g_0_x_xxxzzz_zzzzzz[k];
            }

            /// Set up 315-336 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 315 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 316 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 317 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 318 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 319 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 320 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 321 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 322 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 323 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 324 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 325 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 326 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 327 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 328 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 329 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 330 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 331 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 332 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 333 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 334 * ccomps * dcomps);

            auto g_0_x_xxyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 335 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxyyyy_xxxxx, g_0_x_xxyyyy_xxxxxy, g_0_x_xxyyyy_xxxxy, g_0_x_xxyyyy_xxxxyy, g_0_x_xxyyyy_xxxxyz, g_0_x_xxyyyy_xxxxz, g_0_x_xxyyyy_xxxyy, g_0_x_xxyyyy_xxxyyy, g_0_x_xxyyyy_xxxyyz, g_0_x_xxyyyy_xxxyz, g_0_x_xxyyyy_xxxyzz, g_0_x_xxyyyy_xxxzz, g_0_x_xxyyyy_xxyyy, g_0_x_xxyyyy_xxyyyy, g_0_x_xxyyyy_xxyyyz, g_0_x_xxyyyy_xxyyz, g_0_x_xxyyyy_xxyyzz, g_0_x_xxyyyy_xxyzz, g_0_x_xxyyyy_xxyzzz, g_0_x_xxyyyy_xxzzz, g_0_x_xxyyyy_xyyyy, g_0_x_xxyyyy_xyyyyy, g_0_x_xxyyyy_xyyyyz, g_0_x_xxyyyy_xyyyz, g_0_x_xxyyyy_xyyyzz, g_0_x_xxyyyy_xyyzz, g_0_x_xxyyyy_xyyzzz, g_0_x_xxyyyy_xyzzz, g_0_x_xxyyyy_xyzzzz, g_0_x_xxyyyy_xzzzz, g_0_x_xxyyyy_yyyyy, g_0_x_xxyyyy_yyyyyy, g_0_x_xxyyyy_yyyyyz, g_0_x_xxyyyy_yyyyz, g_0_x_xxyyyy_yyyyzz, g_0_x_xxyyyy_yyyzz, g_0_x_xxyyyy_yyyzzz, g_0_x_xxyyyy_yyzzz, g_0_x_xxyyyy_yyzzzz, g_0_x_xxyyyy_yzzzz, g_0_x_xxyyyy_yzzzzz, g_0_x_xxyyyy_zzzzz, g_0_x_xxyyyyy_xxxxx, g_0_x_xxyyyyy_xxxxy, g_0_x_xxyyyyy_xxxxz, g_0_x_xxyyyyy_xxxyy, g_0_x_xxyyyyy_xxxyz, g_0_x_xxyyyyy_xxxzz, g_0_x_xxyyyyy_xxyyy, g_0_x_xxyyyyy_xxyyz, g_0_x_xxyyyyy_xxyzz, g_0_x_xxyyyyy_xxzzz, g_0_x_xxyyyyy_xyyyy, g_0_x_xxyyyyy_xyyyz, g_0_x_xxyyyyy_xyyzz, g_0_x_xxyyyyy_xyzzz, g_0_x_xxyyyyy_xzzzz, g_0_x_xxyyyyy_yyyyy, g_0_x_xxyyyyy_yyyyz, g_0_x_xxyyyyy_yyyzz, g_0_x_xxyyyyy_yyzzz, g_0_x_xxyyyyy_yzzzz, g_0_x_xxyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxyyyyy_xxxxx[k] = -g_0_x_xxyyyy_xxxxx[k] * ab_y + g_0_x_xxyyyy_xxxxxy[k];

                g_0_x_xxyyyyy_xxxxy[k] = -g_0_x_xxyyyy_xxxxy[k] * ab_y + g_0_x_xxyyyy_xxxxyy[k];

                g_0_x_xxyyyyy_xxxxz[k] = -g_0_x_xxyyyy_xxxxz[k] * ab_y + g_0_x_xxyyyy_xxxxyz[k];

                g_0_x_xxyyyyy_xxxyy[k] = -g_0_x_xxyyyy_xxxyy[k] * ab_y + g_0_x_xxyyyy_xxxyyy[k];

                g_0_x_xxyyyyy_xxxyz[k] = -g_0_x_xxyyyy_xxxyz[k] * ab_y + g_0_x_xxyyyy_xxxyyz[k];

                g_0_x_xxyyyyy_xxxzz[k] = -g_0_x_xxyyyy_xxxzz[k] * ab_y + g_0_x_xxyyyy_xxxyzz[k];

                g_0_x_xxyyyyy_xxyyy[k] = -g_0_x_xxyyyy_xxyyy[k] * ab_y + g_0_x_xxyyyy_xxyyyy[k];

                g_0_x_xxyyyyy_xxyyz[k] = -g_0_x_xxyyyy_xxyyz[k] * ab_y + g_0_x_xxyyyy_xxyyyz[k];

                g_0_x_xxyyyyy_xxyzz[k] = -g_0_x_xxyyyy_xxyzz[k] * ab_y + g_0_x_xxyyyy_xxyyzz[k];

                g_0_x_xxyyyyy_xxzzz[k] = -g_0_x_xxyyyy_xxzzz[k] * ab_y + g_0_x_xxyyyy_xxyzzz[k];

                g_0_x_xxyyyyy_xyyyy[k] = -g_0_x_xxyyyy_xyyyy[k] * ab_y + g_0_x_xxyyyy_xyyyyy[k];

                g_0_x_xxyyyyy_xyyyz[k] = -g_0_x_xxyyyy_xyyyz[k] * ab_y + g_0_x_xxyyyy_xyyyyz[k];

                g_0_x_xxyyyyy_xyyzz[k] = -g_0_x_xxyyyy_xyyzz[k] * ab_y + g_0_x_xxyyyy_xyyyzz[k];

                g_0_x_xxyyyyy_xyzzz[k] = -g_0_x_xxyyyy_xyzzz[k] * ab_y + g_0_x_xxyyyy_xyyzzz[k];

                g_0_x_xxyyyyy_xzzzz[k] = -g_0_x_xxyyyy_xzzzz[k] * ab_y + g_0_x_xxyyyy_xyzzzz[k];

                g_0_x_xxyyyyy_yyyyy[k] = -g_0_x_xxyyyy_yyyyy[k] * ab_y + g_0_x_xxyyyy_yyyyyy[k];

                g_0_x_xxyyyyy_yyyyz[k] = -g_0_x_xxyyyy_yyyyz[k] * ab_y + g_0_x_xxyyyy_yyyyyz[k];

                g_0_x_xxyyyyy_yyyzz[k] = -g_0_x_xxyyyy_yyyzz[k] * ab_y + g_0_x_xxyyyy_yyyyzz[k];

                g_0_x_xxyyyyy_yyzzz[k] = -g_0_x_xxyyyy_yyzzz[k] * ab_y + g_0_x_xxyyyy_yyyzzz[k];

                g_0_x_xxyyyyy_yzzzz[k] = -g_0_x_xxyyyy_yzzzz[k] * ab_y + g_0_x_xxyyyy_yyzzzz[k];

                g_0_x_xxyyyyy_zzzzz[k] = -g_0_x_xxyyyy_zzzzz[k] * ab_y + g_0_x_xxyyyy_yzzzzz[k];
            }

            /// Set up 336-357 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 336 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 337 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 338 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 339 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 340 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 341 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 342 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 343 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 344 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 345 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 346 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 347 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 348 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 349 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 350 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 351 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 352 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 353 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 354 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 355 * ccomps * dcomps);

            auto g_0_x_xxyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 356 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxyyyyz_xxxxx, g_0_x_xxyyyyz_xxxxy, g_0_x_xxyyyyz_xxxxz, g_0_x_xxyyyyz_xxxyy, g_0_x_xxyyyyz_xxxyz, g_0_x_xxyyyyz_xxxzz, g_0_x_xxyyyyz_xxyyy, g_0_x_xxyyyyz_xxyyz, g_0_x_xxyyyyz_xxyzz, g_0_x_xxyyyyz_xxzzz, g_0_x_xxyyyyz_xyyyy, g_0_x_xxyyyyz_xyyyz, g_0_x_xxyyyyz_xyyzz, g_0_x_xxyyyyz_xyzzz, g_0_x_xxyyyyz_xzzzz, g_0_x_xxyyyyz_yyyyy, g_0_x_xxyyyyz_yyyyz, g_0_x_xxyyyyz_yyyzz, g_0_x_xxyyyyz_yyzzz, g_0_x_xxyyyyz_yzzzz, g_0_x_xxyyyyz_zzzzz, g_0_x_xxyyyz_xxxxx, g_0_x_xxyyyz_xxxxxy, g_0_x_xxyyyz_xxxxy, g_0_x_xxyyyz_xxxxyy, g_0_x_xxyyyz_xxxxyz, g_0_x_xxyyyz_xxxxz, g_0_x_xxyyyz_xxxyy, g_0_x_xxyyyz_xxxyyy, g_0_x_xxyyyz_xxxyyz, g_0_x_xxyyyz_xxxyz, g_0_x_xxyyyz_xxxyzz, g_0_x_xxyyyz_xxxzz, g_0_x_xxyyyz_xxyyy, g_0_x_xxyyyz_xxyyyy, g_0_x_xxyyyz_xxyyyz, g_0_x_xxyyyz_xxyyz, g_0_x_xxyyyz_xxyyzz, g_0_x_xxyyyz_xxyzz, g_0_x_xxyyyz_xxyzzz, g_0_x_xxyyyz_xxzzz, g_0_x_xxyyyz_xyyyy, g_0_x_xxyyyz_xyyyyy, g_0_x_xxyyyz_xyyyyz, g_0_x_xxyyyz_xyyyz, g_0_x_xxyyyz_xyyyzz, g_0_x_xxyyyz_xyyzz, g_0_x_xxyyyz_xyyzzz, g_0_x_xxyyyz_xyzzz, g_0_x_xxyyyz_xyzzzz, g_0_x_xxyyyz_xzzzz, g_0_x_xxyyyz_yyyyy, g_0_x_xxyyyz_yyyyyy, g_0_x_xxyyyz_yyyyyz, g_0_x_xxyyyz_yyyyz, g_0_x_xxyyyz_yyyyzz, g_0_x_xxyyyz_yyyzz, g_0_x_xxyyyz_yyyzzz, g_0_x_xxyyyz_yyzzz, g_0_x_xxyyyz_yyzzzz, g_0_x_xxyyyz_yzzzz, g_0_x_xxyyyz_yzzzzz, g_0_x_xxyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxyyyyz_xxxxx[k] = -g_0_x_xxyyyz_xxxxx[k] * ab_y + g_0_x_xxyyyz_xxxxxy[k];

                g_0_x_xxyyyyz_xxxxy[k] = -g_0_x_xxyyyz_xxxxy[k] * ab_y + g_0_x_xxyyyz_xxxxyy[k];

                g_0_x_xxyyyyz_xxxxz[k] = -g_0_x_xxyyyz_xxxxz[k] * ab_y + g_0_x_xxyyyz_xxxxyz[k];

                g_0_x_xxyyyyz_xxxyy[k] = -g_0_x_xxyyyz_xxxyy[k] * ab_y + g_0_x_xxyyyz_xxxyyy[k];

                g_0_x_xxyyyyz_xxxyz[k] = -g_0_x_xxyyyz_xxxyz[k] * ab_y + g_0_x_xxyyyz_xxxyyz[k];

                g_0_x_xxyyyyz_xxxzz[k] = -g_0_x_xxyyyz_xxxzz[k] * ab_y + g_0_x_xxyyyz_xxxyzz[k];

                g_0_x_xxyyyyz_xxyyy[k] = -g_0_x_xxyyyz_xxyyy[k] * ab_y + g_0_x_xxyyyz_xxyyyy[k];

                g_0_x_xxyyyyz_xxyyz[k] = -g_0_x_xxyyyz_xxyyz[k] * ab_y + g_0_x_xxyyyz_xxyyyz[k];

                g_0_x_xxyyyyz_xxyzz[k] = -g_0_x_xxyyyz_xxyzz[k] * ab_y + g_0_x_xxyyyz_xxyyzz[k];

                g_0_x_xxyyyyz_xxzzz[k] = -g_0_x_xxyyyz_xxzzz[k] * ab_y + g_0_x_xxyyyz_xxyzzz[k];

                g_0_x_xxyyyyz_xyyyy[k] = -g_0_x_xxyyyz_xyyyy[k] * ab_y + g_0_x_xxyyyz_xyyyyy[k];

                g_0_x_xxyyyyz_xyyyz[k] = -g_0_x_xxyyyz_xyyyz[k] * ab_y + g_0_x_xxyyyz_xyyyyz[k];

                g_0_x_xxyyyyz_xyyzz[k] = -g_0_x_xxyyyz_xyyzz[k] * ab_y + g_0_x_xxyyyz_xyyyzz[k];

                g_0_x_xxyyyyz_xyzzz[k] = -g_0_x_xxyyyz_xyzzz[k] * ab_y + g_0_x_xxyyyz_xyyzzz[k];

                g_0_x_xxyyyyz_xzzzz[k] = -g_0_x_xxyyyz_xzzzz[k] * ab_y + g_0_x_xxyyyz_xyzzzz[k];

                g_0_x_xxyyyyz_yyyyy[k] = -g_0_x_xxyyyz_yyyyy[k] * ab_y + g_0_x_xxyyyz_yyyyyy[k];

                g_0_x_xxyyyyz_yyyyz[k] = -g_0_x_xxyyyz_yyyyz[k] * ab_y + g_0_x_xxyyyz_yyyyyz[k];

                g_0_x_xxyyyyz_yyyzz[k] = -g_0_x_xxyyyz_yyyzz[k] * ab_y + g_0_x_xxyyyz_yyyyzz[k];

                g_0_x_xxyyyyz_yyzzz[k] = -g_0_x_xxyyyz_yyzzz[k] * ab_y + g_0_x_xxyyyz_yyyzzz[k];

                g_0_x_xxyyyyz_yzzzz[k] = -g_0_x_xxyyyz_yzzzz[k] * ab_y + g_0_x_xxyyyz_yyzzzz[k];

                g_0_x_xxyyyyz_zzzzz[k] = -g_0_x_xxyyyz_zzzzz[k] * ab_y + g_0_x_xxyyyz_yzzzzz[k];
            }

            /// Set up 357-378 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 357 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 358 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 359 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 360 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 361 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 362 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 363 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 364 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 365 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 366 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 367 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 368 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 369 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 370 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 371 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 372 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 373 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 374 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 375 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 376 * ccomps * dcomps);

            auto g_0_x_xxyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 377 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxyyyzz_xxxxx, g_0_x_xxyyyzz_xxxxy, g_0_x_xxyyyzz_xxxxz, g_0_x_xxyyyzz_xxxyy, g_0_x_xxyyyzz_xxxyz, g_0_x_xxyyyzz_xxxzz, g_0_x_xxyyyzz_xxyyy, g_0_x_xxyyyzz_xxyyz, g_0_x_xxyyyzz_xxyzz, g_0_x_xxyyyzz_xxzzz, g_0_x_xxyyyzz_xyyyy, g_0_x_xxyyyzz_xyyyz, g_0_x_xxyyyzz_xyyzz, g_0_x_xxyyyzz_xyzzz, g_0_x_xxyyyzz_xzzzz, g_0_x_xxyyyzz_yyyyy, g_0_x_xxyyyzz_yyyyz, g_0_x_xxyyyzz_yyyzz, g_0_x_xxyyyzz_yyzzz, g_0_x_xxyyyzz_yzzzz, g_0_x_xxyyyzz_zzzzz, g_0_x_xxyyzz_xxxxx, g_0_x_xxyyzz_xxxxxy, g_0_x_xxyyzz_xxxxy, g_0_x_xxyyzz_xxxxyy, g_0_x_xxyyzz_xxxxyz, g_0_x_xxyyzz_xxxxz, g_0_x_xxyyzz_xxxyy, g_0_x_xxyyzz_xxxyyy, g_0_x_xxyyzz_xxxyyz, g_0_x_xxyyzz_xxxyz, g_0_x_xxyyzz_xxxyzz, g_0_x_xxyyzz_xxxzz, g_0_x_xxyyzz_xxyyy, g_0_x_xxyyzz_xxyyyy, g_0_x_xxyyzz_xxyyyz, g_0_x_xxyyzz_xxyyz, g_0_x_xxyyzz_xxyyzz, g_0_x_xxyyzz_xxyzz, g_0_x_xxyyzz_xxyzzz, g_0_x_xxyyzz_xxzzz, g_0_x_xxyyzz_xyyyy, g_0_x_xxyyzz_xyyyyy, g_0_x_xxyyzz_xyyyyz, g_0_x_xxyyzz_xyyyz, g_0_x_xxyyzz_xyyyzz, g_0_x_xxyyzz_xyyzz, g_0_x_xxyyzz_xyyzzz, g_0_x_xxyyzz_xyzzz, g_0_x_xxyyzz_xyzzzz, g_0_x_xxyyzz_xzzzz, g_0_x_xxyyzz_yyyyy, g_0_x_xxyyzz_yyyyyy, g_0_x_xxyyzz_yyyyyz, g_0_x_xxyyzz_yyyyz, g_0_x_xxyyzz_yyyyzz, g_0_x_xxyyzz_yyyzz, g_0_x_xxyyzz_yyyzzz, g_0_x_xxyyzz_yyzzz, g_0_x_xxyyzz_yyzzzz, g_0_x_xxyyzz_yzzzz, g_0_x_xxyyzz_yzzzzz, g_0_x_xxyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxyyyzz_xxxxx[k] = -g_0_x_xxyyzz_xxxxx[k] * ab_y + g_0_x_xxyyzz_xxxxxy[k];

                g_0_x_xxyyyzz_xxxxy[k] = -g_0_x_xxyyzz_xxxxy[k] * ab_y + g_0_x_xxyyzz_xxxxyy[k];

                g_0_x_xxyyyzz_xxxxz[k] = -g_0_x_xxyyzz_xxxxz[k] * ab_y + g_0_x_xxyyzz_xxxxyz[k];

                g_0_x_xxyyyzz_xxxyy[k] = -g_0_x_xxyyzz_xxxyy[k] * ab_y + g_0_x_xxyyzz_xxxyyy[k];

                g_0_x_xxyyyzz_xxxyz[k] = -g_0_x_xxyyzz_xxxyz[k] * ab_y + g_0_x_xxyyzz_xxxyyz[k];

                g_0_x_xxyyyzz_xxxzz[k] = -g_0_x_xxyyzz_xxxzz[k] * ab_y + g_0_x_xxyyzz_xxxyzz[k];

                g_0_x_xxyyyzz_xxyyy[k] = -g_0_x_xxyyzz_xxyyy[k] * ab_y + g_0_x_xxyyzz_xxyyyy[k];

                g_0_x_xxyyyzz_xxyyz[k] = -g_0_x_xxyyzz_xxyyz[k] * ab_y + g_0_x_xxyyzz_xxyyyz[k];

                g_0_x_xxyyyzz_xxyzz[k] = -g_0_x_xxyyzz_xxyzz[k] * ab_y + g_0_x_xxyyzz_xxyyzz[k];

                g_0_x_xxyyyzz_xxzzz[k] = -g_0_x_xxyyzz_xxzzz[k] * ab_y + g_0_x_xxyyzz_xxyzzz[k];

                g_0_x_xxyyyzz_xyyyy[k] = -g_0_x_xxyyzz_xyyyy[k] * ab_y + g_0_x_xxyyzz_xyyyyy[k];

                g_0_x_xxyyyzz_xyyyz[k] = -g_0_x_xxyyzz_xyyyz[k] * ab_y + g_0_x_xxyyzz_xyyyyz[k];

                g_0_x_xxyyyzz_xyyzz[k] = -g_0_x_xxyyzz_xyyzz[k] * ab_y + g_0_x_xxyyzz_xyyyzz[k];

                g_0_x_xxyyyzz_xyzzz[k] = -g_0_x_xxyyzz_xyzzz[k] * ab_y + g_0_x_xxyyzz_xyyzzz[k];

                g_0_x_xxyyyzz_xzzzz[k] = -g_0_x_xxyyzz_xzzzz[k] * ab_y + g_0_x_xxyyzz_xyzzzz[k];

                g_0_x_xxyyyzz_yyyyy[k] = -g_0_x_xxyyzz_yyyyy[k] * ab_y + g_0_x_xxyyzz_yyyyyy[k];

                g_0_x_xxyyyzz_yyyyz[k] = -g_0_x_xxyyzz_yyyyz[k] * ab_y + g_0_x_xxyyzz_yyyyyz[k];

                g_0_x_xxyyyzz_yyyzz[k] = -g_0_x_xxyyzz_yyyzz[k] * ab_y + g_0_x_xxyyzz_yyyyzz[k];

                g_0_x_xxyyyzz_yyzzz[k] = -g_0_x_xxyyzz_yyzzz[k] * ab_y + g_0_x_xxyyzz_yyyzzz[k];

                g_0_x_xxyyyzz_yzzzz[k] = -g_0_x_xxyyzz_yzzzz[k] * ab_y + g_0_x_xxyyzz_yyzzzz[k];

                g_0_x_xxyyyzz_zzzzz[k] = -g_0_x_xxyyzz_zzzzz[k] * ab_y + g_0_x_xxyyzz_yzzzzz[k];
            }

            /// Set up 378-399 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 378 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 379 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 380 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 381 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 382 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 383 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 384 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 385 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 386 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 387 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 388 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 389 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 390 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 391 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 392 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 393 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 394 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 395 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 396 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 397 * ccomps * dcomps);

            auto g_0_x_xxyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 398 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxyyzzz_xxxxx, g_0_x_xxyyzzz_xxxxy, g_0_x_xxyyzzz_xxxxz, g_0_x_xxyyzzz_xxxyy, g_0_x_xxyyzzz_xxxyz, g_0_x_xxyyzzz_xxxzz, g_0_x_xxyyzzz_xxyyy, g_0_x_xxyyzzz_xxyyz, g_0_x_xxyyzzz_xxyzz, g_0_x_xxyyzzz_xxzzz, g_0_x_xxyyzzz_xyyyy, g_0_x_xxyyzzz_xyyyz, g_0_x_xxyyzzz_xyyzz, g_0_x_xxyyzzz_xyzzz, g_0_x_xxyyzzz_xzzzz, g_0_x_xxyyzzz_yyyyy, g_0_x_xxyyzzz_yyyyz, g_0_x_xxyyzzz_yyyzz, g_0_x_xxyyzzz_yyzzz, g_0_x_xxyyzzz_yzzzz, g_0_x_xxyyzzz_zzzzz, g_0_x_xxyzzz_xxxxx, g_0_x_xxyzzz_xxxxxy, g_0_x_xxyzzz_xxxxy, g_0_x_xxyzzz_xxxxyy, g_0_x_xxyzzz_xxxxyz, g_0_x_xxyzzz_xxxxz, g_0_x_xxyzzz_xxxyy, g_0_x_xxyzzz_xxxyyy, g_0_x_xxyzzz_xxxyyz, g_0_x_xxyzzz_xxxyz, g_0_x_xxyzzz_xxxyzz, g_0_x_xxyzzz_xxxzz, g_0_x_xxyzzz_xxyyy, g_0_x_xxyzzz_xxyyyy, g_0_x_xxyzzz_xxyyyz, g_0_x_xxyzzz_xxyyz, g_0_x_xxyzzz_xxyyzz, g_0_x_xxyzzz_xxyzz, g_0_x_xxyzzz_xxyzzz, g_0_x_xxyzzz_xxzzz, g_0_x_xxyzzz_xyyyy, g_0_x_xxyzzz_xyyyyy, g_0_x_xxyzzz_xyyyyz, g_0_x_xxyzzz_xyyyz, g_0_x_xxyzzz_xyyyzz, g_0_x_xxyzzz_xyyzz, g_0_x_xxyzzz_xyyzzz, g_0_x_xxyzzz_xyzzz, g_0_x_xxyzzz_xyzzzz, g_0_x_xxyzzz_xzzzz, g_0_x_xxyzzz_yyyyy, g_0_x_xxyzzz_yyyyyy, g_0_x_xxyzzz_yyyyyz, g_0_x_xxyzzz_yyyyz, g_0_x_xxyzzz_yyyyzz, g_0_x_xxyzzz_yyyzz, g_0_x_xxyzzz_yyyzzz, g_0_x_xxyzzz_yyzzz, g_0_x_xxyzzz_yyzzzz, g_0_x_xxyzzz_yzzzz, g_0_x_xxyzzz_yzzzzz, g_0_x_xxyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxyyzzz_xxxxx[k] = -g_0_x_xxyzzz_xxxxx[k] * ab_y + g_0_x_xxyzzz_xxxxxy[k];

                g_0_x_xxyyzzz_xxxxy[k] = -g_0_x_xxyzzz_xxxxy[k] * ab_y + g_0_x_xxyzzz_xxxxyy[k];

                g_0_x_xxyyzzz_xxxxz[k] = -g_0_x_xxyzzz_xxxxz[k] * ab_y + g_0_x_xxyzzz_xxxxyz[k];

                g_0_x_xxyyzzz_xxxyy[k] = -g_0_x_xxyzzz_xxxyy[k] * ab_y + g_0_x_xxyzzz_xxxyyy[k];

                g_0_x_xxyyzzz_xxxyz[k] = -g_0_x_xxyzzz_xxxyz[k] * ab_y + g_0_x_xxyzzz_xxxyyz[k];

                g_0_x_xxyyzzz_xxxzz[k] = -g_0_x_xxyzzz_xxxzz[k] * ab_y + g_0_x_xxyzzz_xxxyzz[k];

                g_0_x_xxyyzzz_xxyyy[k] = -g_0_x_xxyzzz_xxyyy[k] * ab_y + g_0_x_xxyzzz_xxyyyy[k];

                g_0_x_xxyyzzz_xxyyz[k] = -g_0_x_xxyzzz_xxyyz[k] * ab_y + g_0_x_xxyzzz_xxyyyz[k];

                g_0_x_xxyyzzz_xxyzz[k] = -g_0_x_xxyzzz_xxyzz[k] * ab_y + g_0_x_xxyzzz_xxyyzz[k];

                g_0_x_xxyyzzz_xxzzz[k] = -g_0_x_xxyzzz_xxzzz[k] * ab_y + g_0_x_xxyzzz_xxyzzz[k];

                g_0_x_xxyyzzz_xyyyy[k] = -g_0_x_xxyzzz_xyyyy[k] * ab_y + g_0_x_xxyzzz_xyyyyy[k];

                g_0_x_xxyyzzz_xyyyz[k] = -g_0_x_xxyzzz_xyyyz[k] * ab_y + g_0_x_xxyzzz_xyyyyz[k];

                g_0_x_xxyyzzz_xyyzz[k] = -g_0_x_xxyzzz_xyyzz[k] * ab_y + g_0_x_xxyzzz_xyyyzz[k];

                g_0_x_xxyyzzz_xyzzz[k] = -g_0_x_xxyzzz_xyzzz[k] * ab_y + g_0_x_xxyzzz_xyyzzz[k];

                g_0_x_xxyyzzz_xzzzz[k] = -g_0_x_xxyzzz_xzzzz[k] * ab_y + g_0_x_xxyzzz_xyzzzz[k];

                g_0_x_xxyyzzz_yyyyy[k] = -g_0_x_xxyzzz_yyyyy[k] * ab_y + g_0_x_xxyzzz_yyyyyy[k];

                g_0_x_xxyyzzz_yyyyz[k] = -g_0_x_xxyzzz_yyyyz[k] * ab_y + g_0_x_xxyzzz_yyyyyz[k];

                g_0_x_xxyyzzz_yyyzz[k] = -g_0_x_xxyzzz_yyyzz[k] * ab_y + g_0_x_xxyzzz_yyyyzz[k];

                g_0_x_xxyyzzz_yyzzz[k] = -g_0_x_xxyzzz_yyzzz[k] * ab_y + g_0_x_xxyzzz_yyyzzz[k];

                g_0_x_xxyyzzz_yzzzz[k] = -g_0_x_xxyzzz_yzzzz[k] * ab_y + g_0_x_xxyzzz_yyzzzz[k];

                g_0_x_xxyyzzz_zzzzz[k] = -g_0_x_xxyzzz_zzzzz[k] * ab_y + g_0_x_xxyzzz_yzzzzz[k];
            }

            /// Set up 399-420 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 399 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 400 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 401 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 402 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 403 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 404 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 405 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 406 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 407 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 408 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 409 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 410 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 411 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 412 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 413 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 414 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 415 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 416 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 417 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 418 * ccomps * dcomps);

            auto g_0_x_xxyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 419 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxyzzzz_xxxxx, g_0_x_xxyzzzz_xxxxy, g_0_x_xxyzzzz_xxxxz, g_0_x_xxyzzzz_xxxyy, g_0_x_xxyzzzz_xxxyz, g_0_x_xxyzzzz_xxxzz, g_0_x_xxyzzzz_xxyyy, g_0_x_xxyzzzz_xxyyz, g_0_x_xxyzzzz_xxyzz, g_0_x_xxyzzzz_xxzzz, g_0_x_xxyzzzz_xyyyy, g_0_x_xxyzzzz_xyyyz, g_0_x_xxyzzzz_xyyzz, g_0_x_xxyzzzz_xyzzz, g_0_x_xxyzzzz_xzzzz, g_0_x_xxyzzzz_yyyyy, g_0_x_xxyzzzz_yyyyz, g_0_x_xxyzzzz_yyyzz, g_0_x_xxyzzzz_yyzzz, g_0_x_xxyzzzz_yzzzz, g_0_x_xxyzzzz_zzzzz, g_0_x_xxzzzz_xxxxx, g_0_x_xxzzzz_xxxxxy, g_0_x_xxzzzz_xxxxy, g_0_x_xxzzzz_xxxxyy, g_0_x_xxzzzz_xxxxyz, g_0_x_xxzzzz_xxxxz, g_0_x_xxzzzz_xxxyy, g_0_x_xxzzzz_xxxyyy, g_0_x_xxzzzz_xxxyyz, g_0_x_xxzzzz_xxxyz, g_0_x_xxzzzz_xxxyzz, g_0_x_xxzzzz_xxxzz, g_0_x_xxzzzz_xxyyy, g_0_x_xxzzzz_xxyyyy, g_0_x_xxzzzz_xxyyyz, g_0_x_xxzzzz_xxyyz, g_0_x_xxzzzz_xxyyzz, g_0_x_xxzzzz_xxyzz, g_0_x_xxzzzz_xxyzzz, g_0_x_xxzzzz_xxzzz, g_0_x_xxzzzz_xyyyy, g_0_x_xxzzzz_xyyyyy, g_0_x_xxzzzz_xyyyyz, g_0_x_xxzzzz_xyyyz, g_0_x_xxzzzz_xyyyzz, g_0_x_xxzzzz_xyyzz, g_0_x_xxzzzz_xyyzzz, g_0_x_xxzzzz_xyzzz, g_0_x_xxzzzz_xyzzzz, g_0_x_xxzzzz_xzzzz, g_0_x_xxzzzz_yyyyy, g_0_x_xxzzzz_yyyyyy, g_0_x_xxzzzz_yyyyyz, g_0_x_xxzzzz_yyyyz, g_0_x_xxzzzz_yyyyzz, g_0_x_xxzzzz_yyyzz, g_0_x_xxzzzz_yyyzzz, g_0_x_xxzzzz_yyzzz, g_0_x_xxzzzz_yyzzzz, g_0_x_xxzzzz_yzzzz, g_0_x_xxzzzz_yzzzzz, g_0_x_xxzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxyzzzz_xxxxx[k] = -g_0_x_xxzzzz_xxxxx[k] * ab_y + g_0_x_xxzzzz_xxxxxy[k];

                g_0_x_xxyzzzz_xxxxy[k] = -g_0_x_xxzzzz_xxxxy[k] * ab_y + g_0_x_xxzzzz_xxxxyy[k];

                g_0_x_xxyzzzz_xxxxz[k] = -g_0_x_xxzzzz_xxxxz[k] * ab_y + g_0_x_xxzzzz_xxxxyz[k];

                g_0_x_xxyzzzz_xxxyy[k] = -g_0_x_xxzzzz_xxxyy[k] * ab_y + g_0_x_xxzzzz_xxxyyy[k];

                g_0_x_xxyzzzz_xxxyz[k] = -g_0_x_xxzzzz_xxxyz[k] * ab_y + g_0_x_xxzzzz_xxxyyz[k];

                g_0_x_xxyzzzz_xxxzz[k] = -g_0_x_xxzzzz_xxxzz[k] * ab_y + g_0_x_xxzzzz_xxxyzz[k];

                g_0_x_xxyzzzz_xxyyy[k] = -g_0_x_xxzzzz_xxyyy[k] * ab_y + g_0_x_xxzzzz_xxyyyy[k];

                g_0_x_xxyzzzz_xxyyz[k] = -g_0_x_xxzzzz_xxyyz[k] * ab_y + g_0_x_xxzzzz_xxyyyz[k];

                g_0_x_xxyzzzz_xxyzz[k] = -g_0_x_xxzzzz_xxyzz[k] * ab_y + g_0_x_xxzzzz_xxyyzz[k];

                g_0_x_xxyzzzz_xxzzz[k] = -g_0_x_xxzzzz_xxzzz[k] * ab_y + g_0_x_xxzzzz_xxyzzz[k];

                g_0_x_xxyzzzz_xyyyy[k] = -g_0_x_xxzzzz_xyyyy[k] * ab_y + g_0_x_xxzzzz_xyyyyy[k];

                g_0_x_xxyzzzz_xyyyz[k] = -g_0_x_xxzzzz_xyyyz[k] * ab_y + g_0_x_xxzzzz_xyyyyz[k];

                g_0_x_xxyzzzz_xyyzz[k] = -g_0_x_xxzzzz_xyyzz[k] * ab_y + g_0_x_xxzzzz_xyyyzz[k];

                g_0_x_xxyzzzz_xyzzz[k] = -g_0_x_xxzzzz_xyzzz[k] * ab_y + g_0_x_xxzzzz_xyyzzz[k];

                g_0_x_xxyzzzz_xzzzz[k] = -g_0_x_xxzzzz_xzzzz[k] * ab_y + g_0_x_xxzzzz_xyzzzz[k];

                g_0_x_xxyzzzz_yyyyy[k] = -g_0_x_xxzzzz_yyyyy[k] * ab_y + g_0_x_xxzzzz_yyyyyy[k];

                g_0_x_xxyzzzz_yyyyz[k] = -g_0_x_xxzzzz_yyyyz[k] * ab_y + g_0_x_xxzzzz_yyyyyz[k];

                g_0_x_xxyzzzz_yyyzz[k] = -g_0_x_xxzzzz_yyyzz[k] * ab_y + g_0_x_xxzzzz_yyyyzz[k];

                g_0_x_xxyzzzz_yyzzz[k] = -g_0_x_xxzzzz_yyzzz[k] * ab_y + g_0_x_xxzzzz_yyyzzz[k];

                g_0_x_xxyzzzz_yzzzz[k] = -g_0_x_xxzzzz_yzzzz[k] * ab_y + g_0_x_xxzzzz_yyzzzz[k];

                g_0_x_xxyzzzz_zzzzz[k] = -g_0_x_xxzzzz_zzzzz[k] * ab_y + g_0_x_xxzzzz_yzzzzz[k];
            }

            /// Set up 420-441 components of targeted buffer : cbuffer.data(

            auto g_0_x_xxzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 420 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 421 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 422 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 423 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 424 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 425 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 426 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 427 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 428 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 429 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 430 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 431 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 432 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 433 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 434 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 435 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 436 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 437 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 438 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 439 * ccomps * dcomps);

            auto g_0_x_xxzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 440 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xxzzzz_xxxxx, g_0_x_xxzzzz_xxxxxz, g_0_x_xxzzzz_xxxxy, g_0_x_xxzzzz_xxxxyz, g_0_x_xxzzzz_xxxxz, g_0_x_xxzzzz_xxxxzz, g_0_x_xxzzzz_xxxyy, g_0_x_xxzzzz_xxxyyz, g_0_x_xxzzzz_xxxyz, g_0_x_xxzzzz_xxxyzz, g_0_x_xxzzzz_xxxzz, g_0_x_xxzzzz_xxxzzz, g_0_x_xxzzzz_xxyyy, g_0_x_xxzzzz_xxyyyz, g_0_x_xxzzzz_xxyyz, g_0_x_xxzzzz_xxyyzz, g_0_x_xxzzzz_xxyzz, g_0_x_xxzzzz_xxyzzz, g_0_x_xxzzzz_xxzzz, g_0_x_xxzzzz_xxzzzz, g_0_x_xxzzzz_xyyyy, g_0_x_xxzzzz_xyyyyz, g_0_x_xxzzzz_xyyyz, g_0_x_xxzzzz_xyyyzz, g_0_x_xxzzzz_xyyzz, g_0_x_xxzzzz_xyyzzz, g_0_x_xxzzzz_xyzzz, g_0_x_xxzzzz_xyzzzz, g_0_x_xxzzzz_xzzzz, g_0_x_xxzzzz_xzzzzz, g_0_x_xxzzzz_yyyyy, g_0_x_xxzzzz_yyyyyz, g_0_x_xxzzzz_yyyyz, g_0_x_xxzzzz_yyyyzz, g_0_x_xxzzzz_yyyzz, g_0_x_xxzzzz_yyyzzz, g_0_x_xxzzzz_yyzzz, g_0_x_xxzzzz_yyzzzz, g_0_x_xxzzzz_yzzzz, g_0_x_xxzzzz_yzzzzz, g_0_x_xxzzzz_zzzzz, g_0_x_xxzzzz_zzzzzz, g_0_x_xxzzzzz_xxxxx, g_0_x_xxzzzzz_xxxxy, g_0_x_xxzzzzz_xxxxz, g_0_x_xxzzzzz_xxxyy, g_0_x_xxzzzzz_xxxyz, g_0_x_xxzzzzz_xxxzz, g_0_x_xxzzzzz_xxyyy, g_0_x_xxzzzzz_xxyyz, g_0_x_xxzzzzz_xxyzz, g_0_x_xxzzzzz_xxzzz, g_0_x_xxzzzzz_xyyyy, g_0_x_xxzzzzz_xyyyz, g_0_x_xxzzzzz_xyyzz, g_0_x_xxzzzzz_xyzzz, g_0_x_xxzzzzz_xzzzz, g_0_x_xxzzzzz_yyyyy, g_0_x_xxzzzzz_yyyyz, g_0_x_xxzzzzz_yyyzz, g_0_x_xxzzzzz_yyzzz, g_0_x_xxzzzzz_yzzzz, g_0_x_xxzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xxzzzzz_xxxxx[k] = -g_0_x_xxzzzz_xxxxx[k] * ab_z + g_0_x_xxzzzz_xxxxxz[k];

                g_0_x_xxzzzzz_xxxxy[k] = -g_0_x_xxzzzz_xxxxy[k] * ab_z + g_0_x_xxzzzz_xxxxyz[k];

                g_0_x_xxzzzzz_xxxxz[k] = -g_0_x_xxzzzz_xxxxz[k] * ab_z + g_0_x_xxzzzz_xxxxzz[k];

                g_0_x_xxzzzzz_xxxyy[k] = -g_0_x_xxzzzz_xxxyy[k] * ab_z + g_0_x_xxzzzz_xxxyyz[k];

                g_0_x_xxzzzzz_xxxyz[k] = -g_0_x_xxzzzz_xxxyz[k] * ab_z + g_0_x_xxzzzz_xxxyzz[k];

                g_0_x_xxzzzzz_xxxzz[k] = -g_0_x_xxzzzz_xxxzz[k] * ab_z + g_0_x_xxzzzz_xxxzzz[k];

                g_0_x_xxzzzzz_xxyyy[k] = -g_0_x_xxzzzz_xxyyy[k] * ab_z + g_0_x_xxzzzz_xxyyyz[k];

                g_0_x_xxzzzzz_xxyyz[k] = -g_0_x_xxzzzz_xxyyz[k] * ab_z + g_0_x_xxzzzz_xxyyzz[k];

                g_0_x_xxzzzzz_xxyzz[k] = -g_0_x_xxzzzz_xxyzz[k] * ab_z + g_0_x_xxzzzz_xxyzzz[k];

                g_0_x_xxzzzzz_xxzzz[k] = -g_0_x_xxzzzz_xxzzz[k] * ab_z + g_0_x_xxzzzz_xxzzzz[k];

                g_0_x_xxzzzzz_xyyyy[k] = -g_0_x_xxzzzz_xyyyy[k] * ab_z + g_0_x_xxzzzz_xyyyyz[k];

                g_0_x_xxzzzzz_xyyyz[k] = -g_0_x_xxzzzz_xyyyz[k] * ab_z + g_0_x_xxzzzz_xyyyzz[k];

                g_0_x_xxzzzzz_xyyzz[k] = -g_0_x_xxzzzz_xyyzz[k] * ab_z + g_0_x_xxzzzz_xyyzzz[k];

                g_0_x_xxzzzzz_xyzzz[k] = -g_0_x_xxzzzz_xyzzz[k] * ab_z + g_0_x_xxzzzz_xyzzzz[k];

                g_0_x_xxzzzzz_xzzzz[k] = -g_0_x_xxzzzz_xzzzz[k] * ab_z + g_0_x_xxzzzz_xzzzzz[k];

                g_0_x_xxzzzzz_yyyyy[k] = -g_0_x_xxzzzz_yyyyy[k] * ab_z + g_0_x_xxzzzz_yyyyyz[k];

                g_0_x_xxzzzzz_yyyyz[k] = -g_0_x_xxzzzz_yyyyz[k] * ab_z + g_0_x_xxzzzz_yyyyzz[k];

                g_0_x_xxzzzzz_yyyzz[k] = -g_0_x_xxzzzz_yyyzz[k] * ab_z + g_0_x_xxzzzz_yyyzzz[k];

                g_0_x_xxzzzzz_yyzzz[k] = -g_0_x_xxzzzz_yyzzz[k] * ab_z + g_0_x_xxzzzz_yyzzzz[k];

                g_0_x_xxzzzzz_yzzzz[k] = -g_0_x_xxzzzz_yzzzz[k] * ab_z + g_0_x_xxzzzz_yzzzzz[k];

                g_0_x_xxzzzzz_zzzzz[k] = -g_0_x_xxzzzz_zzzzz[k] * ab_z + g_0_x_xxzzzz_zzzzzz[k];
            }

            /// Set up 441-462 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 441 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 442 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 443 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 444 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 445 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 446 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 447 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 448 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 449 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 450 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 451 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 452 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 453 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 454 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 455 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 456 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 457 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 458 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 459 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 460 * ccomps * dcomps);

            auto g_0_x_xyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 461 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyyyyy_xxxxx, g_0_x_xyyyyy_xxxxxy, g_0_x_xyyyyy_xxxxy, g_0_x_xyyyyy_xxxxyy, g_0_x_xyyyyy_xxxxyz, g_0_x_xyyyyy_xxxxz, g_0_x_xyyyyy_xxxyy, g_0_x_xyyyyy_xxxyyy, g_0_x_xyyyyy_xxxyyz, g_0_x_xyyyyy_xxxyz, g_0_x_xyyyyy_xxxyzz, g_0_x_xyyyyy_xxxzz, g_0_x_xyyyyy_xxyyy, g_0_x_xyyyyy_xxyyyy, g_0_x_xyyyyy_xxyyyz, g_0_x_xyyyyy_xxyyz, g_0_x_xyyyyy_xxyyzz, g_0_x_xyyyyy_xxyzz, g_0_x_xyyyyy_xxyzzz, g_0_x_xyyyyy_xxzzz, g_0_x_xyyyyy_xyyyy, g_0_x_xyyyyy_xyyyyy, g_0_x_xyyyyy_xyyyyz, g_0_x_xyyyyy_xyyyz, g_0_x_xyyyyy_xyyyzz, g_0_x_xyyyyy_xyyzz, g_0_x_xyyyyy_xyyzzz, g_0_x_xyyyyy_xyzzz, g_0_x_xyyyyy_xyzzzz, g_0_x_xyyyyy_xzzzz, g_0_x_xyyyyy_yyyyy, g_0_x_xyyyyy_yyyyyy, g_0_x_xyyyyy_yyyyyz, g_0_x_xyyyyy_yyyyz, g_0_x_xyyyyy_yyyyzz, g_0_x_xyyyyy_yyyzz, g_0_x_xyyyyy_yyyzzz, g_0_x_xyyyyy_yyzzz, g_0_x_xyyyyy_yyzzzz, g_0_x_xyyyyy_yzzzz, g_0_x_xyyyyy_yzzzzz, g_0_x_xyyyyy_zzzzz, g_0_x_xyyyyyy_xxxxx, g_0_x_xyyyyyy_xxxxy, g_0_x_xyyyyyy_xxxxz, g_0_x_xyyyyyy_xxxyy, g_0_x_xyyyyyy_xxxyz, g_0_x_xyyyyyy_xxxzz, g_0_x_xyyyyyy_xxyyy, g_0_x_xyyyyyy_xxyyz, g_0_x_xyyyyyy_xxyzz, g_0_x_xyyyyyy_xxzzz, g_0_x_xyyyyyy_xyyyy, g_0_x_xyyyyyy_xyyyz, g_0_x_xyyyyyy_xyyzz, g_0_x_xyyyyyy_xyzzz, g_0_x_xyyyyyy_xzzzz, g_0_x_xyyyyyy_yyyyy, g_0_x_xyyyyyy_yyyyz, g_0_x_xyyyyyy_yyyzz, g_0_x_xyyyyyy_yyzzz, g_0_x_xyyyyyy_yzzzz, g_0_x_xyyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyyyyyy_xxxxx[k] = -g_0_x_xyyyyy_xxxxx[k] * ab_y + g_0_x_xyyyyy_xxxxxy[k];

                g_0_x_xyyyyyy_xxxxy[k] = -g_0_x_xyyyyy_xxxxy[k] * ab_y + g_0_x_xyyyyy_xxxxyy[k];

                g_0_x_xyyyyyy_xxxxz[k] = -g_0_x_xyyyyy_xxxxz[k] * ab_y + g_0_x_xyyyyy_xxxxyz[k];

                g_0_x_xyyyyyy_xxxyy[k] = -g_0_x_xyyyyy_xxxyy[k] * ab_y + g_0_x_xyyyyy_xxxyyy[k];

                g_0_x_xyyyyyy_xxxyz[k] = -g_0_x_xyyyyy_xxxyz[k] * ab_y + g_0_x_xyyyyy_xxxyyz[k];

                g_0_x_xyyyyyy_xxxzz[k] = -g_0_x_xyyyyy_xxxzz[k] * ab_y + g_0_x_xyyyyy_xxxyzz[k];

                g_0_x_xyyyyyy_xxyyy[k] = -g_0_x_xyyyyy_xxyyy[k] * ab_y + g_0_x_xyyyyy_xxyyyy[k];

                g_0_x_xyyyyyy_xxyyz[k] = -g_0_x_xyyyyy_xxyyz[k] * ab_y + g_0_x_xyyyyy_xxyyyz[k];

                g_0_x_xyyyyyy_xxyzz[k] = -g_0_x_xyyyyy_xxyzz[k] * ab_y + g_0_x_xyyyyy_xxyyzz[k];

                g_0_x_xyyyyyy_xxzzz[k] = -g_0_x_xyyyyy_xxzzz[k] * ab_y + g_0_x_xyyyyy_xxyzzz[k];

                g_0_x_xyyyyyy_xyyyy[k] = -g_0_x_xyyyyy_xyyyy[k] * ab_y + g_0_x_xyyyyy_xyyyyy[k];

                g_0_x_xyyyyyy_xyyyz[k] = -g_0_x_xyyyyy_xyyyz[k] * ab_y + g_0_x_xyyyyy_xyyyyz[k];

                g_0_x_xyyyyyy_xyyzz[k] = -g_0_x_xyyyyy_xyyzz[k] * ab_y + g_0_x_xyyyyy_xyyyzz[k];

                g_0_x_xyyyyyy_xyzzz[k] = -g_0_x_xyyyyy_xyzzz[k] * ab_y + g_0_x_xyyyyy_xyyzzz[k];

                g_0_x_xyyyyyy_xzzzz[k] = -g_0_x_xyyyyy_xzzzz[k] * ab_y + g_0_x_xyyyyy_xyzzzz[k];

                g_0_x_xyyyyyy_yyyyy[k] = -g_0_x_xyyyyy_yyyyy[k] * ab_y + g_0_x_xyyyyy_yyyyyy[k];

                g_0_x_xyyyyyy_yyyyz[k] = -g_0_x_xyyyyy_yyyyz[k] * ab_y + g_0_x_xyyyyy_yyyyyz[k];

                g_0_x_xyyyyyy_yyyzz[k] = -g_0_x_xyyyyy_yyyzz[k] * ab_y + g_0_x_xyyyyy_yyyyzz[k];

                g_0_x_xyyyyyy_yyzzz[k] = -g_0_x_xyyyyy_yyzzz[k] * ab_y + g_0_x_xyyyyy_yyyzzz[k];

                g_0_x_xyyyyyy_yzzzz[k] = -g_0_x_xyyyyy_yzzzz[k] * ab_y + g_0_x_xyyyyy_yyzzzz[k];

                g_0_x_xyyyyyy_zzzzz[k] = -g_0_x_xyyyyy_zzzzz[k] * ab_y + g_0_x_xyyyyy_yzzzzz[k];
            }

            /// Set up 462-483 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 462 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 463 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 464 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 465 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 466 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 467 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 468 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 469 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 470 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 471 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 472 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 473 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 474 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 475 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 476 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 477 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 478 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 479 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 480 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 481 * ccomps * dcomps);

            auto g_0_x_xyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 482 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyyyyyz_xxxxx, g_0_x_xyyyyyz_xxxxy, g_0_x_xyyyyyz_xxxxz, g_0_x_xyyyyyz_xxxyy, g_0_x_xyyyyyz_xxxyz, g_0_x_xyyyyyz_xxxzz, g_0_x_xyyyyyz_xxyyy, g_0_x_xyyyyyz_xxyyz, g_0_x_xyyyyyz_xxyzz, g_0_x_xyyyyyz_xxzzz, g_0_x_xyyyyyz_xyyyy, g_0_x_xyyyyyz_xyyyz, g_0_x_xyyyyyz_xyyzz, g_0_x_xyyyyyz_xyzzz, g_0_x_xyyyyyz_xzzzz, g_0_x_xyyyyyz_yyyyy, g_0_x_xyyyyyz_yyyyz, g_0_x_xyyyyyz_yyyzz, g_0_x_xyyyyyz_yyzzz, g_0_x_xyyyyyz_yzzzz, g_0_x_xyyyyyz_zzzzz, g_0_x_xyyyyz_xxxxx, g_0_x_xyyyyz_xxxxxy, g_0_x_xyyyyz_xxxxy, g_0_x_xyyyyz_xxxxyy, g_0_x_xyyyyz_xxxxyz, g_0_x_xyyyyz_xxxxz, g_0_x_xyyyyz_xxxyy, g_0_x_xyyyyz_xxxyyy, g_0_x_xyyyyz_xxxyyz, g_0_x_xyyyyz_xxxyz, g_0_x_xyyyyz_xxxyzz, g_0_x_xyyyyz_xxxzz, g_0_x_xyyyyz_xxyyy, g_0_x_xyyyyz_xxyyyy, g_0_x_xyyyyz_xxyyyz, g_0_x_xyyyyz_xxyyz, g_0_x_xyyyyz_xxyyzz, g_0_x_xyyyyz_xxyzz, g_0_x_xyyyyz_xxyzzz, g_0_x_xyyyyz_xxzzz, g_0_x_xyyyyz_xyyyy, g_0_x_xyyyyz_xyyyyy, g_0_x_xyyyyz_xyyyyz, g_0_x_xyyyyz_xyyyz, g_0_x_xyyyyz_xyyyzz, g_0_x_xyyyyz_xyyzz, g_0_x_xyyyyz_xyyzzz, g_0_x_xyyyyz_xyzzz, g_0_x_xyyyyz_xyzzzz, g_0_x_xyyyyz_xzzzz, g_0_x_xyyyyz_yyyyy, g_0_x_xyyyyz_yyyyyy, g_0_x_xyyyyz_yyyyyz, g_0_x_xyyyyz_yyyyz, g_0_x_xyyyyz_yyyyzz, g_0_x_xyyyyz_yyyzz, g_0_x_xyyyyz_yyyzzz, g_0_x_xyyyyz_yyzzz, g_0_x_xyyyyz_yyzzzz, g_0_x_xyyyyz_yzzzz, g_0_x_xyyyyz_yzzzzz, g_0_x_xyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyyyyyz_xxxxx[k] = -g_0_x_xyyyyz_xxxxx[k] * ab_y + g_0_x_xyyyyz_xxxxxy[k];

                g_0_x_xyyyyyz_xxxxy[k] = -g_0_x_xyyyyz_xxxxy[k] * ab_y + g_0_x_xyyyyz_xxxxyy[k];

                g_0_x_xyyyyyz_xxxxz[k] = -g_0_x_xyyyyz_xxxxz[k] * ab_y + g_0_x_xyyyyz_xxxxyz[k];

                g_0_x_xyyyyyz_xxxyy[k] = -g_0_x_xyyyyz_xxxyy[k] * ab_y + g_0_x_xyyyyz_xxxyyy[k];

                g_0_x_xyyyyyz_xxxyz[k] = -g_0_x_xyyyyz_xxxyz[k] * ab_y + g_0_x_xyyyyz_xxxyyz[k];

                g_0_x_xyyyyyz_xxxzz[k] = -g_0_x_xyyyyz_xxxzz[k] * ab_y + g_0_x_xyyyyz_xxxyzz[k];

                g_0_x_xyyyyyz_xxyyy[k] = -g_0_x_xyyyyz_xxyyy[k] * ab_y + g_0_x_xyyyyz_xxyyyy[k];

                g_0_x_xyyyyyz_xxyyz[k] = -g_0_x_xyyyyz_xxyyz[k] * ab_y + g_0_x_xyyyyz_xxyyyz[k];

                g_0_x_xyyyyyz_xxyzz[k] = -g_0_x_xyyyyz_xxyzz[k] * ab_y + g_0_x_xyyyyz_xxyyzz[k];

                g_0_x_xyyyyyz_xxzzz[k] = -g_0_x_xyyyyz_xxzzz[k] * ab_y + g_0_x_xyyyyz_xxyzzz[k];

                g_0_x_xyyyyyz_xyyyy[k] = -g_0_x_xyyyyz_xyyyy[k] * ab_y + g_0_x_xyyyyz_xyyyyy[k];

                g_0_x_xyyyyyz_xyyyz[k] = -g_0_x_xyyyyz_xyyyz[k] * ab_y + g_0_x_xyyyyz_xyyyyz[k];

                g_0_x_xyyyyyz_xyyzz[k] = -g_0_x_xyyyyz_xyyzz[k] * ab_y + g_0_x_xyyyyz_xyyyzz[k];

                g_0_x_xyyyyyz_xyzzz[k] = -g_0_x_xyyyyz_xyzzz[k] * ab_y + g_0_x_xyyyyz_xyyzzz[k];

                g_0_x_xyyyyyz_xzzzz[k] = -g_0_x_xyyyyz_xzzzz[k] * ab_y + g_0_x_xyyyyz_xyzzzz[k];

                g_0_x_xyyyyyz_yyyyy[k] = -g_0_x_xyyyyz_yyyyy[k] * ab_y + g_0_x_xyyyyz_yyyyyy[k];

                g_0_x_xyyyyyz_yyyyz[k] = -g_0_x_xyyyyz_yyyyz[k] * ab_y + g_0_x_xyyyyz_yyyyyz[k];

                g_0_x_xyyyyyz_yyyzz[k] = -g_0_x_xyyyyz_yyyzz[k] * ab_y + g_0_x_xyyyyz_yyyyzz[k];

                g_0_x_xyyyyyz_yyzzz[k] = -g_0_x_xyyyyz_yyzzz[k] * ab_y + g_0_x_xyyyyz_yyyzzz[k];

                g_0_x_xyyyyyz_yzzzz[k] = -g_0_x_xyyyyz_yzzzz[k] * ab_y + g_0_x_xyyyyz_yyzzzz[k];

                g_0_x_xyyyyyz_zzzzz[k] = -g_0_x_xyyyyz_zzzzz[k] * ab_y + g_0_x_xyyyyz_yzzzzz[k];
            }

            /// Set up 483-504 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 483 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 484 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 485 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 486 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 487 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 488 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 489 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 490 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 491 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 492 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 493 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 494 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 495 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 496 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 497 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 498 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 499 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 500 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 501 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 502 * ccomps * dcomps);

            auto g_0_x_xyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 503 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyyyyzz_xxxxx, g_0_x_xyyyyzz_xxxxy, g_0_x_xyyyyzz_xxxxz, g_0_x_xyyyyzz_xxxyy, g_0_x_xyyyyzz_xxxyz, g_0_x_xyyyyzz_xxxzz, g_0_x_xyyyyzz_xxyyy, g_0_x_xyyyyzz_xxyyz, g_0_x_xyyyyzz_xxyzz, g_0_x_xyyyyzz_xxzzz, g_0_x_xyyyyzz_xyyyy, g_0_x_xyyyyzz_xyyyz, g_0_x_xyyyyzz_xyyzz, g_0_x_xyyyyzz_xyzzz, g_0_x_xyyyyzz_xzzzz, g_0_x_xyyyyzz_yyyyy, g_0_x_xyyyyzz_yyyyz, g_0_x_xyyyyzz_yyyzz, g_0_x_xyyyyzz_yyzzz, g_0_x_xyyyyzz_yzzzz, g_0_x_xyyyyzz_zzzzz, g_0_x_xyyyzz_xxxxx, g_0_x_xyyyzz_xxxxxy, g_0_x_xyyyzz_xxxxy, g_0_x_xyyyzz_xxxxyy, g_0_x_xyyyzz_xxxxyz, g_0_x_xyyyzz_xxxxz, g_0_x_xyyyzz_xxxyy, g_0_x_xyyyzz_xxxyyy, g_0_x_xyyyzz_xxxyyz, g_0_x_xyyyzz_xxxyz, g_0_x_xyyyzz_xxxyzz, g_0_x_xyyyzz_xxxzz, g_0_x_xyyyzz_xxyyy, g_0_x_xyyyzz_xxyyyy, g_0_x_xyyyzz_xxyyyz, g_0_x_xyyyzz_xxyyz, g_0_x_xyyyzz_xxyyzz, g_0_x_xyyyzz_xxyzz, g_0_x_xyyyzz_xxyzzz, g_0_x_xyyyzz_xxzzz, g_0_x_xyyyzz_xyyyy, g_0_x_xyyyzz_xyyyyy, g_0_x_xyyyzz_xyyyyz, g_0_x_xyyyzz_xyyyz, g_0_x_xyyyzz_xyyyzz, g_0_x_xyyyzz_xyyzz, g_0_x_xyyyzz_xyyzzz, g_0_x_xyyyzz_xyzzz, g_0_x_xyyyzz_xyzzzz, g_0_x_xyyyzz_xzzzz, g_0_x_xyyyzz_yyyyy, g_0_x_xyyyzz_yyyyyy, g_0_x_xyyyzz_yyyyyz, g_0_x_xyyyzz_yyyyz, g_0_x_xyyyzz_yyyyzz, g_0_x_xyyyzz_yyyzz, g_0_x_xyyyzz_yyyzzz, g_0_x_xyyyzz_yyzzz, g_0_x_xyyyzz_yyzzzz, g_0_x_xyyyzz_yzzzz, g_0_x_xyyyzz_yzzzzz, g_0_x_xyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyyyyzz_xxxxx[k] = -g_0_x_xyyyzz_xxxxx[k] * ab_y + g_0_x_xyyyzz_xxxxxy[k];

                g_0_x_xyyyyzz_xxxxy[k] = -g_0_x_xyyyzz_xxxxy[k] * ab_y + g_0_x_xyyyzz_xxxxyy[k];

                g_0_x_xyyyyzz_xxxxz[k] = -g_0_x_xyyyzz_xxxxz[k] * ab_y + g_0_x_xyyyzz_xxxxyz[k];

                g_0_x_xyyyyzz_xxxyy[k] = -g_0_x_xyyyzz_xxxyy[k] * ab_y + g_0_x_xyyyzz_xxxyyy[k];

                g_0_x_xyyyyzz_xxxyz[k] = -g_0_x_xyyyzz_xxxyz[k] * ab_y + g_0_x_xyyyzz_xxxyyz[k];

                g_0_x_xyyyyzz_xxxzz[k] = -g_0_x_xyyyzz_xxxzz[k] * ab_y + g_0_x_xyyyzz_xxxyzz[k];

                g_0_x_xyyyyzz_xxyyy[k] = -g_0_x_xyyyzz_xxyyy[k] * ab_y + g_0_x_xyyyzz_xxyyyy[k];

                g_0_x_xyyyyzz_xxyyz[k] = -g_0_x_xyyyzz_xxyyz[k] * ab_y + g_0_x_xyyyzz_xxyyyz[k];

                g_0_x_xyyyyzz_xxyzz[k] = -g_0_x_xyyyzz_xxyzz[k] * ab_y + g_0_x_xyyyzz_xxyyzz[k];

                g_0_x_xyyyyzz_xxzzz[k] = -g_0_x_xyyyzz_xxzzz[k] * ab_y + g_0_x_xyyyzz_xxyzzz[k];

                g_0_x_xyyyyzz_xyyyy[k] = -g_0_x_xyyyzz_xyyyy[k] * ab_y + g_0_x_xyyyzz_xyyyyy[k];

                g_0_x_xyyyyzz_xyyyz[k] = -g_0_x_xyyyzz_xyyyz[k] * ab_y + g_0_x_xyyyzz_xyyyyz[k];

                g_0_x_xyyyyzz_xyyzz[k] = -g_0_x_xyyyzz_xyyzz[k] * ab_y + g_0_x_xyyyzz_xyyyzz[k];

                g_0_x_xyyyyzz_xyzzz[k] = -g_0_x_xyyyzz_xyzzz[k] * ab_y + g_0_x_xyyyzz_xyyzzz[k];

                g_0_x_xyyyyzz_xzzzz[k] = -g_0_x_xyyyzz_xzzzz[k] * ab_y + g_0_x_xyyyzz_xyzzzz[k];

                g_0_x_xyyyyzz_yyyyy[k] = -g_0_x_xyyyzz_yyyyy[k] * ab_y + g_0_x_xyyyzz_yyyyyy[k];

                g_0_x_xyyyyzz_yyyyz[k] = -g_0_x_xyyyzz_yyyyz[k] * ab_y + g_0_x_xyyyzz_yyyyyz[k];

                g_0_x_xyyyyzz_yyyzz[k] = -g_0_x_xyyyzz_yyyzz[k] * ab_y + g_0_x_xyyyzz_yyyyzz[k];

                g_0_x_xyyyyzz_yyzzz[k] = -g_0_x_xyyyzz_yyzzz[k] * ab_y + g_0_x_xyyyzz_yyyzzz[k];

                g_0_x_xyyyyzz_yzzzz[k] = -g_0_x_xyyyzz_yzzzz[k] * ab_y + g_0_x_xyyyzz_yyzzzz[k];

                g_0_x_xyyyyzz_zzzzz[k] = -g_0_x_xyyyzz_zzzzz[k] * ab_y + g_0_x_xyyyzz_yzzzzz[k];
            }

            /// Set up 504-525 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 504 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 505 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 506 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 507 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 508 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 509 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 510 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 511 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 512 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 513 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 514 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 515 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 516 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 517 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 518 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 519 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 520 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 521 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 522 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 523 * ccomps * dcomps);

            auto g_0_x_xyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 524 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyyyzzz_xxxxx, g_0_x_xyyyzzz_xxxxy, g_0_x_xyyyzzz_xxxxz, g_0_x_xyyyzzz_xxxyy, g_0_x_xyyyzzz_xxxyz, g_0_x_xyyyzzz_xxxzz, g_0_x_xyyyzzz_xxyyy, g_0_x_xyyyzzz_xxyyz, g_0_x_xyyyzzz_xxyzz, g_0_x_xyyyzzz_xxzzz, g_0_x_xyyyzzz_xyyyy, g_0_x_xyyyzzz_xyyyz, g_0_x_xyyyzzz_xyyzz, g_0_x_xyyyzzz_xyzzz, g_0_x_xyyyzzz_xzzzz, g_0_x_xyyyzzz_yyyyy, g_0_x_xyyyzzz_yyyyz, g_0_x_xyyyzzz_yyyzz, g_0_x_xyyyzzz_yyzzz, g_0_x_xyyyzzz_yzzzz, g_0_x_xyyyzzz_zzzzz, g_0_x_xyyzzz_xxxxx, g_0_x_xyyzzz_xxxxxy, g_0_x_xyyzzz_xxxxy, g_0_x_xyyzzz_xxxxyy, g_0_x_xyyzzz_xxxxyz, g_0_x_xyyzzz_xxxxz, g_0_x_xyyzzz_xxxyy, g_0_x_xyyzzz_xxxyyy, g_0_x_xyyzzz_xxxyyz, g_0_x_xyyzzz_xxxyz, g_0_x_xyyzzz_xxxyzz, g_0_x_xyyzzz_xxxzz, g_0_x_xyyzzz_xxyyy, g_0_x_xyyzzz_xxyyyy, g_0_x_xyyzzz_xxyyyz, g_0_x_xyyzzz_xxyyz, g_0_x_xyyzzz_xxyyzz, g_0_x_xyyzzz_xxyzz, g_0_x_xyyzzz_xxyzzz, g_0_x_xyyzzz_xxzzz, g_0_x_xyyzzz_xyyyy, g_0_x_xyyzzz_xyyyyy, g_0_x_xyyzzz_xyyyyz, g_0_x_xyyzzz_xyyyz, g_0_x_xyyzzz_xyyyzz, g_0_x_xyyzzz_xyyzz, g_0_x_xyyzzz_xyyzzz, g_0_x_xyyzzz_xyzzz, g_0_x_xyyzzz_xyzzzz, g_0_x_xyyzzz_xzzzz, g_0_x_xyyzzz_yyyyy, g_0_x_xyyzzz_yyyyyy, g_0_x_xyyzzz_yyyyyz, g_0_x_xyyzzz_yyyyz, g_0_x_xyyzzz_yyyyzz, g_0_x_xyyzzz_yyyzz, g_0_x_xyyzzz_yyyzzz, g_0_x_xyyzzz_yyzzz, g_0_x_xyyzzz_yyzzzz, g_0_x_xyyzzz_yzzzz, g_0_x_xyyzzz_yzzzzz, g_0_x_xyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyyyzzz_xxxxx[k] = -g_0_x_xyyzzz_xxxxx[k] * ab_y + g_0_x_xyyzzz_xxxxxy[k];

                g_0_x_xyyyzzz_xxxxy[k] = -g_0_x_xyyzzz_xxxxy[k] * ab_y + g_0_x_xyyzzz_xxxxyy[k];

                g_0_x_xyyyzzz_xxxxz[k] = -g_0_x_xyyzzz_xxxxz[k] * ab_y + g_0_x_xyyzzz_xxxxyz[k];

                g_0_x_xyyyzzz_xxxyy[k] = -g_0_x_xyyzzz_xxxyy[k] * ab_y + g_0_x_xyyzzz_xxxyyy[k];

                g_0_x_xyyyzzz_xxxyz[k] = -g_0_x_xyyzzz_xxxyz[k] * ab_y + g_0_x_xyyzzz_xxxyyz[k];

                g_0_x_xyyyzzz_xxxzz[k] = -g_0_x_xyyzzz_xxxzz[k] * ab_y + g_0_x_xyyzzz_xxxyzz[k];

                g_0_x_xyyyzzz_xxyyy[k] = -g_0_x_xyyzzz_xxyyy[k] * ab_y + g_0_x_xyyzzz_xxyyyy[k];

                g_0_x_xyyyzzz_xxyyz[k] = -g_0_x_xyyzzz_xxyyz[k] * ab_y + g_0_x_xyyzzz_xxyyyz[k];

                g_0_x_xyyyzzz_xxyzz[k] = -g_0_x_xyyzzz_xxyzz[k] * ab_y + g_0_x_xyyzzz_xxyyzz[k];

                g_0_x_xyyyzzz_xxzzz[k] = -g_0_x_xyyzzz_xxzzz[k] * ab_y + g_0_x_xyyzzz_xxyzzz[k];

                g_0_x_xyyyzzz_xyyyy[k] = -g_0_x_xyyzzz_xyyyy[k] * ab_y + g_0_x_xyyzzz_xyyyyy[k];

                g_0_x_xyyyzzz_xyyyz[k] = -g_0_x_xyyzzz_xyyyz[k] * ab_y + g_0_x_xyyzzz_xyyyyz[k];

                g_0_x_xyyyzzz_xyyzz[k] = -g_0_x_xyyzzz_xyyzz[k] * ab_y + g_0_x_xyyzzz_xyyyzz[k];

                g_0_x_xyyyzzz_xyzzz[k] = -g_0_x_xyyzzz_xyzzz[k] * ab_y + g_0_x_xyyzzz_xyyzzz[k];

                g_0_x_xyyyzzz_xzzzz[k] = -g_0_x_xyyzzz_xzzzz[k] * ab_y + g_0_x_xyyzzz_xyzzzz[k];

                g_0_x_xyyyzzz_yyyyy[k] = -g_0_x_xyyzzz_yyyyy[k] * ab_y + g_0_x_xyyzzz_yyyyyy[k];

                g_0_x_xyyyzzz_yyyyz[k] = -g_0_x_xyyzzz_yyyyz[k] * ab_y + g_0_x_xyyzzz_yyyyyz[k];

                g_0_x_xyyyzzz_yyyzz[k] = -g_0_x_xyyzzz_yyyzz[k] * ab_y + g_0_x_xyyzzz_yyyyzz[k];

                g_0_x_xyyyzzz_yyzzz[k] = -g_0_x_xyyzzz_yyzzz[k] * ab_y + g_0_x_xyyzzz_yyyzzz[k];

                g_0_x_xyyyzzz_yzzzz[k] = -g_0_x_xyyzzz_yzzzz[k] * ab_y + g_0_x_xyyzzz_yyzzzz[k];

                g_0_x_xyyyzzz_zzzzz[k] = -g_0_x_xyyzzz_zzzzz[k] * ab_y + g_0_x_xyyzzz_yzzzzz[k];
            }

            /// Set up 525-546 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 525 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 526 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 527 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 528 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 529 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 530 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 531 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 532 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 533 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 534 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 535 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 536 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 537 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 538 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 539 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 540 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 541 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 542 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 543 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 544 * ccomps * dcomps);

            auto g_0_x_xyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 545 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyyzzzz_xxxxx, g_0_x_xyyzzzz_xxxxy, g_0_x_xyyzzzz_xxxxz, g_0_x_xyyzzzz_xxxyy, g_0_x_xyyzzzz_xxxyz, g_0_x_xyyzzzz_xxxzz, g_0_x_xyyzzzz_xxyyy, g_0_x_xyyzzzz_xxyyz, g_0_x_xyyzzzz_xxyzz, g_0_x_xyyzzzz_xxzzz, g_0_x_xyyzzzz_xyyyy, g_0_x_xyyzzzz_xyyyz, g_0_x_xyyzzzz_xyyzz, g_0_x_xyyzzzz_xyzzz, g_0_x_xyyzzzz_xzzzz, g_0_x_xyyzzzz_yyyyy, g_0_x_xyyzzzz_yyyyz, g_0_x_xyyzzzz_yyyzz, g_0_x_xyyzzzz_yyzzz, g_0_x_xyyzzzz_yzzzz, g_0_x_xyyzzzz_zzzzz, g_0_x_xyzzzz_xxxxx, g_0_x_xyzzzz_xxxxxy, g_0_x_xyzzzz_xxxxy, g_0_x_xyzzzz_xxxxyy, g_0_x_xyzzzz_xxxxyz, g_0_x_xyzzzz_xxxxz, g_0_x_xyzzzz_xxxyy, g_0_x_xyzzzz_xxxyyy, g_0_x_xyzzzz_xxxyyz, g_0_x_xyzzzz_xxxyz, g_0_x_xyzzzz_xxxyzz, g_0_x_xyzzzz_xxxzz, g_0_x_xyzzzz_xxyyy, g_0_x_xyzzzz_xxyyyy, g_0_x_xyzzzz_xxyyyz, g_0_x_xyzzzz_xxyyz, g_0_x_xyzzzz_xxyyzz, g_0_x_xyzzzz_xxyzz, g_0_x_xyzzzz_xxyzzz, g_0_x_xyzzzz_xxzzz, g_0_x_xyzzzz_xyyyy, g_0_x_xyzzzz_xyyyyy, g_0_x_xyzzzz_xyyyyz, g_0_x_xyzzzz_xyyyz, g_0_x_xyzzzz_xyyyzz, g_0_x_xyzzzz_xyyzz, g_0_x_xyzzzz_xyyzzz, g_0_x_xyzzzz_xyzzz, g_0_x_xyzzzz_xyzzzz, g_0_x_xyzzzz_xzzzz, g_0_x_xyzzzz_yyyyy, g_0_x_xyzzzz_yyyyyy, g_0_x_xyzzzz_yyyyyz, g_0_x_xyzzzz_yyyyz, g_0_x_xyzzzz_yyyyzz, g_0_x_xyzzzz_yyyzz, g_0_x_xyzzzz_yyyzzz, g_0_x_xyzzzz_yyzzz, g_0_x_xyzzzz_yyzzzz, g_0_x_xyzzzz_yzzzz, g_0_x_xyzzzz_yzzzzz, g_0_x_xyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyyzzzz_xxxxx[k] = -g_0_x_xyzzzz_xxxxx[k] * ab_y + g_0_x_xyzzzz_xxxxxy[k];

                g_0_x_xyyzzzz_xxxxy[k] = -g_0_x_xyzzzz_xxxxy[k] * ab_y + g_0_x_xyzzzz_xxxxyy[k];

                g_0_x_xyyzzzz_xxxxz[k] = -g_0_x_xyzzzz_xxxxz[k] * ab_y + g_0_x_xyzzzz_xxxxyz[k];

                g_0_x_xyyzzzz_xxxyy[k] = -g_0_x_xyzzzz_xxxyy[k] * ab_y + g_0_x_xyzzzz_xxxyyy[k];

                g_0_x_xyyzzzz_xxxyz[k] = -g_0_x_xyzzzz_xxxyz[k] * ab_y + g_0_x_xyzzzz_xxxyyz[k];

                g_0_x_xyyzzzz_xxxzz[k] = -g_0_x_xyzzzz_xxxzz[k] * ab_y + g_0_x_xyzzzz_xxxyzz[k];

                g_0_x_xyyzzzz_xxyyy[k] = -g_0_x_xyzzzz_xxyyy[k] * ab_y + g_0_x_xyzzzz_xxyyyy[k];

                g_0_x_xyyzzzz_xxyyz[k] = -g_0_x_xyzzzz_xxyyz[k] * ab_y + g_0_x_xyzzzz_xxyyyz[k];

                g_0_x_xyyzzzz_xxyzz[k] = -g_0_x_xyzzzz_xxyzz[k] * ab_y + g_0_x_xyzzzz_xxyyzz[k];

                g_0_x_xyyzzzz_xxzzz[k] = -g_0_x_xyzzzz_xxzzz[k] * ab_y + g_0_x_xyzzzz_xxyzzz[k];

                g_0_x_xyyzzzz_xyyyy[k] = -g_0_x_xyzzzz_xyyyy[k] * ab_y + g_0_x_xyzzzz_xyyyyy[k];

                g_0_x_xyyzzzz_xyyyz[k] = -g_0_x_xyzzzz_xyyyz[k] * ab_y + g_0_x_xyzzzz_xyyyyz[k];

                g_0_x_xyyzzzz_xyyzz[k] = -g_0_x_xyzzzz_xyyzz[k] * ab_y + g_0_x_xyzzzz_xyyyzz[k];

                g_0_x_xyyzzzz_xyzzz[k] = -g_0_x_xyzzzz_xyzzz[k] * ab_y + g_0_x_xyzzzz_xyyzzz[k];

                g_0_x_xyyzzzz_xzzzz[k] = -g_0_x_xyzzzz_xzzzz[k] * ab_y + g_0_x_xyzzzz_xyzzzz[k];

                g_0_x_xyyzzzz_yyyyy[k] = -g_0_x_xyzzzz_yyyyy[k] * ab_y + g_0_x_xyzzzz_yyyyyy[k];

                g_0_x_xyyzzzz_yyyyz[k] = -g_0_x_xyzzzz_yyyyz[k] * ab_y + g_0_x_xyzzzz_yyyyyz[k];

                g_0_x_xyyzzzz_yyyzz[k] = -g_0_x_xyzzzz_yyyzz[k] * ab_y + g_0_x_xyzzzz_yyyyzz[k];

                g_0_x_xyyzzzz_yyzzz[k] = -g_0_x_xyzzzz_yyzzz[k] * ab_y + g_0_x_xyzzzz_yyyzzz[k];

                g_0_x_xyyzzzz_yzzzz[k] = -g_0_x_xyzzzz_yzzzz[k] * ab_y + g_0_x_xyzzzz_yyzzzz[k];

                g_0_x_xyyzzzz_zzzzz[k] = -g_0_x_xyzzzz_zzzzz[k] * ab_y + g_0_x_xyzzzz_yzzzzz[k];
            }

            /// Set up 546-567 components of targeted buffer : cbuffer.data(

            auto g_0_x_xyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 546 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 547 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 548 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 549 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 550 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 551 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 552 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 553 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 554 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 555 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 556 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 557 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 558 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 559 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 560 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 561 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 562 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 563 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 564 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 565 * ccomps * dcomps);

            auto g_0_x_xyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 566 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xyzzzzz_xxxxx, g_0_x_xyzzzzz_xxxxy, g_0_x_xyzzzzz_xxxxz, g_0_x_xyzzzzz_xxxyy, g_0_x_xyzzzzz_xxxyz, g_0_x_xyzzzzz_xxxzz, g_0_x_xyzzzzz_xxyyy, g_0_x_xyzzzzz_xxyyz, g_0_x_xyzzzzz_xxyzz, g_0_x_xyzzzzz_xxzzz, g_0_x_xyzzzzz_xyyyy, g_0_x_xyzzzzz_xyyyz, g_0_x_xyzzzzz_xyyzz, g_0_x_xyzzzzz_xyzzz, g_0_x_xyzzzzz_xzzzz, g_0_x_xyzzzzz_yyyyy, g_0_x_xyzzzzz_yyyyz, g_0_x_xyzzzzz_yyyzz, g_0_x_xyzzzzz_yyzzz, g_0_x_xyzzzzz_yzzzz, g_0_x_xyzzzzz_zzzzz, g_0_x_xzzzzz_xxxxx, g_0_x_xzzzzz_xxxxxy, g_0_x_xzzzzz_xxxxy, g_0_x_xzzzzz_xxxxyy, g_0_x_xzzzzz_xxxxyz, g_0_x_xzzzzz_xxxxz, g_0_x_xzzzzz_xxxyy, g_0_x_xzzzzz_xxxyyy, g_0_x_xzzzzz_xxxyyz, g_0_x_xzzzzz_xxxyz, g_0_x_xzzzzz_xxxyzz, g_0_x_xzzzzz_xxxzz, g_0_x_xzzzzz_xxyyy, g_0_x_xzzzzz_xxyyyy, g_0_x_xzzzzz_xxyyyz, g_0_x_xzzzzz_xxyyz, g_0_x_xzzzzz_xxyyzz, g_0_x_xzzzzz_xxyzz, g_0_x_xzzzzz_xxyzzz, g_0_x_xzzzzz_xxzzz, g_0_x_xzzzzz_xyyyy, g_0_x_xzzzzz_xyyyyy, g_0_x_xzzzzz_xyyyyz, g_0_x_xzzzzz_xyyyz, g_0_x_xzzzzz_xyyyzz, g_0_x_xzzzzz_xyyzz, g_0_x_xzzzzz_xyyzzz, g_0_x_xzzzzz_xyzzz, g_0_x_xzzzzz_xyzzzz, g_0_x_xzzzzz_xzzzz, g_0_x_xzzzzz_yyyyy, g_0_x_xzzzzz_yyyyyy, g_0_x_xzzzzz_yyyyyz, g_0_x_xzzzzz_yyyyz, g_0_x_xzzzzz_yyyyzz, g_0_x_xzzzzz_yyyzz, g_0_x_xzzzzz_yyyzzz, g_0_x_xzzzzz_yyzzz, g_0_x_xzzzzz_yyzzzz, g_0_x_xzzzzz_yzzzz, g_0_x_xzzzzz_yzzzzz, g_0_x_xzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xyzzzzz_xxxxx[k] = -g_0_x_xzzzzz_xxxxx[k] * ab_y + g_0_x_xzzzzz_xxxxxy[k];

                g_0_x_xyzzzzz_xxxxy[k] = -g_0_x_xzzzzz_xxxxy[k] * ab_y + g_0_x_xzzzzz_xxxxyy[k];

                g_0_x_xyzzzzz_xxxxz[k] = -g_0_x_xzzzzz_xxxxz[k] * ab_y + g_0_x_xzzzzz_xxxxyz[k];

                g_0_x_xyzzzzz_xxxyy[k] = -g_0_x_xzzzzz_xxxyy[k] * ab_y + g_0_x_xzzzzz_xxxyyy[k];

                g_0_x_xyzzzzz_xxxyz[k] = -g_0_x_xzzzzz_xxxyz[k] * ab_y + g_0_x_xzzzzz_xxxyyz[k];

                g_0_x_xyzzzzz_xxxzz[k] = -g_0_x_xzzzzz_xxxzz[k] * ab_y + g_0_x_xzzzzz_xxxyzz[k];

                g_0_x_xyzzzzz_xxyyy[k] = -g_0_x_xzzzzz_xxyyy[k] * ab_y + g_0_x_xzzzzz_xxyyyy[k];

                g_0_x_xyzzzzz_xxyyz[k] = -g_0_x_xzzzzz_xxyyz[k] * ab_y + g_0_x_xzzzzz_xxyyyz[k];

                g_0_x_xyzzzzz_xxyzz[k] = -g_0_x_xzzzzz_xxyzz[k] * ab_y + g_0_x_xzzzzz_xxyyzz[k];

                g_0_x_xyzzzzz_xxzzz[k] = -g_0_x_xzzzzz_xxzzz[k] * ab_y + g_0_x_xzzzzz_xxyzzz[k];

                g_0_x_xyzzzzz_xyyyy[k] = -g_0_x_xzzzzz_xyyyy[k] * ab_y + g_0_x_xzzzzz_xyyyyy[k];

                g_0_x_xyzzzzz_xyyyz[k] = -g_0_x_xzzzzz_xyyyz[k] * ab_y + g_0_x_xzzzzz_xyyyyz[k];

                g_0_x_xyzzzzz_xyyzz[k] = -g_0_x_xzzzzz_xyyzz[k] * ab_y + g_0_x_xzzzzz_xyyyzz[k];

                g_0_x_xyzzzzz_xyzzz[k] = -g_0_x_xzzzzz_xyzzz[k] * ab_y + g_0_x_xzzzzz_xyyzzz[k];

                g_0_x_xyzzzzz_xzzzz[k] = -g_0_x_xzzzzz_xzzzz[k] * ab_y + g_0_x_xzzzzz_xyzzzz[k];

                g_0_x_xyzzzzz_yyyyy[k] = -g_0_x_xzzzzz_yyyyy[k] * ab_y + g_0_x_xzzzzz_yyyyyy[k];

                g_0_x_xyzzzzz_yyyyz[k] = -g_0_x_xzzzzz_yyyyz[k] * ab_y + g_0_x_xzzzzz_yyyyyz[k];

                g_0_x_xyzzzzz_yyyzz[k] = -g_0_x_xzzzzz_yyyzz[k] * ab_y + g_0_x_xzzzzz_yyyyzz[k];

                g_0_x_xyzzzzz_yyzzz[k] = -g_0_x_xzzzzz_yyzzz[k] * ab_y + g_0_x_xzzzzz_yyyzzz[k];

                g_0_x_xyzzzzz_yzzzz[k] = -g_0_x_xzzzzz_yzzzz[k] * ab_y + g_0_x_xzzzzz_yyzzzz[k];

                g_0_x_xyzzzzz_zzzzz[k] = -g_0_x_xzzzzz_zzzzz[k] * ab_y + g_0_x_xzzzzz_yzzzzz[k];
            }

            /// Set up 567-588 components of targeted buffer : cbuffer.data(

            auto g_0_x_xzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 567 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 568 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 569 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 570 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 571 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 572 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 573 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 574 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 575 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 576 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 577 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 578 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 579 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 580 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 581 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 582 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 583 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 584 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 585 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 586 * ccomps * dcomps);

            auto g_0_x_xzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 587 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_xzzzzz_xxxxx, g_0_x_xzzzzz_xxxxxz, g_0_x_xzzzzz_xxxxy, g_0_x_xzzzzz_xxxxyz, g_0_x_xzzzzz_xxxxz, g_0_x_xzzzzz_xxxxzz, g_0_x_xzzzzz_xxxyy, g_0_x_xzzzzz_xxxyyz, g_0_x_xzzzzz_xxxyz, g_0_x_xzzzzz_xxxyzz, g_0_x_xzzzzz_xxxzz, g_0_x_xzzzzz_xxxzzz, g_0_x_xzzzzz_xxyyy, g_0_x_xzzzzz_xxyyyz, g_0_x_xzzzzz_xxyyz, g_0_x_xzzzzz_xxyyzz, g_0_x_xzzzzz_xxyzz, g_0_x_xzzzzz_xxyzzz, g_0_x_xzzzzz_xxzzz, g_0_x_xzzzzz_xxzzzz, g_0_x_xzzzzz_xyyyy, g_0_x_xzzzzz_xyyyyz, g_0_x_xzzzzz_xyyyz, g_0_x_xzzzzz_xyyyzz, g_0_x_xzzzzz_xyyzz, g_0_x_xzzzzz_xyyzzz, g_0_x_xzzzzz_xyzzz, g_0_x_xzzzzz_xyzzzz, g_0_x_xzzzzz_xzzzz, g_0_x_xzzzzz_xzzzzz, g_0_x_xzzzzz_yyyyy, g_0_x_xzzzzz_yyyyyz, g_0_x_xzzzzz_yyyyz, g_0_x_xzzzzz_yyyyzz, g_0_x_xzzzzz_yyyzz, g_0_x_xzzzzz_yyyzzz, g_0_x_xzzzzz_yyzzz, g_0_x_xzzzzz_yyzzzz, g_0_x_xzzzzz_yzzzz, g_0_x_xzzzzz_yzzzzz, g_0_x_xzzzzz_zzzzz, g_0_x_xzzzzz_zzzzzz, g_0_x_xzzzzzz_xxxxx, g_0_x_xzzzzzz_xxxxy, g_0_x_xzzzzzz_xxxxz, g_0_x_xzzzzzz_xxxyy, g_0_x_xzzzzzz_xxxyz, g_0_x_xzzzzzz_xxxzz, g_0_x_xzzzzzz_xxyyy, g_0_x_xzzzzzz_xxyyz, g_0_x_xzzzzzz_xxyzz, g_0_x_xzzzzzz_xxzzz, g_0_x_xzzzzzz_xyyyy, g_0_x_xzzzzzz_xyyyz, g_0_x_xzzzzzz_xyyzz, g_0_x_xzzzzzz_xyzzz, g_0_x_xzzzzzz_xzzzz, g_0_x_xzzzzzz_yyyyy, g_0_x_xzzzzzz_yyyyz, g_0_x_xzzzzzz_yyyzz, g_0_x_xzzzzzz_yyzzz, g_0_x_xzzzzzz_yzzzz, g_0_x_xzzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_xzzzzzz_xxxxx[k] = -g_0_x_xzzzzz_xxxxx[k] * ab_z + g_0_x_xzzzzz_xxxxxz[k];

                g_0_x_xzzzzzz_xxxxy[k] = -g_0_x_xzzzzz_xxxxy[k] * ab_z + g_0_x_xzzzzz_xxxxyz[k];

                g_0_x_xzzzzzz_xxxxz[k] = -g_0_x_xzzzzz_xxxxz[k] * ab_z + g_0_x_xzzzzz_xxxxzz[k];

                g_0_x_xzzzzzz_xxxyy[k] = -g_0_x_xzzzzz_xxxyy[k] * ab_z + g_0_x_xzzzzz_xxxyyz[k];

                g_0_x_xzzzzzz_xxxyz[k] = -g_0_x_xzzzzz_xxxyz[k] * ab_z + g_0_x_xzzzzz_xxxyzz[k];

                g_0_x_xzzzzzz_xxxzz[k] = -g_0_x_xzzzzz_xxxzz[k] * ab_z + g_0_x_xzzzzz_xxxzzz[k];

                g_0_x_xzzzzzz_xxyyy[k] = -g_0_x_xzzzzz_xxyyy[k] * ab_z + g_0_x_xzzzzz_xxyyyz[k];

                g_0_x_xzzzzzz_xxyyz[k] = -g_0_x_xzzzzz_xxyyz[k] * ab_z + g_0_x_xzzzzz_xxyyzz[k];

                g_0_x_xzzzzzz_xxyzz[k] = -g_0_x_xzzzzz_xxyzz[k] * ab_z + g_0_x_xzzzzz_xxyzzz[k];

                g_0_x_xzzzzzz_xxzzz[k] = -g_0_x_xzzzzz_xxzzz[k] * ab_z + g_0_x_xzzzzz_xxzzzz[k];

                g_0_x_xzzzzzz_xyyyy[k] = -g_0_x_xzzzzz_xyyyy[k] * ab_z + g_0_x_xzzzzz_xyyyyz[k];

                g_0_x_xzzzzzz_xyyyz[k] = -g_0_x_xzzzzz_xyyyz[k] * ab_z + g_0_x_xzzzzz_xyyyzz[k];

                g_0_x_xzzzzzz_xyyzz[k] = -g_0_x_xzzzzz_xyyzz[k] * ab_z + g_0_x_xzzzzz_xyyzzz[k];

                g_0_x_xzzzzzz_xyzzz[k] = -g_0_x_xzzzzz_xyzzz[k] * ab_z + g_0_x_xzzzzz_xyzzzz[k];

                g_0_x_xzzzzzz_xzzzz[k] = -g_0_x_xzzzzz_xzzzz[k] * ab_z + g_0_x_xzzzzz_xzzzzz[k];

                g_0_x_xzzzzzz_yyyyy[k] = -g_0_x_xzzzzz_yyyyy[k] * ab_z + g_0_x_xzzzzz_yyyyyz[k];

                g_0_x_xzzzzzz_yyyyz[k] = -g_0_x_xzzzzz_yyyyz[k] * ab_z + g_0_x_xzzzzz_yyyyzz[k];

                g_0_x_xzzzzzz_yyyzz[k] = -g_0_x_xzzzzz_yyyzz[k] * ab_z + g_0_x_xzzzzz_yyyzzz[k];

                g_0_x_xzzzzzz_yyzzz[k] = -g_0_x_xzzzzz_yyzzz[k] * ab_z + g_0_x_xzzzzz_yyzzzz[k];

                g_0_x_xzzzzzz_yzzzz[k] = -g_0_x_xzzzzz_yzzzz[k] * ab_z + g_0_x_xzzzzz_yzzzzz[k];

                g_0_x_xzzzzzz_zzzzz[k] = -g_0_x_xzzzzz_zzzzz[k] * ab_z + g_0_x_xzzzzz_zzzzzz[k];
            }

            /// Set up 588-609 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 588 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 589 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 590 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 591 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 592 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 593 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 594 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 595 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 596 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 597 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 598 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 599 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 600 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 601 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 602 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 603 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 604 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 605 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 606 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 607 * ccomps * dcomps);

            auto g_0_x_yyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 608 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyyyyy_xxxxx, g_0_x_yyyyyy_xxxxxy, g_0_x_yyyyyy_xxxxy, g_0_x_yyyyyy_xxxxyy, g_0_x_yyyyyy_xxxxyz, g_0_x_yyyyyy_xxxxz, g_0_x_yyyyyy_xxxyy, g_0_x_yyyyyy_xxxyyy, g_0_x_yyyyyy_xxxyyz, g_0_x_yyyyyy_xxxyz, g_0_x_yyyyyy_xxxyzz, g_0_x_yyyyyy_xxxzz, g_0_x_yyyyyy_xxyyy, g_0_x_yyyyyy_xxyyyy, g_0_x_yyyyyy_xxyyyz, g_0_x_yyyyyy_xxyyz, g_0_x_yyyyyy_xxyyzz, g_0_x_yyyyyy_xxyzz, g_0_x_yyyyyy_xxyzzz, g_0_x_yyyyyy_xxzzz, g_0_x_yyyyyy_xyyyy, g_0_x_yyyyyy_xyyyyy, g_0_x_yyyyyy_xyyyyz, g_0_x_yyyyyy_xyyyz, g_0_x_yyyyyy_xyyyzz, g_0_x_yyyyyy_xyyzz, g_0_x_yyyyyy_xyyzzz, g_0_x_yyyyyy_xyzzz, g_0_x_yyyyyy_xyzzzz, g_0_x_yyyyyy_xzzzz, g_0_x_yyyyyy_yyyyy, g_0_x_yyyyyy_yyyyyy, g_0_x_yyyyyy_yyyyyz, g_0_x_yyyyyy_yyyyz, g_0_x_yyyyyy_yyyyzz, g_0_x_yyyyyy_yyyzz, g_0_x_yyyyyy_yyyzzz, g_0_x_yyyyyy_yyzzz, g_0_x_yyyyyy_yyzzzz, g_0_x_yyyyyy_yzzzz, g_0_x_yyyyyy_yzzzzz, g_0_x_yyyyyy_zzzzz, g_0_x_yyyyyyy_xxxxx, g_0_x_yyyyyyy_xxxxy, g_0_x_yyyyyyy_xxxxz, g_0_x_yyyyyyy_xxxyy, g_0_x_yyyyyyy_xxxyz, g_0_x_yyyyyyy_xxxzz, g_0_x_yyyyyyy_xxyyy, g_0_x_yyyyyyy_xxyyz, g_0_x_yyyyyyy_xxyzz, g_0_x_yyyyyyy_xxzzz, g_0_x_yyyyyyy_xyyyy, g_0_x_yyyyyyy_xyyyz, g_0_x_yyyyyyy_xyyzz, g_0_x_yyyyyyy_xyzzz, g_0_x_yyyyyyy_xzzzz, g_0_x_yyyyyyy_yyyyy, g_0_x_yyyyyyy_yyyyz, g_0_x_yyyyyyy_yyyzz, g_0_x_yyyyyyy_yyzzz, g_0_x_yyyyyyy_yzzzz, g_0_x_yyyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyyyyyy_xxxxx[k] = -g_0_x_yyyyyy_xxxxx[k] * ab_y + g_0_x_yyyyyy_xxxxxy[k];

                g_0_x_yyyyyyy_xxxxy[k] = -g_0_x_yyyyyy_xxxxy[k] * ab_y + g_0_x_yyyyyy_xxxxyy[k];

                g_0_x_yyyyyyy_xxxxz[k] = -g_0_x_yyyyyy_xxxxz[k] * ab_y + g_0_x_yyyyyy_xxxxyz[k];

                g_0_x_yyyyyyy_xxxyy[k] = -g_0_x_yyyyyy_xxxyy[k] * ab_y + g_0_x_yyyyyy_xxxyyy[k];

                g_0_x_yyyyyyy_xxxyz[k] = -g_0_x_yyyyyy_xxxyz[k] * ab_y + g_0_x_yyyyyy_xxxyyz[k];

                g_0_x_yyyyyyy_xxxzz[k] = -g_0_x_yyyyyy_xxxzz[k] * ab_y + g_0_x_yyyyyy_xxxyzz[k];

                g_0_x_yyyyyyy_xxyyy[k] = -g_0_x_yyyyyy_xxyyy[k] * ab_y + g_0_x_yyyyyy_xxyyyy[k];

                g_0_x_yyyyyyy_xxyyz[k] = -g_0_x_yyyyyy_xxyyz[k] * ab_y + g_0_x_yyyyyy_xxyyyz[k];

                g_0_x_yyyyyyy_xxyzz[k] = -g_0_x_yyyyyy_xxyzz[k] * ab_y + g_0_x_yyyyyy_xxyyzz[k];

                g_0_x_yyyyyyy_xxzzz[k] = -g_0_x_yyyyyy_xxzzz[k] * ab_y + g_0_x_yyyyyy_xxyzzz[k];

                g_0_x_yyyyyyy_xyyyy[k] = -g_0_x_yyyyyy_xyyyy[k] * ab_y + g_0_x_yyyyyy_xyyyyy[k];

                g_0_x_yyyyyyy_xyyyz[k] = -g_0_x_yyyyyy_xyyyz[k] * ab_y + g_0_x_yyyyyy_xyyyyz[k];

                g_0_x_yyyyyyy_xyyzz[k] = -g_0_x_yyyyyy_xyyzz[k] * ab_y + g_0_x_yyyyyy_xyyyzz[k];

                g_0_x_yyyyyyy_xyzzz[k] = -g_0_x_yyyyyy_xyzzz[k] * ab_y + g_0_x_yyyyyy_xyyzzz[k];

                g_0_x_yyyyyyy_xzzzz[k] = -g_0_x_yyyyyy_xzzzz[k] * ab_y + g_0_x_yyyyyy_xyzzzz[k];

                g_0_x_yyyyyyy_yyyyy[k] = -g_0_x_yyyyyy_yyyyy[k] * ab_y + g_0_x_yyyyyy_yyyyyy[k];

                g_0_x_yyyyyyy_yyyyz[k] = -g_0_x_yyyyyy_yyyyz[k] * ab_y + g_0_x_yyyyyy_yyyyyz[k];

                g_0_x_yyyyyyy_yyyzz[k] = -g_0_x_yyyyyy_yyyzz[k] * ab_y + g_0_x_yyyyyy_yyyyzz[k];

                g_0_x_yyyyyyy_yyzzz[k] = -g_0_x_yyyyyy_yyzzz[k] * ab_y + g_0_x_yyyyyy_yyyzzz[k];

                g_0_x_yyyyyyy_yzzzz[k] = -g_0_x_yyyyyy_yzzzz[k] * ab_y + g_0_x_yyyyyy_yyzzzz[k];

                g_0_x_yyyyyyy_zzzzz[k] = -g_0_x_yyyyyy_zzzzz[k] * ab_y + g_0_x_yyyyyy_yzzzzz[k];
            }

            /// Set up 609-630 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 609 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 610 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 611 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 612 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 613 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 614 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 615 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 616 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 617 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 618 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 619 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 620 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 621 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 622 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 623 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 624 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 625 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 626 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 627 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 628 * ccomps * dcomps);

            auto g_0_x_yyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 629 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyyyyyz_xxxxx, g_0_x_yyyyyyz_xxxxy, g_0_x_yyyyyyz_xxxxz, g_0_x_yyyyyyz_xxxyy, g_0_x_yyyyyyz_xxxyz, g_0_x_yyyyyyz_xxxzz, g_0_x_yyyyyyz_xxyyy, g_0_x_yyyyyyz_xxyyz, g_0_x_yyyyyyz_xxyzz, g_0_x_yyyyyyz_xxzzz, g_0_x_yyyyyyz_xyyyy, g_0_x_yyyyyyz_xyyyz, g_0_x_yyyyyyz_xyyzz, g_0_x_yyyyyyz_xyzzz, g_0_x_yyyyyyz_xzzzz, g_0_x_yyyyyyz_yyyyy, g_0_x_yyyyyyz_yyyyz, g_0_x_yyyyyyz_yyyzz, g_0_x_yyyyyyz_yyzzz, g_0_x_yyyyyyz_yzzzz, g_0_x_yyyyyyz_zzzzz, g_0_x_yyyyyz_xxxxx, g_0_x_yyyyyz_xxxxxy, g_0_x_yyyyyz_xxxxy, g_0_x_yyyyyz_xxxxyy, g_0_x_yyyyyz_xxxxyz, g_0_x_yyyyyz_xxxxz, g_0_x_yyyyyz_xxxyy, g_0_x_yyyyyz_xxxyyy, g_0_x_yyyyyz_xxxyyz, g_0_x_yyyyyz_xxxyz, g_0_x_yyyyyz_xxxyzz, g_0_x_yyyyyz_xxxzz, g_0_x_yyyyyz_xxyyy, g_0_x_yyyyyz_xxyyyy, g_0_x_yyyyyz_xxyyyz, g_0_x_yyyyyz_xxyyz, g_0_x_yyyyyz_xxyyzz, g_0_x_yyyyyz_xxyzz, g_0_x_yyyyyz_xxyzzz, g_0_x_yyyyyz_xxzzz, g_0_x_yyyyyz_xyyyy, g_0_x_yyyyyz_xyyyyy, g_0_x_yyyyyz_xyyyyz, g_0_x_yyyyyz_xyyyz, g_0_x_yyyyyz_xyyyzz, g_0_x_yyyyyz_xyyzz, g_0_x_yyyyyz_xyyzzz, g_0_x_yyyyyz_xyzzz, g_0_x_yyyyyz_xyzzzz, g_0_x_yyyyyz_xzzzz, g_0_x_yyyyyz_yyyyy, g_0_x_yyyyyz_yyyyyy, g_0_x_yyyyyz_yyyyyz, g_0_x_yyyyyz_yyyyz, g_0_x_yyyyyz_yyyyzz, g_0_x_yyyyyz_yyyzz, g_0_x_yyyyyz_yyyzzz, g_0_x_yyyyyz_yyzzz, g_0_x_yyyyyz_yyzzzz, g_0_x_yyyyyz_yzzzz, g_0_x_yyyyyz_yzzzzz, g_0_x_yyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyyyyyz_xxxxx[k] = -g_0_x_yyyyyz_xxxxx[k] * ab_y + g_0_x_yyyyyz_xxxxxy[k];

                g_0_x_yyyyyyz_xxxxy[k] = -g_0_x_yyyyyz_xxxxy[k] * ab_y + g_0_x_yyyyyz_xxxxyy[k];

                g_0_x_yyyyyyz_xxxxz[k] = -g_0_x_yyyyyz_xxxxz[k] * ab_y + g_0_x_yyyyyz_xxxxyz[k];

                g_0_x_yyyyyyz_xxxyy[k] = -g_0_x_yyyyyz_xxxyy[k] * ab_y + g_0_x_yyyyyz_xxxyyy[k];

                g_0_x_yyyyyyz_xxxyz[k] = -g_0_x_yyyyyz_xxxyz[k] * ab_y + g_0_x_yyyyyz_xxxyyz[k];

                g_0_x_yyyyyyz_xxxzz[k] = -g_0_x_yyyyyz_xxxzz[k] * ab_y + g_0_x_yyyyyz_xxxyzz[k];

                g_0_x_yyyyyyz_xxyyy[k] = -g_0_x_yyyyyz_xxyyy[k] * ab_y + g_0_x_yyyyyz_xxyyyy[k];

                g_0_x_yyyyyyz_xxyyz[k] = -g_0_x_yyyyyz_xxyyz[k] * ab_y + g_0_x_yyyyyz_xxyyyz[k];

                g_0_x_yyyyyyz_xxyzz[k] = -g_0_x_yyyyyz_xxyzz[k] * ab_y + g_0_x_yyyyyz_xxyyzz[k];

                g_0_x_yyyyyyz_xxzzz[k] = -g_0_x_yyyyyz_xxzzz[k] * ab_y + g_0_x_yyyyyz_xxyzzz[k];

                g_0_x_yyyyyyz_xyyyy[k] = -g_0_x_yyyyyz_xyyyy[k] * ab_y + g_0_x_yyyyyz_xyyyyy[k];

                g_0_x_yyyyyyz_xyyyz[k] = -g_0_x_yyyyyz_xyyyz[k] * ab_y + g_0_x_yyyyyz_xyyyyz[k];

                g_0_x_yyyyyyz_xyyzz[k] = -g_0_x_yyyyyz_xyyzz[k] * ab_y + g_0_x_yyyyyz_xyyyzz[k];

                g_0_x_yyyyyyz_xyzzz[k] = -g_0_x_yyyyyz_xyzzz[k] * ab_y + g_0_x_yyyyyz_xyyzzz[k];

                g_0_x_yyyyyyz_xzzzz[k] = -g_0_x_yyyyyz_xzzzz[k] * ab_y + g_0_x_yyyyyz_xyzzzz[k];

                g_0_x_yyyyyyz_yyyyy[k] = -g_0_x_yyyyyz_yyyyy[k] * ab_y + g_0_x_yyyyyz_yyyyyy[k];

                g_0_x_yyyyyyz_yyyyz[k] = -g_0_x_yyyyyz_yyyyz[k] * ab_y + g_0_x_yyyyyz_yyyyyz[k];

                g_0_x_yyyyyyz_yyyzz[k] = -g_0_x_yyyyyz_yyyzz[k] * ab_y + g_0_x_yyyyyz_yyyyzz[k];

                g_0_x_yyyyyyz_yyzzz[k] = -g_0_x_yyyyyz_yyzzz[k] * ab_y + g_0_x_yyyyyz_yyyzzz[k];

                g_0_x_yyyyyyz_yzzzz[k] = -g_0_x_yyyyyz_yzzzz[k] * ab_y + g_0_x_yyyyyz_yyzzzz[k];

                g_0_x_yyyyyyz_zzzzz[k] = -g_0_x_yyyyyz_zzzzz[k] * ab_y + g_0_x_yyyyyz_yzzzzz[k];
            }

            /// Set up 630-651 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 630 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 631 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 632 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 633 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 634 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 635 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 636 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 637 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 638 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 639 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 640 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 641 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 642 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 643 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 644 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 645 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 646 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 647 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 648 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 649 * ccomps * dcomps);

            auto g_0_x_yyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 650 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyyyyzz_xxxxx, g_0_x_yyyyyzz_xxxxy, g_0_x_yyyyyzz_xxxxz, g_0_x_yyyyyzz_xxxyy, g_0_x_yyyyyzz_xxxyz, g_0_x_yyyyyzz_xxxzz, g_0_x_yyyyyzz_xxyyy, g_0_x_yyyyyzz_xxyyz, g_0_x_yyyyyzz_xxyzz, g_0_x_yyyyyzz_xxzzz, g_0_x_yyyyyzz_xyyyy, g_0_x_yyyyyzz_xyyyz, g_0_x_yyyyyzz_xyyzz, g_0_x_yyyyyzz_xyzzz, g_0_x_yyyyyzz_xzzzz, g_0_x_yyyyyzz_yyyyy, g_0_x_yyyyyzz_yyyyz, g_0_x_yyyyyzz_yyyzz, g_0_x_yyyyyzz_yyzzz, g_0_x_yyyyyzz_yzzzz, g_0_x_yyyyyzz_zzzzz, g_0_x_yyyyzz_xxxxx, g_0_x_yyyyzz_xxxxxy, g_0_x_yyyyzz_xxxxy, g_0_x_yyyyzz_xxxxyy, g_0_x_yyyyzz_xxxxyz, g_0_x_yyyyzz_xxxxz, g_0_x_yyyyzz_xxxyy, g_0_x_yyyyzz_xxxyyy, g_0_x_yyyyzz_xxxyyz, g_0_x_yyyyzz_xxxyz, g_0_x_yyyyzz_xxxyzz, g_0_x_yyyyzz_xxxzz, g_0_x_yyyyzz_xxyyy, g_0_x_yyyyzz_xxyyyy, g_0_x_yyyyzz_xxyyyz, g_0_x_yyyyzz_xxyyz, g_0_x_yyyyzz_xxyyzz, g_0_x_yyyyzz_xxyzz, g_0_x_yyyyzz_xxyzzz, g_0_x_yyyyzz_xxzzz, g_0_x_yyyyzz_xyyyy, g_0_x_yyyyzz_xyyyyy, g_0_x_yyyyzz_xyyyyz, g_0_x_yyyyzz_xyyyz, g_0_x_yyyyzz_xyyyzz, g_0_x_yyyyzz_xyyzz, g_0_x_yyyyzz_xyyzzz, g_0_x_yyyyzz_xyzzz, g_0_x_yyyyzz_xyzzzz, g_0_x_yyyyzz_xzzzz, g_0_x_yyyyzz_yyyyy, g_0_x_yyyyzz_yyyyyy, g_0_x_yyyyzz_yyyyyz, g_0_x_yyyyzz_yyyyz, g_0_x_yyyyzz_yyyyzz, g_0_x_yyyyzz_yyyzz, g_0_x_yyyyzz_yyyzzz, g_0_x_yyyyzz_yyzzz, g_0_x_yyyyzz_yyzzzz, g_0_x_yyyyzz_yzzzz, g_0_x_yyyyzz_yzzzzz, g_0_x_yyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyyyyzz_xxxxx[k] = -g_0_x_yyyyzz_xxxxx[k] * ab_y + g_0_x_yyyyzz_xxxxxy[k];

                g_0_x_yyyyyzz_xxxxy[k] = -g_0_x_yyyyzz_xxxxy[k] * ab_y + g_0_x_yyyyzz_xxxxyy[k];

                g_0_x_yyyyyzz_xxxxz[k] = -g_0_x_yyyyzz_xxxxz[k] * ab_y + g_0_x_yyyyzz_xxxxyz[k];

                g_0_x_yyyyyzz_xxxyy[k] = -g_0_x_yyyyzz_xxxyy[k] * ab_y + g_0_x_yyyyzz_xxxyyy[k];

                g_0_x_yyyyyzz_xxxyz[k] = -g_0_x_yyyyzz_xxxyz[k] * ab_y + g_0_x_yyyyzz_xxxyyz[k];

                g_0_x_yyyyyzz_xxxzz[k] = -g_0_x_yyyyzz_xxxzz[k] * ab_y + g_0_x_yyyyzz_xxxyzz[k];

                g_0_x_yyyyyzz_xxyyy[k] = -g_0_x_yyyyzz_xxyyy[k] * ab_y + g_0_x_yyyyzz_xxyyyy[k];

                g_0_x_yyyyyzz_xxyyz[k] = -g_0_x_yyyyzz_xxyyz[k] * ab_y + g_0_x_yyyyzz_xxyyyz[k];

                g_0_x_yyyyyzz_xxyzz[k] = -g_0_x_yyyyzz_xxyzz[k] * ab_y + g_0_x_yyyyzz_xxyyzz[k];

                g_0_x_yyyyyzz_xxzzz[k] = -g_0_x_yyyyzz_xxzzz[k] * ab_y + g_0_x_yyyyzz_xxyzzz[k];

                g_0_x_yyyyyzz_xyyyy[k] = -g_0_x_yyyyzz_xyyyy[k] * ab_y + g_0_x_yyyyzz_xyyyyy[k];

                g_0_x_yyyyyzz_xyyyz[k] = -g_0_x_yyyyzz_xyyyz[k] * ab_y + g_0_x_yyyyzz_xyyyyz[k];

                g_0_x_yyyyyzz_xyyzz[k] = -g_0_x_yyyyzz_xyyzz[k] * ab_y + g_0_x_yyyyzz_xyyyzz[k];

                g_0_x_yyyyyzz_xyzzz[k] = -g_0_x_yyyyzz_xyzzz[k] * ab_y + g_0_x_yyyyzz_xyyzzz[k];

                g_0_x_yyyyyzz_xzzzz[k] = -g_0_x_yyyyzz_xzzzz[k] * ab_y + g_0_x_yyyyzz_xyzzzz[k];

                g_0_x_yyyyyzz_yyyyy[k] = -g_0_x_yyyyzz_yyyyy[k] * ab_y + g_0_x_yyyyzz_yyyyyy[k];

                g_0_x_yyyyyzz_yyyyz[k] = -g_0_x_yyyyzz_yyyyz[k] * ab_y + g_0_x_yyyyzz_yyyyyz[k];

                g_0_x_yyyyyzz_yyyzz[k] = -g_0_x_yyyyzz_yyyzz[k] * ab_y + g_0_x_yyyyzz_yyyyzz[k];

                g_0_x_yyyyyzz_yyzzz[k] = -g_0_x_yyyyzz_yyzzz[k] * ab_y + g_0_x_yyyyzz_yyyzzz[k];

                g_0_x_yyyyyzz_yzzzz[k] = -g_0_x_yyyyzz_yzzzz[k] * ab_y + g_0_x_yyyyzz_yyzzzz[k];

                g_0_x_yyyyyzz_zzzzz[k] = -g_0_x_yyyyzz_zzzzz[k] * ab_y + g_0_x_yyyyzz_yzzzzz[k];
            }

            /// Set up 651-672 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 651 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 652 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 653 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 654 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 655 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 656 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 657 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 658 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 659 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 660 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 661 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 662 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 663 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 664 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 665 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 666 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 667 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 668 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 669 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 670 * ccomps * dcomps);

            auto g_0_x_yyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 671 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyyyzzz_xxxxx, g_0_x_yyyyzzz_xxxxy, g_0_x_yyyyzzz_xxxxz, g_0_x_yyyyzzz_xxxyy, g_0_x_yyyyzzz_xxxyz, g_0_x_yyyyzzz_xxxzz, g_0_x_yyyyzzz_xxyyy, g_0_x_yyyyzzz_xxyyz, g_0_x_yyyyzzz_xxyzz, g_0_x_yyyyzzz_xxzzz, g_0_x_yyyyzzz_xyyyy, g_0_x_yyyyzzz_xyyyz, g_0_x_yyyyzzz_xyyzz, g_0_x_yyyyzzz_xyzzz, g_0_x_yyyyzzz_xzzzz, g_0_x_yyyyzzz_yyyyy, g_0_x_yyyyzzz_yyyyz, g_0_x_yyyyzzz_yyyzz, g_0_x_yyyyzzz_yyzzz, g_0_x_yyyyzzz_yzzzz, g_0_x_yyyyzzz_zzzzz, g_0_x_yyyzzz_xxxxx, g_0_x_yyyzzz_xxxxxy, g_0_x_yyyzzz_xxxxy, g_0_x_yyyzzz_xxxxyy, g_0_x_yyyzzz_xxxxyz, g_0_x_yyyzzz_xxxxz, g_0_x_yyyzzz_xxxyy, g_0_x_yyyzzz_xxxyyy, g_0_x_yyyzzz_xxxyyz, g_0_x_yyyzzz_xxxyz, g_0_x_yyyzzz_xxxyzz, g_0_x_yyyzzz_xxxzz, g_0_x_yyyzzz_xxyyy, g_0_x_yyyzzz_xxyyyy, g_0_x_yyyzzz_xxyyyz, g_0_x_yyyzzz_xxyyz, g_0_x_yyyzzz_xxyyzz, g_0_x_yyyzzz_xxyzz, g_0_x_yyyzzz_xxyzzz, g_0_x_yyyzzz_xxzzz, g_0_x_yyyzzz_xyyyy, g_0_x_yyyzzz_xyyyyy, g_0_x_yyyzzz_xyyyyz, g_0_x_yyyzzz_xyyyz, g_0_x_yyyzzz_xyyyzz, g_0_x_yyyzzz_xyyzz, g_0_x_yyyzzz_xyyzzz, g_0_x_yyyzzz_xyzzz, g_0_x_yyyzzz_xyzzzz, g_0_x_yyyzzz_xzzzz, g_0_x_yyyzzz_yyyyy, g_0_x_yyyzzz_yyyyyy, g_0_x_yyyzzz_yyyyyz, g_0_x_yyyzzz_yyyyz, g_0_x_yyyzzz_yyyyzz, g_0_x_yyyzzz_yyyzz, g_0_x_yyyzzz_yyyzzz, g_0_x_yyyzzz_yyzzz, g_0_x_yyyzzz_yyzzzz, g_0_x_yyyzzz_yzzzz, g_0_x_yyyzzz_yzzzzz, g_0_x_yyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyyyzzz_xxxxx[k] = -g_0_x_yyyzzz_xxxxx[k] * ab_y + g_0_x_yyyzzz_xxxxxy[k];

                g_0_x_yyyyzzz_xxxxy[k] = -g_0_x_yyyzzz_xxxxy[k] * ab_y + g_0_x_yyyzzz_xxxxyy[k];

                g_0_x_yyyyzzz_xxxxz[k] = -g_0_x_yyyzzz_xxxxz[k] * ab_y + g_0_x_yyyzzz_xxxxyz[k];

                g_0_x_yyyyzzz_xxxyy[k] = -g_0_x_yyyzzz_xxxyy[k] * ab_y + g_0_x_yyyzzz_xxxyyy[k];

                g_0_x_yyyyzzz_xxxyz[k] = -g_0_x_yyyzzz_xxxyz[k] * ab_y + g_0_x_yyyzzz_xxxyyz[k];

                g_0_x_yyyyzzz_xxxzz[k] = -g_0_x_yyyzzz_xxxzz[k] * ab_y + g_0_x_yyyzzz_xxxyzz[k];

                g_0_x_yyyyzzz_xxyyy[k] = -g_0_x_yyyzzz_xxyyy[k] * ab_y + g_0_x_yyyzzz_xxyyyy[k];

                g_0_x_yyyyzzz_xxyyz[k] = -g_0_x_yyyzzz_xxyyz[k] * ab_y + g_0_x_yyyzzz_xxyyyz[k];

                g_0_x_yyyyzzz_xxyzz[k] = -g_0_x_yyyzzz_xxyzz[k] * ab_y + g_0_x_yyyzzz_xxyyzz[k];

                g_0_x_yyyyzzz_xxzzz[k] = -g_0_x_yyyzzz_xxzzz[k] * ab_y + g_0_x_yyyzzz_xxyzzz[k];

                g_0_x_yyyyzzz_xyyyy[k] = -g_0_x_yyyzzz_xyyyy[k] * ab_y + g_0_x_yyyzzz_xyyyyy[k];

                g_0_x_yyyyzzz_xyyyz[k] = -g_0_x_yyyzzz_xyyyz[k] * ab_y + g_0_x_yyyzzz_xyyyyz[k];

                g_0_x_yyyyzzz_xyyzz[k] = -g_0_x_yyyzzz_xyyzz[k] * ab_y + g_0_x_yyyzzz_xyyyzz[k];

                g_0_x_yyyyzzz_xyzzz[k] = -g_0_x_yyyzzz_xyzzz[k] * ab_y + g_0_x_yyyzzz_xyyzzz[k];

                g_0_x_yyyyzzz_xzzzz[k] = -g_0_x_yyyzzz_xzzzz[k] * ab_y + g_0_x_yyyzzz_xyzzzz[k];

                g_0_x_yyyyzzz_yyyyy[k] = -g_0_x_yyyzzz_yyyyy[k] * ab_y + g_0_x_yyyzzz_yyyyyy[k];

                g_0_x_yyyyzzz_yyyyz[k] = -g_0_x_yyyzzz_yyyyz[k] * ab_y + g_0_x_yyyzzz_yyyyyz[k];

                g_0_x_yyyyzzz_yyyzz[k] = -g_0_x_yyyzzz_yyyzz[k] * ab_y + g_0_x_yyyzzz_yyyyzz[k];

                g_0_x_yyyyzzz_yyzzz[k] = -g_0_x_yyyzzz_yyzzz[k] * ab_y + g_0_x_yyyzzz_yyyzzz[k];

                g_0_x_yyyyzzz_yzzzz[k] = -g_0_x_yyyzzz_yzzzz[k] * ab_y + g_0_x_yyyzzz_yyzzzz[k];

                g_0_x_yyyyzzz_zzzzz[k] = -g_0_x_yyyzzz_zzzzz[k] * ab_y + g_0_x_yyyzzz_yzzzzz[k];
            }

            /// Set up 672-693 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 672 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 673 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 674 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 675 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 676 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 677 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 678 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 679 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 680 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 681 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 682 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 683 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 684 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 685 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 686 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 687 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 688 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 689 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 690 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 691 * ccomps * dcomps);

            auto g_0_x_yyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 692 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyyzzzz_xxxxx, g_0_x_yyyzzzz_xxxxy, g_0_x_yyyzzzz_xxxxz, g_0_x_yyyzzzz_xxxyy, g_0_x_yyyzzzz_xxxyz, g_0_x_yyyzzzz_xxxzz, g_0_x_yyyzzzz_xxyyy, g_0_x_yyyzzzz_xxyyz, g_0_x_yyyzzzz_xxyzz, g_0_x_yyyzzzz_xxzzz, g_0_x_yyyzzzz_xyyyy, g_0_x_yyyzzzz_xyyyz, g_0_x_yyyzzzz_xyyzz, g_0_x_yyyzzzz_xyzzz, g_0_x_yyyzzzz_xzzzz, g_0_x_yyyzzzz_yyyyy, g_0_x_yyyzzzz_yyyyz, g_0_x_yyyzzzz_yyyzz, g_0_x_yyyzzzz_yyzzz, g_0_x_yyyzzzz_yzzzz, g_0_x_yyyzzzz_zzzzz, g_0_x_yyzzzz_xxxxx, g_0_x_yyzzzz_xxxxxy, g_0_x_yyzzzz_xxxxy, g_0_x_yyzzzz_xxxxyy, g_0_x_yyzzzz_xxxxyz, g_0_x_yyzzzz_xxxxz, g_0_x_yyzzzz_xxxyy, g_0_x_yyzzzz_xxxyyy, g_0_x_yyzzzz_xxxyyz, g_0_x_yyzzzz_xxxyz, g_0_x_yyzzzz_xxxyzz, g_0_x_yyzzzz_xxxzz, g_0_x_yyzzzz_xxyyy, g_0_x_yyzzzz_xxyyyy, g_0_x_yyzzzz_xxyyyz, g_0_x_yyzzzz_xxyyz, g_0_x_yyzzzz_xxyyzz, g_0_x_yyzzzz_xxyzz, g_0_x_yyzzzz_xxyzzz, g_0_x_yyzzzz_xxzzz, g_0_x_yyzzzz_xyyyy, g_0_x_yyzzzz_xyyyyy, g_0_x_yyzzzz_xyyyyz, g_0_x_yyzzzz_xyyyz, g_0_x_yyzzzz_xyyyzz, g_0_x_yyzzzz_xyyzz, g_0_x_yyzzzz_xyyzzz, g_0_x_yyzzzz_xyzzz, g_0_x_yyzzzz_xyzzzz, g_0_x_yyzzzz_xzzzz, g_0_x_yyzzzz_yyyyy, g_0_x_yyzzzz_yyyyyy, g_0_x_yyzzzz_yyyyyz, g_0_x_yyzzzz_yyyyz, g_0_x_yyzzzz_yyyyzz, g_0_x_yyzzzz_yyyzz, g_0_x_yyzzzz_yyyzzz, g_0_x_yyzzzz_yyzzz, g_0_x_yyzzzz_yyzzzz, g_0_x_yyzzzz_yzzzz, g_0_x_yyzzzz_yzzzzz, g_0_x_yyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyyzzzz_xxxxx[k] = -g_0_x_yyzzzz_xxxxx[k] * ab_y + g_0_x_yyzzzz_xxxxxy[k];

                g_0_x_yyyzzzz_xxxxy[k] = -g_0_x_yyzzzz_xxxxy[k] * ab_y + g_0_x_yyzzzz_xxxxyy[k];

                g_0_x_yyyzzzz_xxxxz[k] = -g_0_x_yyzzzz_xxxxz[k] * ab_y + g_0_x_yyzzzz_xxxxyz[k];

                g_0_x_yyyzzzz_xxxyy[k] = -g_0_x_yyzzzz_xxxyy[k] * ab_y + g_0_x_yyzzzz_xxxyyy[k];

                g_0_x_yyyzzzz_xxxyz[k] = -g_0_x_yyzzzz_xxxyz[k] * ab_y + g_0_x_yyzzzz_xxxyyz[k];

                g_0_x_yyyzzzz_xxxzz[k] = -g_0_x_yyzzzz_xxxzz[k] * ab_y + g_0_x_yyzzzz_xxxyzz[k];

                g_0_x_yyyzzzz_xxyyy[k] = -g_0_x_yyzzzz_xxyyy[k] * ab_y + g_0_x_yyzzzz_xxyyyy[k];

                g_0_x_yyyzzzz_xxyyz[k] = -g_0_x_yyzzzz_xxyyz[k] * ab_y + g_0_x_yyzzzz_xxyyyz[k];

                g_0_x_yyyzzzz_xxyzz[k] = -g_0_x_yyzzzz_xxyzz[k] * ab_y + g_0_x_yyzzzz_xxyyzz[k];

                g_0_x_yyyzzzz_xxzzz[k] = -g_0_x_yyzzzz_xxzzz[k] * ab_y + g_0_x_yyzzzz_xxyzzz[k];

                g_0_x_yyyzzzz_xyyyy[k] = -g_0_x_yyzzzz_xyyyy[k] * ab_y + g_0_x_yyzzzz_xyyyyy[k];

                g_0_x_yyyzzzz_xyyyz[k] = -g_0_x_yyzzzz_xyyyz[k] * ab_y + g_0_x_yyzzzz_xyyyyz[k];

                g_0_x_yyyzzzz_xyyzz[k] = -g_0_x_yyzzzz_xyyzz[k] * ab_y + g_0_x_yyzzzz_xyyyzz[k];

                g_0_x_yyyzzzz_xyzzz[k] = -g_0_x_yyzzzz_xyzzz[k] * ab_y + g_0_x_yyzzzz_xyyzzz[k];

                g_0_x_yyyzzzz_xzzzz[k] = -g_0_x_yyzzzz_xzzzz[k] * ab_y + g_0_x_yyzzzz_xyzzzz[k];

                g_0_x_yyyzzzz_yyyyy[k] = -g_0_x_yyzzzz_yyyyy[k] * ab_y + g_0_x_yyzzzz_yyyyyy[k];

                g_0_x_yyyzzzz_yyyyz[k] = -g_0_x_yyzzzz_yyyyz[k] * ab_y + g_0_x_yyzzzz_yyyyyz[k];

                g_0_x_yyyzzzz_yyyzz[k] = -g_0_x_yyzzzz_yyyzz[k] * ab_y + g_0_x_yyzzzz_yyyyzz[k];

                g_0_x_yyyzzzz_yyzzz[k] = -g_0_x_yyzzzz_yyzzz[k] * ab_y + g_0_x_yyzzzz_yyyzzz[k];

                g_0_x_yyyzzzz_yzzzz[k] = -g_0_x_yyzzzz_yzzzz[k] * ab_y + g_0_x_yyzzzz_yyzzzz[k];

                g_0_x_yyyzzzz_zzzzz[k] = -g_0_x_yyzzzz_zzzzz[k] * ab_y + g_0_x_yyzzzz_yzzzzz[k];
            }

            /// Set up 693-714 components of targeted buffer : cbuffer.data(

            auto g_0_x_yyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 693 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 694 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 695 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 696 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 697 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 698 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 699 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 700 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 701 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 702 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 703 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 704 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 705 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 706 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 707 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 708 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 709 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 710 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 711 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 712 * ccomps * dcomps);

            auto g_0_x_yyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 713 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yyzzzzz_xxxxx, g_0_x_yyzzzzz_xxxxy, g_0_x_yyzzzzz_xxxxz, g_0_x_yyzzzzz_xxxyy, g_0_x_yyzzzzz_xxxyz, g_0_x_yyzzzzz_xxxzz, g_0_x_yyzzzzz_xxyyy, g_0_x_yyzzzzz_xxyyz, g_0_x_yyzzzzz_xxyzz, g_0_x_yyzzzzz_xxzzz, g_0_x_yyzzzzz_xyyyy, g_0_x_yyzzzzz_xyyyz, g_0_x_yyzzzzz_xyyzz, g_0_x_yyzzzzz_xyzzz, g_0_x_yyzzzzz_xzzzz, g_0_x_yyzzzzz_yyyyy, g_0_x_yyzzzzz_yyyyz, g_0_x_yyzzzzz_yyyzz, g_0_x_yyzzzzz_yyzzz, g_0_x_yyzzzzz_yzzzz, g_0_x_yyzzzzz_zzzzz, g_0_x_yzzzzz_xxxxx, g_0_x_yzzzzz_xxxxxy, g_0_x_yzzzzz_xxxxy, g_0_x_yzzzzz_xxxxyy, g_0_x_yzzzzz_xxxxyz, g_0_x_yzzzzz_xxxxz, g_0_x_yzzzzz_xxxyy, g_0_x_yzzzzz_xxxyyy, g_0_x_yzzzzz_xxxyyz, g_0_x_yzzzzz_xxxyz, g_0_x_yzzzzz_xxxyzz, g_0_x_yzzzzz_xxxzz, g_0_x_yzzzzz_xxyyy, g_0_x_yzzzzz_xxyyyy, g_0_x_yzzzzz_xxyyyz, g_0_x_yzzzzz_xxyyz, g_0_x_yzzzzz_xxyyzz, g_0_x_yzzzzz_xxyzz, g_0_x_yzzzzz_xxyzzz, g_0_x_yzzzzz_xxzzz, g_0_x_yzzzzz_xyyyy, g_0_x_yzzzzz_xyyyyy, g_0_x_yzzzzz_xyyyyz, g_0_x_yzzzzz_xyyyz, g_0_x_yzzzzz_xyyyzz, g_0_x_yzzzzz_xyyzz, g_0_x_yzzzzz_xyyzzz, g_0_x_yzzzzz_xyzzz, g_0_x_yzzzzz_xyzzzz, g_0_x_yzzzzz_xzzzz, g_0_x_yzzzzz_yyyyy, g_0_x_yzzzzz_yyyyyy, g_0_x_yzzzzz_yyyyyz, g_0_x_yzzzzz_yyyyz, g_0_x_yzzzzz_yyyyzz, g_0_x_yzzzzz_yyyzz, g_0_x_yzzzzz_yyyzzz, g_0_x_yzzzzz_yyzzz, g_0_x_yzzzzz_yyzzzz, g_0_x_yzzzzz_yzzzz, g_0_x_yzzzzz_yzzzzz, g_0_x_yzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yyzzzzz_xxxxx[k] = -g_0_x_yzzzzz_xxxxx[k] * ab_y + g_0_x_yzzzzz_xxxxxy[k];

                g_0_x_yyzzzzz_xxxxy[k] = -g_0_x_yzzzzz_xxxxy[k] * ab_y + g_0_x_yzzzzz_xxxxyy[k];

                g_0_x_yyzzzzz_xxxxz[k] = -g_0_x_yzzzzz_xxxxz[k] * ab_y + g_0_x_yzzzzz_xxxxyz[k];

                g_0_x_yyzzzzz_xxxyy[k] = -g_0_x_yzzzzz_xxxyy[k] * ab_y + g_0_x_yzzzzz_xxxyyy[k];

                g_0_x_yyzzzzz_xxxyz[k] = -g_0_x_yzzzzz_xxxyz[k] * ab_y + g_0_x_yzzzzz_xxxyyz[k];

                g_0_x_yyzzzzz_xxxzz[k] = -g_0_x_yzzzzz_xxxzz[k] * ab_y + g_0_x_yzzzzz_xxxyzz[k];

                g_0_x_yyzzzzz_xxyyy[k] = -g_0_x_yzzzzz_xxyyy[k] * ab_y + g_0_x_yzzzzz_xxyyyy[k];

                g_0_x_yyzzzzz_xxyyz[k] = -g_0_x_yzzzzz_xxyyz[k] * ab_y + g_0_x_yzzzzz_xxyyyz[k];

                g_0_x_yyzzzzz_xxyzz[k] = -g_0_x_yzzzzz_xxyzz[k] * ab_y + g_0_x_yzzzzz_xxyyzz[k];

                g_0_x_yyzzzzz_xxzzz[k] = -g_0_x_yzzzzz_xxzzz[k] * ab_y + g_0_x_yzzzzz_xxyzzz[k];

                g_0_x_yyzzzzz_xyyyy[k] = -g_0_x_yzzzzz_xyyyy[k] * ab_y + g_0_x_yzzzzz_xyyyyy[k];

                g_0_x_yyzzzzz_xyyyz[k] = -g_0_x_yzzzzz_xyyyz[k] * ab_y + g_0_x_yzzzzz_xyyyyz[k];

                g_0_x_yyzzzzz_xyyzz[k] = -g_0_x_yzzzzz_xyyzz[k] * ab_y + g_0_x_yzzzzz_xyyyzz[k];

                g_0_x_yyzzzzz_xyzzz[k] = -g_0_x_yzzzzz_xyzzz[k] * ab_y + g_0_x_yzzzzz_xyyzzz[k];

                g_0_x_yyzzzzz_xzzzz[k] = -g_0_x_yzzzzz_xzzzz[k] * ab_y + g_0_x_yzzzzz_xyzzzz[k];

                g_0_x_yyzzzzz_yyyyy[k] = -g_0_x_yzzzzz_yyyyy[k] * ab_y + g_0_x_yzzzzz_yyyyyy[k];

                g_0_x_yyzzzzz_yyyyz[k] = -g_0_x_yzzzzz_yyyyz[k] * ab_y + g_0_x_yzzzzz_yyyyyz[k];

                g_0_x_yyzzzzz_yyyzz[k] = -g_0_x_yzzzzz_yyyzz[k] * ab_y + g_0_x_yzzzzz_yyyyzz[k];

                g_0_x_yyzzzzz_yyzzz[k] = -g_0_x_yzzzzz_yyzzz[k] * ab_y + g_0_x_yzzzzz_yyyzzz[k];

                g_0_x_yyzzzzz_yzzzz[k] = -g_0_x_yzzzzz_yzzzz[k] * ab_y + g_0_x_yzzzzz_yyzzzz[k];

                g_0_x_yyzzzzz_zzzzz[k] = -g_0_x_yzzzzz_zzzzz[k] * ab_y + g_0_x_yzzzzz_yzzzzz[k];
            }

            /// Set up 714-735 components of targeted buffer : cbuffer.data(

            auto g_0_x_yzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 714 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 715 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 716 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 717 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 718 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 719 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 720 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 721 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 722 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 723 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 724 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 725 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 726 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 727 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 728 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 729 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 730 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 731 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 732 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 733 * ccomps * dcomps);

            auto g_0_x_yzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 734 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_yzzzzzz_xxxxx, g_0_x_yzzzzzz_xxxxy, g_0_x_yzzzzzz_xxxxz, g_0_x_yzzzzzz_xxxyy, g_0_x_yzzzzzz_xxxyz, g_0_x_yzzzzzz_xxxzz, g_0_x_yzzzzzz_xxyyy, g_0_x_yzzzzzz_xxyyz, g_0_x_yzzzzzz_xxyzz, g_0_x_yzzzzzz_xxzzz, g_0_x_yzzzzzz_xyyyy, g_0_x_yzzzzzz_xyyyz, g_0_x_yzzzzzz_xyyzz, g_0_x_yzzzzzz_xyzzz, g_0_x_yzzzzzz_xzzzz, g_0_x_yzzzzzz_yyyyy, g_0_x_yzzzzzz_yyyyz, g_0_x_yzzzzzz_yyyzz, g_0_x_yzzzzzz_yyzzz, g_0_x_yzzzzzz_yzzzz, g_0_x_yzzzzzz_zzzzz, g_0_x_zzzzzz_xxxxx, g_0_x_zzzzzz_xxxxxy, g_0_x_zzzzzz_xxxxy, g_0_x_zzzzzz_xxxxyy, g_0_x_zzzzzz_xxxxyz, g_0_x_zzzzzz_xxxxz, g_0_x_zzzzzz_xxxyy, g_0_x_zzzzzz_xxxyyy, g_0_x_zzzzzz_xxxyyz, g_0_x_zzzzzz_xxxyz, g_0_x_zzzzzz_xxxyzz, g_0_x_zzzzzz_xxxzz, g_0_x_zzzzzz_xxyyy, g_0_x_zzzzzz_xxyyyy, g_0_x_zzzzzz_xxyyyz, g_0_x_zzzzzz_xxyyz, g_0_x_zzzzzz_xxyyzz, g_0_x_zzzzzz_xxyzz, g_0_x_zzzzzz_xxyzzz, g_0_x_zzzzzz_xxzzz, g_0_x_zzzzzz_xyyyy, g_0_x_zzzzzz_xyyyyy, g_0_x_zzzzzz_xyyyyz, g_0_x_zzzzzz_xyyyz, g_0_x_zzzzzz_xyyyzz, g_0_x_zzzzzz_xyyzz, g_0_x_zzzzzz_xyyzzz, g_0_x_zzzzzz_xyzzz, g_0_x_zzzzzz_xyzzzz, g_0_x_zzzzzz_xzzzz, g_0_x_zzzzzz_yyyyy, g_0_x_zzzzzz_yyyyyy, g_0_x_zzzzzz_yyyyyz, g_0_x_zzzzzz_yyyyz, g_0_x_zzzzzz_yyyyzz, g_0_x_zzzzzz_yyyzz, g_0_x_zzzzzz_yyyzzz, g_0_x_zzzzzz_yyzzz, g_0_x_zzzzzz_yyzzzz, g_0_x_zzzzzz_yzzzz, g_0_x_zzzzzz_yzzzzz, g_0_x_zzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_yzzzzzz_xxxxx[k] = -g_0_x_zzzzzz_xxxxx[k] * ab_y + g_0_x_zzzzzz_xxxxxy[k];

                g_0_x_yzzzzzz_xxxxy[k] = -g_0_x_zzzzzz_xxxxy[k] * ab_y + g_0_x_zzzzzz_xxxxyy[k];

                g_0_x_yzzzzzz_xxxxz[k] = -g_0_x_zzzzzz_xxxxz[k] * ab_y + g_0_x_zzzzzz_xxxxyz[k];

                g_0_x_yzzzzzz_xxxyy[k] = -g_0_x_zzzzzz_xxxyy[k] * ab_y + g_0_x_zzzzzz_xxxyyy[k];

                g_0_x_yzzzzzz_xxxyz[k] = -g_0_x_zzzzzz_xxxyz[k] * ab_y + g_0_x_zzzzzz_xxxyyz[k];

                g_0_x_yzzzzzz_xxxzz[k] = -g_0_x_zzzzzz_xxxzz[k] * ab_y + g_0_x_zzzzzz_xxxyzz[k];

                g_0_x_yzzzzzz_xxyyy[k] = -g_0_x_zzzzzz_xxyyy[k] * ab_y + g_0_x_zzzzzz_xxyyyy[k];

                g_0_x_yzzzzzz_xxyyz[k] = -g_0_x_zzzzzz_xxyyz[k] * ab_y + g_0_x_zzzzzz_xxyyyz[k];

                g_0_x_yzzzzzz_xxyzz[k] = -g_0_x_zzzzzz_xxyzz[k] * ab_y + g_0_x_zzzzzz_xxyyzz[k];

                g_0_x_yzzzzzz_xxzzz[k] = -g_0_x_zzzzzz_xxzzz[k] * ab_y + g_0_x_zzzzzz_xxyzzz[k];

                g_0_x_yzzzzzz_xyyyy[k] = -g_0_x_zzzzzz_xyyyy[k] * ab_y + g_0_x_zzzzzz_xyyyyy[k];

                g_0_x_yzzzzzz_xyyyz[k] = -g_0_x_zzzzzz_xyyyz[k] * ab_y + g_0_x_zzzzzz_xyyyyz[k];

                g_0_x_yzzzzzz_xyyzz[k] = -g_0_x_zzzzzz_xyyzz[k] * ab_y + g_0_x_zzzzzz_xyyyzz[k];

                g_0_x_yzzzzzz_xyzzz[k] = -g_0_x_zzzzzz_xyzzz[k] * ab_y + g_0_x_zzzzzz_xyyzzz[k];

                g_0_x_yzzzzzz_xzzzz[k] = -g_0_x_zzzzzz_xzzzz[k] * ab_y + g_0_x_zzzzzz_xyzzzz[k];

                g_0_x_yzzzzzz_yyyyy[k] = -g_0_x_zzzzzz_yyyyy[k] * ab_y + g_0_x_zzzzzz_yyyyyy[k];

                g_0_x_yzzzzzz_yyyyz[k] = -g_0_x_zzzzzz_yyyyz[k] * ab_y + g_0_x_zzzzzz_yyyyyz[k];

                g_0_x_yzzzzzz_yyyzz[k] = -g_0_x_zzzzzz_yyyzz[k] * ab_y + g_0_x_zzzzzz_yyyyzz[k];

                g_0_x_yzzzzzz_yyzzz[k] = -g_0_x_zzzzzz_yyzzz[k] * ab_y + g_0_x_zzzzzz_yyyzzz[k];

                g_0_x_yzzzzzz_yzzzz[k] = -g_0_x_zzzzzz_yzzzz[k] * ab_y + g_0_x_zzzzzz_yyzzzz[k];

                g_0_x_yzzzzzz_zzzzz[k] = -g_0_x_zzzzzz_zzzzz[k] * ab_y + g_0_x_zzzzzz_yzzzzz[k];
            }

            /// Set up 735-756 components of targeted buffer : cbuffer.data(

            auto g_0_x_zzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 735 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 736 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 737 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 738 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 739 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 740 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 741 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 742 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 743 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 744 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 745 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 746 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 747 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 748 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 749 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 750 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 751 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 752 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 753 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 754 * ccomps * dcomps);

            auto g_0_x_zzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 755 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_x_zzzzzz_xxxxx, g_0_x_zzzzzz_xxxxxz, g_0_x_zzzzzz_xxxxy, g_0_x_zzzzzz_xxxxyz, g_0_x_zzzzzz_xxxxz, g_0_x_zzzzzz_xxxxzz, g_0_x_zzzzzz_xxxyy, g_0_x_zzzzzz_xxxyyz, g_0_x_zzzzzz_xxxyz, g_0_x_zzzzzz_xxxyzz, g_0_x_zzzzzz_xxxzz, g_0_x_zzzzzz_xxxzzz, g_0_x_zzzzzz_xxyyy, g_0_x_zzzzzz_xxyyyz, g_0_x_zzzzzz_xxyyz, g_0_x_zzzzzz_xxyyzz, g_0_x_zzzzzz_xxyzz, g_0_x_zzzzzz_xxyzzz, g_0_x_zzzzzz_xxzzz, g_0_x_zzzzzz_xxzzzz, g_0_x_zzzzzz_xyyyy, g_0_x_zzzzzz_xyyyyz, g_0_x_zzzzzz_xyyyz, g_0_x_zzzzzz_xyyyzz, g_0_x_zzzzzz_xyyzz, g_0_x_zzzzzz_xyyzzz, g_0_x_zzzzzz_xyzzz, g_0_x_zzzzzz_xyzzzz, g_0_x_zzzzzz_xzzzz, g_0_x_zzzzzz_xzzzzz, g_0_x_zzzzzz_yyyyy, g_0_x_zzzzzz_yyyyyz, g_0_x_zzzzzz_yyyyz, g_0_x_zzzzzz_yyyyzz, g_0_x_zzzzzz_yyyzz, g_0_x_zzzzzz_yyyzzz, g_0_x_zzzzzz_yyzzz, g_0_x_zzzzzz_yyzzzz, g_0_x_zzzzzz_yzzzz, g_0_x_zzzzzz_yzzzzz, g_0_x_zzzzzz_zzzzz, g_0_x_zzzzzz_zzzzzz, g_0_x_zzzzzzz_xxxxx, g_0_x_zzzzzzz_xxxxy, g_0_x_zzzzzzz_xxxxz, g_0_x_zzzzzzz_xxxyy, g_0_x_zzzzzzz_xxxyz, g_0_x_zzzzzzz_xxxzz, g_0_x_zzzzzzz_xxyyy, g_0_x_zzzzzzz_xxyyz, g_0_x_zzzzzzz_xxyzz, g_0_x_zzzzzzz_xxzzz, g_0_x_zzzzzzz_xyyyy, g_0_x_zzzzzzz_xyyyz, g_0_x_zzzzzzz_xyyzz, g_0_x_zzzzzzz_xyzzz, g_0_x_zzzzzzz_xzzzz, g_0_x_zzzzzzz_yyyyy, g_0_x_zzzzzzz_yyyyz, g_0_x_zzzzzzz_yyyzz, g_0_x_zzzzzzz_yyzzz, g_0_x_zzzzzzz_yzzzz, g_0_x_zzzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_x_zzzzzzz_xxxxx[k] = -g_0_x_zzzzzz_xxxxx[k] * ab_z + g_0_x_zzzzzz_xxxxxz[k];

                g_0_x_zzzzzzz_xxxxy[k] = -g_0_x_zzzzzz_xxxxy[k] * ab_z + g_0_x_zzzzzz_xxxxyz[k];

                g_0_x_zzzzzzz_xxxxz[k] = -g_0_x_zzzzzz_xxxxz[k] * ab_z + g_0_x_zzzzzz_xxxxzz[k];

                g_0_x_zzzzzzz_xxxyy[k] = -g_0_x_zzzzzz_xxxyy[k] * ab_z + g_0_x_zzzzzz_xxxyyz[k];

                g_0_x_zzzzzzz_xxxyz[k] = -g_0_x_zzzzzz_xxxyz[k] * ab_z + g_0_x_zzzzzz_xxxyzz[k];

                g_0_x_zzzzzzz_xxxzz[k] = -g_0_x_zzzzzz_xxxzz[k] * ab_z + g_0_x_zzzzzz_xxxzzz[k];

                g_0_x_zzzzzzz_xxyyy[k] = -g_0_x_zzzzzz_xxyyy[k] * ab_z + g_0_x_zzzzzz_xxyyyz[k];

                g_0_x_zzzzzzz_xxyyz[k] = -g_0_x_zzzzzz_xxyyz[k] * ab_z + g_0_x_zzzzzz_xxyyzz[k];

                g_0_x_zzzzzzz_xxyzz[k] = -g_0_x_zzzzzz_xxyzz[k] * ab_z + g_0_x_zzzzzz_xxyzzz[k];

                g_0_x_zzzzzzz_xxzzz[k] = -g_0_x_zzzzzz_xxzzz[k] * ab_z + g_0_x_zzzzzz_xxzzzz[k];

                g_0_x_zzzzzzz_xyyyy[k] = -g_0_x_zzzzzz_xyyyy[k] * ab_z + g_0_x_zzzzzz_xyyyyz[k];

                g_0_x_zzzzzzz_xyyyz[k] = -g_0_x_zzzzzz_xyyyz[k] * ab_z + g_0_x_zzzzzz_xyyyzz[k];

                g_0_x_zzzzzzz_xyyzz[k] = -g_0_x_zzzzzz_xyyzz[k] * ab_z + g_0_x_zzzzzz_xyyzzz[k];

                g_0_x_zzzzzzz_xyzzz[k] = -g_0_x_zzzzzz_xyzzz[k] * ab_z + g_0_x_zzzzzz_xyzzzz[k];

                g_0_x_zzzzzzz_xzzzz[k] = -g_0_x_zzzzzz_xzzzz[k] * ab_z + g_0_x_zzzzzz_xzzzzz[k];

                g_0_x_zzzzzzz_yyyyy[k] = -g_0_x_zzzzzz_yyyyy[k] * ab_z + g_0_x_zzzzzz_yyyyyz[k];

                g_0_x_zzzzzzz_yyyyz[k] = -g_0_x_zzzzzz_yyyyz[k] * ab_z + g_0_x_zzzzzz_yyyyzz[k];

                g_0_x_zzzzzzz_yyyzz[k] = -g_0_x_zzzzzz_yyyzz[k] * ab_z + g_0_x_zzzzzz_yyyzzz[k];

                g_0_x_zzzzzzz_yyzzz[k] = -g_0_x_zzzzzz_yyzzz[k] * ab_z + g_0_x_zzzzzz_yyzzzz[k];

                g_0_x_zzzzzzz_yzzzz[k] = -g_0_x_zzzzzz_yzzzz[k] * ab_z + g_0_x_zzzzzz_yzzzzz[k];

                g_0_x_zzzzzzz_zzzzz[k] = -g_0_x_zzzzzz_zzzzz[k] * ab_z + g_0_x_zzzzzz_zzzzzz[k];
            }

            /// Set up 756-777 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxxx_xxxxx = cbuffer.data(kh_geom_01_off + 756 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxxxy = cbuffer.data(kh_geom_01_off + 757 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxxxz = cbuffer.data(kh_geom_01_off + 758 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxxyy = cbuffer.data(kh_geom_01_off + 759 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxxyz = cbuffer.data(kh_geom_01_off + 760 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxxzz = cbuffer.data(kh_geom_01_off + 761 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxyyy = cbuffer.data(kh_geom_01_off + 762 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxyyz = cbuffer.data(kh_geom_01_off + 763 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxyzz = cbuffer.data(kh_geom_01_off + 764 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xxzzz = cbuffer.data(kh_geom_01_off + 765 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xyyyy = cbuffer.data(kh_geom_01_off + 766 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xyyyz = cbuffer.data(kh_geom_01_off + 767 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xyyzz = cbuffer.data(kh_geom_01_off + 768 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xyzzz = cbuffer.data(kh_geom_01_off + 769 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_xzzzz = cbuffer.data(kh_geom_01_off + 770 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_yyyyy = cbuffer.data(kh_geom_01_off + 771 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_yyyyz = cbuffer.data(kh_geom_01_off + 772 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_yyyzz = cbuffer.data(kh_geom_01_off + 773 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_yyzzz = cbuffer.data(kh_geom_01_off + 774 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_yzzzz = cbuffer.data(kh_geom_01_off + 775 * ccomps * dcomps);

            auto g_0_y_xxxxxxx_zzzzz = cbuffer.data(kh_geom_01_off + 776 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxx_xxxxx, g_0_y_xxxxxx_xxxxxx, g_0_y_xxxxxx_xxxxxy, g_0_y_xxxxxx_xxxxxz, g_0_y_xxxxxx_xxxxy, g_0_y_xxxxxx_xxxxyy, g_0_y_xxxxxx_xxxxyz, g_0_y_xxxxxx_xxxxz, g_0_y_xxxxxx_xxxxzz, g_0_y_xxxxxx_xxxyy, g_0_y_xxxxxx_xxxyyy, g_0_y_xxxxxx_xxxyyz, g_0_y_xxxxxx_xxxyz, g_0_y_xxxxxx_xxxyzz, g_0_y_xxxxxx_xxxzz, g_0_y_xxxxxx_xxxzzz, g_0_y_xxxxxx_xxyyy, g_0_y_xxxxxx_xxyyyy, g_0_y_xxxxxx_xxyyyz, g_0_y_xxxxxx_xxyyz, g_0_y_xxxxxx_xxyyzz, g_0_y_xxxxxx_xxyzz, g_0_y_xxxxxx_xxyzzz, g_0_y_xxxxxx_xxzzz, g_0_y_xxxxxx_xxzzzz, g_0_y_xxxxxx_xyyyy, g_0_y_xxxxxx_xyyyyy, g_0_y_xxxxxx_xyyyyz, g_0_y_xxxxxx_xyyyz, g_0_y_xxxxxx_xyyyzz, g_0_y_xxxxxx_xyyzz, g_0_y_xxxxxx_xyyzzz, g_0_y_xxxxxx_xyzzz, g_0_y_xxxxxx_xyzzzz, g_0_y_xxxxxx_xzzzz, g_0_y_xxxxxx_xzzzzz, g_0_y_xxxxxx_yyyyy, g_0_y_xxxxxx_yyyyz, g_0_y_xxxxxx_yyyzz, g_0_y_xxxxxx_yyzzz, g_0_y_xxxxxx_yzzzz, g_0_y_xxxxxx_zzzzz, g_0_y_xxxxxxx_xxxxx, g_0_y_xxxxxxx_xxxxy, g_0_y_xxxxxxx_xxxxz, g_0_y_xxxxxxx_xxxyy, g_0_y_xxxxxxx_xxxyz, g_0_y_xxxxxxx_xxxzz, g_0_y_xxxxxxx_xxyyy, g_0_y_xxxxxxx_xxyyz, g_0_y_xxxxxxx_xxyzz, g_0_y_xxxxxxx_xxzzz, g_0_y_xxxxxxx_xyyyy, g_0_y_xxxxxxx_xyyyz, g_0_y_xxxxxxx_xyyzz, g_0_y_xxxxxxx_xyzzz, g_0_y_xxxxxxx_xzzzz, g_0_y_xxxxxxx_yyyyy, g_0_y_xxxxxxx_yyyyz, g_0_y_xxxxxxx_yyyzz, g_0_y_xxxxxxx_yyzzz, g_0_y_xxxxxxx_yzzzz, g_0_y_xxxxxxx_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxxx_xxxxx[k] = -g_0_y_xxxxxx_xxxxx[k] * ab_x + g_0_y_xxxxxx_xxxxxx[k];

                g_0_y_xxxxxxx_xxxxy[k] = -g_0_y_xxxxxx_xxxxy[k] * ab_x + g_0_y_xxxxxx_xxxxxy[k];

                g_0_y_xxxxxxx_xxxxz[k] = -g_0_y_xxxxxx_xxxxz[k] * ab_x + g_0_y_xxxxxx_xxxxxz[k];

                g_0_y_xxxxxxx_xxxyy[k] = -g_0_y_xxxxxx_xxxyy[k] * ab_x + g_0_y_xxxxxx_xxxxyy[k];

                g_0_y_xxxxxxx_xxxyz[k] = -g_0_y_xxxxxx_xxxyz[k] * ab_x + g_0_y_xxxxxx_xxxxyz[k];

                g_0_y_xxxxxxx_xxxzz[k] = -g_0_y_xxxxxx_xxxzz[k] * ab_x + g_0_y_xxxxxx_xxxxzz[k];

                g_0_y_xxxxxxx_xxyyy[k] = -g_0_y_xxxxxx_xxyyy[k] * ab_x + g_0_y_xxxxxx_xxxyyy[k];

                g_0_y_xxxxxxx_xxyyz[k] = -g_0_y_xxxxxx_xxyyz[k] * ab_x + g_0_y_xxxxxx_xxxyyz[k];

                g_0_y_xxxxxxx_xxyzz[k] = -g_0_y_xxxxxx_xxyzz[k] * ab_x + g_0_y_xxxxxx_xxxyzz[k];

                g_0_y_xxxxxxx_xxzzz[k] = -g_0_y_xxxxxx_xxzzz[k] * ab_x + g_0_y_xxxxxx_xxxzzz[k];

                g_0_y_xxxxxxx_xyyyy[k] = -g_0_y_xxxxxx_xyyyy[k] * ab_x + g_0_y_xxxxxx_xxyyyy[k];

                g_0_y_xxxxxxx_xyyyz[k] = -g_0_y_xxxxxx_xyyyz[k] * ab_x + g_0_y_xxxxxx_xxyyyz[k];

                g_0_y_xxxxxxx_xyyzz[k] = -g_0_y_xxxxxx_xyyzz[k] * ab_x + g_0_y_xxxxxx_xxyyzz[k];

                g_0_y_xxxxxxx_xyzzz[k] = -g_0_y_xxxxxx_xyzzz[k] * ab_x + g_0_y_xxxxxx_xxyzzz[k];

                g_0_y_xxxxxxx_xzzzz[k] = -g_0_y_xxxxxx_xzzzz[k] * ab_x + g_0_y_xxxxxx_xxzzzz[k];

                g_0_y_xxxxxxx_yyyyy[k] = -g_0_y_xxxxxx_yyyyy[k] * ab_x + g_0_y_xxxxxx_xyyyyy[k];

                g_0_y_xxxxxxx_yyyyz[k] = -g_0_y_xxxxxx_yyyyz[k] * ab_x + g_0_y_xxxxxx_xyyyyz[k];

                g_0_y_xxxxxxx_yyyzz[k] = -g_0_y_xxxxxx_yyyzz[k] * ab_x + g_0_y_xxxxxx_xyyyzz[k];

                g_0_y_xxxxxxx_yyzzz[k] = -g_0_y_xxxxxx_yyzzz[k] * ab_x + g_0_y_xxxxxx_xyyzzz[k];

                g_0_y_xxxxxxx_yzzzz[k] = -g_0_y_xxxxxx_yzzzz[k] * ab_x + g_0_y_xxxxxx_xyzzzz[k];

                g_0_y_xxxxxxx_zzzzz[k] = -g_0_y_xxxxxx_zzzzz[k] * ab_x + g_0_y_xxxxxx_xzzzzz[k];
            }

            /// Set up 777-798 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxxy_xxxxx = cbuffer.data(kh_geom_01_off + 777 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxxxy = cbuffer.data(kh_geom_01_off + 778 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxxxz = cbuffer.data(kh_geom_01_off + 779 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxxyy = cbuffer.data(kh_geom_01_off + 780 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxxyz = cbuffer.data(kh_geom_01_off + 781 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxxzz = cbuffer.data(kh_geom_01_off + 782 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxyyy = cbuffer.data(kh_geom_01_off + 783 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxyyz = cbuffer.data(kh_geom_01_off + 784 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxyzz = cbuffer.data(kh_geom_01_off + 785 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xxzzz = cbuffer.data(kh_geom_01_off + 786 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xyyyy = cbuffer.data(kh_geom_01_off + 787 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xyyyz = cbuffer.data(kh_geom_01_off + 788 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xyyzz = cbuffer.data(kh_geom_01_off + 789 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xyzzz = cbuffer.data(kh_geom_01_off + 790 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_xzzzz = cbuffer.data(kh_geom_01_off + 791 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_yyyyy = cbuffer.data(kh_geom_01_off + 792 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_yyyyz = cbuffer.data(kh_geom_01_off + 793 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_yyyzz = cbuffer.data(kh_geom_01_off + 794 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_yyzzz = cbuffer.data(kh_geom_01_off + 795 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_yzzzz = cbuffer.data(kh_geom_01_off + 796 * ccomps * dcomps);

            auto g_0_y_xxxxxxy_zzzzz = cbuffer.data(kh_geom_01_off + 797 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxxy_xxxxx, g_0_y_xxxxxxy_xxxxy, g_0_y_xxxxxxy_xxxxz, g_0_y_xxxxxxy_xxxyy, g_0_y_xxxxxxy_xxxyz, g_0_y_xxxxxxy_xxxzz, g_0_y_xxxxxxy_xxyyy, g_0_y_xxxxxxy_xxyyz, g_0_y_xxxxxxy_xxyzz, g_0_y_xxxxxxy_xxzzz, g_0_y_xxxxxxy_xyyyy, g_0_y_xxxxxxy_xyyyz, g_0_y_xxxxxxy_xyyzz, g_0_y_xxxxxxy_xyzzz, g_0_y_xxxxxxy_xzzzz, g_0_y_xxxxxxy_yyyyy, g_0_y_xxxxxxy_yyyyz, g_0_y_xxxxxxy_yyyzz, g_0_y_xxxxxxy_yyzzz, g_0_y_xxxxxxy_yzzzz, g_0_y_xxxxxxy_zzzzz, g_0_y_xxxxxy_xxxxx, g_0_y_xxxxxy_xxxxxx, g_0_y_xxxxxy_xxxxxy, g_0_y_xxxxxy_xxxxxz, g_0_y_xxxxxy_xxxxy, g_0_y_xxxxxy_xxxxyy, g_0_y_xxxxxy_xxxxyz, g_0_y_xxxxxy_xxxxz, g_0_y_xxxxxy_xxxxzz, g_0_y_xxxxxy_xxxyy, g_0_y_xxxxxy_xxxyyy, g_0_y_xxxxxy_xxxyyz, g_0_y_xxxxxy_xxxyz, g_0_y_xxxxxy_xxxyzz, g_0_y_xxxxxy_xxxzz, g_0_y_xxxxxy_xxxzzz, g_0_y_xxxxxy_xxyyy, g_0_y_xxxxxy_xxyyyy, g_0_y_xxxxxy_xxyyyz, g_0_y_xxxxxy_xxyyz, g_0_y_xxxxxy_xxyyzz, g_0_y_xxxxxy_xxyzz, g_0_y_xxxxxy_xxyzzz, g_0_y_xxxxxy_xxzzz, g_0_y_xxxxxy_xxzzzz, g_0_y_xxxxxy_xyyyy, g_0_y_xxxxxy_xyyyyy, g_0_y_xxxxxy_xyyyyz, g_0_y_xxxxxy_xyyyz, g_0_y_xxxxxy_xyyyzz, g_0_y_xxxxxy_xyyzz, g_0_y_xxxxxy_xyyzzz, g_0_y_xxxxxy_xyzzz, g_0_y_xxxxxy_xyzzzz, g_0_y_xxxxxy_xzzzz, g_0_y_xxxxxy_xzzzzz, g_0_y_xxxxxy_yyyyy, g_0_y_xxxxxy_yyyyz, g_0_y_xxxxxy_yyyzz, g_0_y_xxxxxy_yyzzz, g_0_y_xxxxxy_yzzzz, g_0_y_xxxxxy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxxy_xxxxx[k] = -g_0_y_xxxxxy_xxxxx[k] * ab_x + g_0_y_xxxxxy_xxxxxx[k];

                g_0_y_xxxxxxy_xxxxy[k] = -g_0_y_xxxxxy_xxxxy[k] * ab_x + g_0_y_xxxxxy_xxxxxy[k];

                g_0_y_xxxxxxy_xxxxz[k] = -g_0_y_xxxxxy_xxxxz[k] * ab_x + g_0_y_xxxxxy_xxxxxz[k];

                g_0_y_xxxxxxy_xxxyy[k] = -g_0_y_xxxxxy_xxxyy[k] * ab_x + g_0_y_xxxxxy_xxxxyy[k];

                g_0_y_xxxxxxy_xxxyz[k] = -g_0_y_xxxxxy_xxxyz[k] * ab_x + g_0_y_xxxxxy_xxxxyz[k];

                g_0_y_xxxxxxy_xxxzz[k] = -g_0_y_xxxxxy_xxxzz[k] * ab_x + g_0_y_xxxxxy_xxxxzz[k];

                g_0_y_xxxxxxy_xxyyy[k] = -g_0_y_xxxxxy_xxyyy[k] * ab_x + g_0_y_xxxxxy_xxxyyy[k];

                g_0_y_xxxxxxy_xxyyz[k] = -g_0_y_xxxxxy_xxyyz[k] * ab_x + g_0_y_xxxxxy_xxxyyz[k];

                g_0_y_xxxxxxy_xxyzz[k] = -g_0_y_xxxxxy_xxyzz[k] * ab_x + g_0_y_xxxxxy_xxxyzz[k];

                g_0_y_xxxxxxy_xxzzz[k] = -g_0_y_xxxxxy_xxzzz[k] * ab_x + g_0_y_xxxxxy_xxxzzz[k];

                g_0_y_xxxxxxy_xyyyy[k] = -g_0_y_xxxxxy_xyyyy[k] * ab_x + g_0_y_xxxxxy_xxyyyy[k];

                g_0_y_xxxxxxy_xyyyz[k] = -g_0_y_xxxxxy_xyyyz[k] * ab_x + g_0_y_xxxxxy_xxyyyz[k];

                g_0_y_xxxxxxy_xyyzz[k] = -g_0_y_xxxxxy_xyyzz[k] * ab_x + g_0_y_xxxxxy_xxyyzz[k];

                g_0_y_xxxxxxy_xyzzz[k] = -g_0_y_xxxxxy_xyzzz[k] * ab_x + g_0_y_xxxxxy_xxyzzz[k];

                g_0_y_xxxxxxy_xzzzz[k] = -g_0_y_xxxxxy_xzzzz[k] * ab_x + g_0_y_xxxxxy_xxzzzz[k];

                g_0_y_xxxxxxy_yyyyy[k] = -g_0_y_xxxxxy_yyyyy[k] * ab_x + g_0_y_xxxxxy_xyyyyy[k];

                g_0_y_xxxxxxy_yyyyz[k] = -g_0_y_xxxxxy_yyyyz[k] * ab_x + g_0_y_xxxxxy_xyyyyz[k];

                g_0_y_xxxxxxy_yyyzz[k] = -g_0_y_xxxxxy_yyyzz[k] * ab_x + g_0_y_xxxxxy_xyyyzz[k];

                g_0_y_xxxxxxy_yyzzz[k] = -g_0_y_xxxxxy_yyzzz[k] * ab_x + g_0_y_xxxxxy_xyyzzz[k];

                g_0_y_xxxxxxy_yzzzz[k] = -g_0_y_xxxxxy_yzzzz[k] * ab_x + g_0_y_xxxxxy_xyzzzz[k];

                g_0_y_xxxxxxy_zzzzz[k] = -g_0_y_xxxxxy_zzzzz[k] * ab_x + g_0_y_xxxxxy_xzzzzz[k];
            }

            /// Set up 798-819 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxxz_xxxxx = cbuffer.data(kh_geom_01_off + 798 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxxxy = cbuffer.data(kh_geom_01_off + 799 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxxxz = cbuffer.data(kh_geom_01_off + 800 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxxyy = cbuffer.data(kh_geom_01_off + 801 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxxyz = cbuffer.data(kh_geom_01_off + 802 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxxzz = cbuffer.data(kh_geom_01_off + 803 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxyyy = cbuffer.data(kh_geom_01_off + 804 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxyyz = cbuffer.data(kh_geom_01_off + 805 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxyzz = cbuffer.data(kh_geom_01_off + 806 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xxzzz = cbuffer.data(kh_geom_01_off + 807 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xyyyy = cbuffer.data(kh_geom_01_off + 808 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xyyyz = cbuffer.data(kh_geom_01_off + 809 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xyyzz = cbuffer.data(kh_geom_01_off + 810 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xyzzz = cbuffer.data(kh_geom_01_off + 811 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_xzzzz = cbuffer.data(kh_geom_01_off + 812 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_yyyyy = cbuffer.data(kh_geom_01_off + 813 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_yyyyz = cbuffer.data(kh_geom_01_off + 814 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_yyyzz = cbuffer.data(kh_geom_01_off + 815 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_yyzzz = cbuffer.data(kh_geom_01_off + 816 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_yzzzz = cbuffer.data(kh_geom_01_off + 817 * ccomps * dcomps);

            auto g_0_y_xxxxxxz_zzzzz = cbuffer.data(kh_geom_01_off + 818 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxxz_xxxxx, g_0_y_xxxxxxz_xxxxy, g_0_y_xxxxxxz_xxxxz, g_0_y_xxxxxxz_xxxyy, g_0_y_xxxxxxz_xxxyz, g_0_y_xxxxxxz_xxxzz, g_0_y_xxxxxxz_xxyyy, g_0_y_xxxxxxz_xxyyz, g_0_y_xxxxxxz_xxyzz, g_0_y_xxxxxxz_xxzzz, g_0_y_xxxxxxz_xyyyy, g_0_y_xxxxxxz_xyyyz, g_0_y_xxxxxxz_xyyzz, g_0_y_xxxxxxz_xyzzz, g_0_y_xxxxxxz_xzzzz, g_0_y_xxxxxxz_yyyyy, g_0_y_xxxxxxz_yyyyz, g_0_y_xxxxxxz_yyyzz, g_0_y_xxxxxxz_yyzzz, g_0_y_xxxxxxz_yzzzz, g_0_y_xxxxxxz_zzzzz, g_0_y_xxxxxz_xxxxx, g_0_y_xxxxxz_xxxxxx, g_0_y_xxxxxz_xxxxxy, g_0_y_xxxxxz_xxxxxz, g_0_y_xxxxxz_xxxxy, g_0_y_xxxxxz_xxxxyy, g_0_y_xxxxxz_xxxxyz, g_0_y_xxxxxz_xxxxz, g_0_y_xxxxxz_xxxxzz, g_0_y_xxxxxz_xxxyy, g_0_y_xxxxxz_xxxyyy, g_0_y_xxxxxz_xxxyyz, g_0_y_xxxxxz_xxxyz, g_0_y_xxxxxz_xxxyzz, g_0_y_xxxxxz_xxxzz, g_0_y_xxxxxz_xxxzzz, g_0_y_xxxxxz_xxyyy, g_0_y_xxxxxz_xxyyyy, g_0_y_xxxxxz_xxyyyz, g_0_y_xxxxxz_xxyyz, g_0_y_xxxxxz_xxyyzz, g_0_y_xxxxxz_xxyzz, g_0_y_xxxxxz_xxyzzz, g_0_y_xxxxxz_xxzzz, g_0_y_xxxxxz_xxzzzz, g_0_y_xxxxxz_xyyyy, g_0_y_xxxxxz_xyyyyy, g_0_y_xxxxxz_xyyyyz, g_0_y_xxxxxz_xyyyz, g_0_y_xxxxxz_xyyyzz, g_0_y_xxxxxz_xyyzz, g_0_y_xxxxxz_xyyzzz, g_0_y_xxxxxz_xyzzz, g_0_y_xxxxxz_xyzzzz, g_0_y_xxxxxz_xzzzz, g_0_y_xxxxxz_xzzzzz, g_0_y_xxxxxz_yyyyy, g_0_y_xxxxxz_yyyyz, g_0_y_xxxxxz_yyyzz, g_0_y_xxxxxz_yyzzz, g_0_y_xxxxxz_yzzzz, g_0_y_xxxxxz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxxz_xxxxx[k] = -g_0_y_xxxxxz_xxxxx[k] * ab_x + g_0_y_xxxxxz_xxxxxx[k];

                g_0_y_xxxxxxz_xxxxy[k] = -g_0_y_xxxxxz_xxxxy[k] * ab_x + g_0_y_xxxxxz_xxxxxy[k];

                g_0_y_xxxxxxz_xxxxz[k] = -g_0_y_xxxxxz_xxxxz[k] * ab_x + g_0_y_xxxxxz_xxxxxz[k];

                g_0_y_xxxxxxz_xxxyy[k] = -g_0_y_xxxxxz_xxxyy[k] * ab_x + g_0_y_xxxxxz_xxxxyy[k];

                g_0_y_xxxxxxz_xxxyz[k] = -g_0_y_xxxxxz_xxxyz[k] * ab_x + g_0_y_xxxxxz_xxxxyz[k];

                g_0_y_xxxxxxz_xxxzz[k] = -g_0_y_xxxxxz_xxxzz[k] * ab_x + g_0_y_xxxxxz_xxxxzz[k];

                g_0_y_xxxxxxz_xxyyy[k] = -g_0_y_xxxxxz_xxyyy[k] * ab_x + g_0_y_xxxxxz_xxxyyy[k];

                g_0_y_xxxxxxz_xxyyz[k] = -g_0_y_xxxxxz_xxyyz[k] * ab_x + g_0_y_xxxxxz_xxxyyz[k];

                g_0_y_xxxxxxz_xxyzz[k] = -g_0_y_xxxxxz_xxyzz[k] * ab_x + g_0_y_xxxxxz_xxxyzz[k];

                g_0_y_xxxxxxz_xxzzz[k] = -g_0_y_xxxxxz_xxzzz[k] * ab_x + g_0_y_xxxxxz_xxxzzz[k];

                g_0_y_xxxxxxz_xyyyy[k] = -g_0_y_xxxxxz_xyyyy[k] * ab_x + g_0_y_xxxxxz_xxyyyy[k];

                g_0_y_xxxxxxz_xyyyz[k] = -g_0_y_xxxxxz_xyyyz[k] * ab_x + g_0_y_xxxxxz_xxyyyz[k];

                g_0_y_xxxxxxz_xyyzz[k] = -g_0_y_xxxxxz_xyyzz[k] * ab_x + g_0_y_xxxxxz_xxyyzz[k];

                g_0_y_xxxxxxz_xyzzz[k] = -g_0_y_xxxxxz_xyzzz[k] * ab_x + g_0_y_xxxxxz_xxyzzz[k];

                g_0_y_xxxxxxz_xzzzz[k] = -g_0_y_xxxxxz_xzzzz[k] * ab_x + g_0_y_xxxxxz_xxzzzz[k];

                g_0_y_xxxxxxz_yyyyy[k] = -g_0_y_xxxxxz_yyyyy[k] * ab_x + g_0_y_xxxxxz_xyyyyy[k];

                g_0_y_xxxxxxz_yyyyz[k] = -g_0_y_xxxxxz_yyyyz[k] * ab_x + g_0_y_xxxxxz_xyyyyz[k];

                g_0_y_xxxxxxz_yyyzz[k] = -g_0_y_xxxxxz_yyyzz[k] * ab_x + g_0_y_xxxxxz_xyyyzz[k];

                g_0_y_xxxxxxz_yyzzz[k] = -g_0_y_xxxxxz_yyzzz[k] * ab_x + g_0_y_xxxxxz_xyyzzz[k];

                g_0_y_xxxxxxz_yzzzz[k] = -g_0_y_xxxxxz_yzzzz[k] * ab_x + g_0_y_xxxxxz_xyzzzz[k];

                g_0_y_xxxxxxz_zzzzz[k] = -g_0_y_xxxxxz_zzzzz[k] * ab_x + g_0_y_xxxxxz_xzzzzz[k];
            }

            /// Set up 819-840 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxyy_xxxxx = cbuffer.data(kh_geom_01_off + 819 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxxxy = cbuffer.data(kh_geom_01_off + 820 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxxxz = cbuffer.data(kh_geom_01_off + 821 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxxyy = cbuffer.data(kh_geom_01_off + 822 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxxyz = cbuffer.data(kh_geom_01_off + 823 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxxzz = cbuffer.data(kh_geom_01_off + 824 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxyyy = cbuffer.data(kh_geom_01_off + 825 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxyyz = cbuffer.data(kh_geom_01_off + 826 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxyzz = cbuffer.data(kh_geom_01_off + 827 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xxzzz = cbuffer.data(kh_geom_01_off + 828 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xyyyy = cbuffer.data(kh_geom_01_off + 829 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xyyyz = cbuffer.data(kh_geom_01_off + 830 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xyyzz = cbuffer.data(kh_geom_01_off + 831 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xyzzz = cbuffer.data(kh_geom_01_off + 832 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_xzzzz = cbuffer.data(kh_geom_01_off + 833 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_yyyyy = cbuffer.data(kh_geom_01_off + 834 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_yyyyz = cbuffer.data(kh_geom_01_off + 835 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_yyyzz = cbuffer.data(kh_geom_01_off + 836 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_yyzzz = cbuffer.data(kh_geom_01_off + 837 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_yzzzz = cbuffer.data(kh_geom_01_off + 838 * ccomps * dcomps);

            auto g_0_y_xxxxxyy_zzzzz = cbuffer.data(kh_geom_01_off + 839 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxyy_xxxxx, g_0_y_xxxxxyy_xxxxy, g_0_y_xxxxxyy_xxxxz, g_0_y_xxxxxyy_xxxyy, g_0_y_xxxxxyy_xxxyz, g_0_y_xxxxxyy_xxxzz, g_0_y_xxxxxyy_xxyyy, g_0_y_xxxxxyy_xxyyz, g_0_y_xxxxxyy_xxyzz, g_0_y_xxxxxyy_xxzzz, g_0_y_xxxxxyy_xyyyy, g_0_y_xxxxxyy_xyyyz, g_0_y_xxxxxyy_xyyzz, g_0_y_xxxxxyy_xyzzz, g_0_y_xxxxxyy_xzzzz, g_0_y_xxxxxyy_yyyyy, g_0_y_xxxxxyy_yyyyz, g_0_y_xxxxxyy_yyyzz, g_0_y_xxxxxyy_yyzzz, g_0_y_xxxxxyy_yzzzz, g_0_y_xxxxxyy_zzzzz, g_0_y_xxxxyy_xxxxx, g_0_y_xxxxyy_xxxxxx, g_0_y_xxxxyy_xxxxxy, g_0_y_xxxxyy_xxxxxz, g_0_y_xxxxyy_xxxxy, g_0_y_xxxxyy_xxxxyy, g_0_y_xxxxyy_xxxxyz, g_0_y_xxxxyy_xxxxz, g_0_y_xxxxyy_xxxxzz, g_0_y_xxxxyy_xxxyy, g_0_y_xxxxyy_xxxyyy, g_0_y_xxxxyy_xxxyyz, g_0_y_xxxxyy_xxxyz, g_0_y_xxxxyy_xxxyzz, g_0_y_xxxxyy_xxxzz, g_0_y_xxxxyy_xxxzzz, g_0_y_xxxxyy_xxyyy, g_0_y_xxxxyy_xxyyyy, g_0_y_xxxxyy_xxyyyz, g_0_y_xxxxyy_xxyyz, g_0_y_xxxxyy_xxyyzz, g_0_y_xxxxyy_xxyzz, g_0_y_xxxxyy_xxyzzz, g_0_y_xxxxyy_xxzzz, g_0_y_xxxxyy_xxzzzz, g_0_y_xxxxyy_xyyyy, g_0_y_xxxxyy_xyyyyy, g_0_y_xxxxyy_xyyyyz, g_0_y_xxxxyy_xyyyz, g_0_y_xxxxyy_xyyyzz, g_0_y_xxxxyy_xyyzz, g_0_y_xxxxyy_xyyzzz, g_0_y_xxxxyy_xyzzz, g_0_y_xxxxyy_xyzzzz, g_0_y_xxxxyy_xzzzz, g_0_y_xxxxyy_xzzzzz, g_0_y_xxxxyy_yyyyy, g_0_y_xxxxyy_yyyyz, g_0_y_xxxxyy_yyyzz, g_0_y_xxxxyy_yyzzz, g_0_y_xxxxyy_yzzzz, g_0_y_xxxxyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxyy_xxxxx[k] = -g_0_y_xxxxyy_xxxxx[k] * ab_x + g_0_y_xxxxyy_xxxxxx[k];

                g_0_y_xxxxxyy_xxxxy[k] = -g_0_y_xxxxyy_xxxxy[k] * ab_x + g_0_y_xxxxyy_xxxxxy[k];

                g_0_y_xxxxxyy_xxxxz[k] = -g_0_y_xxxxyy_xxxxz[k] * ab_x + g_0_y_xxxxyy_xxxxxz[k];

                g_0_y_xxxxxyy_xxxyy[k] = -g_0_y_xxxxyy_xxxyy[k] * ab_x + g_0_y_xxxxyy_xxxxyy[k];

                g_0_y_xxxxxyy_xxxyz[k] = -g_0_y_xxxxyy_xxxyz[k] * ab_x + g_0_y_xxxxyy_xxxxyz[k];

                g_0_y_xxxxxyy_xxxzz[k] = -g_0_y_xxxxyy_xxxzz[k] * ab_x + g_0_y_xxxxyy_xxxxzz[k];

                g_0_y_xxxxxyy_xxyyy[k] = -g_0_y_xxxxyy_xxyyy[k] * ab_x + g_0_y_xxxxyy_xxxyyy[k];

                g_0_y_xxxxxyy_xxyyz[k] = -g_0_y_xxxxyy_xxyyz[k] * ab_x + g_0_y_xxxxyy_xxxyyz[k];

                g_0_y_xxxxxyy_xxyzz[k] = -g_0_y_xxxxyy_xxyzz[k] * ab_x + g_0_y_xxxxyy_xxxyzz[k];

                g_0_y_xxxxxyy_xxzzz[k] = -g_0_y_xxxxyy_xxzzz[k] * ab_x + g_0_y_xxxxyy_xxxzzz[k];

                g_0_y_xxxxxyy_xyyyy[k] = -g_0_y_xxxxyy_xyyyy[k] * ab_x + g_0_y_xxxxyy_xxyyyy[k];

                g_0_y_xxxxxyy_xyyyz[k] = -g_0_y_xxxxyy_xyyyz[k] * ab_x + g_0_y_xxxxyy_xxyyyz[k];

                g_0_y_xxxxxyy_xyyzz[k] = -g_0_y_xxxxyy_xyyzz[k] * ab_x + g_0_y_xxxxyy_xxyyzz[k];

                g_0_y_xxxxxyy_xyzzz[k] = -g_0_y_xxxxyy_xyzzz[k] * ab_x + g_0_y_xxxxyy_xxyzzz[k];

                g_0_y_xxxxxyy_xzzzz[k] = -g_0_y_xxxxyy_xzzzz[k] * ab_x + g_0_y_xxxxyy_xxzzzz[k];

                g_0_y_xxxxxyy_yyyyy[k] = -g_0_y_xxxxyy_yyyyy[k] * ab_x + g_0_y_xxxxyy_xyyyyy[k];

                g_0_y_xxxxxyy_yyyyz[k] = -g_0_y_xxxxyy_yyyyz[k] * ab_x + g_0_y_xxxxyy_xyyyyz[k];

                g_0_y_xxxxxyy_yyyzz[k] = -g_0_y_xxxxyy_yyyzz[k] * ab_x + g_0_y_xxxxyy_xyyyzz[k];

                g_0_y_xxxxxyy_yyzzz[k] = -g_0_y_xxxxyy_yyzzz[k] * ab_x + g_0_y_xxxxyy_xyyzzz[k];

                g_0_y_xxxxxyy_yzzzz[k] = -g_0_y_xxxxyy_yzzzz[k] * ab_x + g_0_y_xxxxyy_xyzzzz[k];

                g_0_y_xxxxxyy_zzzzz[k] = -g_0_y_xxxxyy_zzzzz[k] * ab_x + g_0_y_xxxxyy_xzzzzz[k];
            }

            /// Set up 840-861 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxyz_xxxxx = cbuffer.data(kh_geom_01_off + 840 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxxxy = cbuffer.data(kh_geom_01_off + 841 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxxxz = cbuffer.data(kh_geom_01_off + 842 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxxyy = cbuffer.data(kh_geom_01_off + 843 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxxyz = cbuffer.data(kh_geom_01_off + 844 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxxzz = cbuffer.data(kh_geom_01_off + 845 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxyyy = cbuffer.data(kh_geom_01_off + 846 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxyyz = cbuffer.data(kh_geom_01_off + 847 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxyzz = cbuffer.data(kh_geom_01_off + 848 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xxzzz = cbuffer.data(kh_geom_01_off + 849 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xyyyy = cbuffer.data(kh_geom_01_off + 850 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xyyyz = cbuffer.data(kh_geom_01_off + 851 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xyyzz = cbuffer.data(kh_geom_01_off + 852 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xyzzz = cbuffer.data(kh_geom_01_off + 853 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_xzzzz = cbuffer.data(kh_geom_01_off + 854 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_yyyyy = cbuffer.data(kh_geom_01_off + 855 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_yyyyz = cbuffer.data(kh_geom_01_off + 856 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_yyyzz = cbuffer.data(kh_geom_01_off + 857 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_yyzzz = cbuffer.data(kh_geom_01_off + 858 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_yzzzz = cbuffer.data(kh_geom_01_off + 859 * ccomps * dcomps);

            auto g_0_y_xxxxxyz_zzzzz = cbuffer.data(kh_geom_01_off + 860 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxyz_xxxxx, g_0_y_xxxxxyz_xxxxy, g_0_y_xxxxxyz_xxxxz, g_0_y_xxxxxyz_xxxyy, g_0_y_xxxxxyz_xxxyz, g_0_y_xxxxxyz_xxxzz, g_0_y_xxxxxyz_xxyyy, g_0_y_xxxxxyz_xxyyz, g_0_y_xxxxxyz_xxyzz, g_0_y_xxxxxyz_xxzzz, g_0_y_xxxxxyz_xyyyy, g_0_y_xxxxxyz_xyyyz, g_0_y_xxxxxyz_xyyzz, g_0_y_xxxxxyz_xyzzz, g_0_y_xxxxxyz_xzzzz, g_0_y_xxxxxyz_yyyyy, g_0_y_xxxxxyz_yyyyz, g_0_y_xxxxxyz_yyyzz, g_0_y_xxxxxyz_yyzzz, g_0_y_xxxxxyz_yzzzz, g_0_y_xxxxxyz_zzzzz, g_0_y_xxxxyz_xxxxx, g_0_y_xxxxyz_xxxxxx, g_0_y_xxxxyz_xxxxxy, g_0_y_xxxxyz_xxxxxz, g_0_y_xxxxyz_xxxxy, g_0_y_xxxxyz_xxxxyy, g_0_y_xxxxyz_xxxxyz, g_0_y_xxxxyz_xxxxz, g_0_y_xxxxyz_xxxxzz, g_0_y_xxxxyz_xxxyy, g_0_y_xxxxyz_xxxyyy, g_0_y_xxxxyz_xxxyyz, g_0_y_xxxxyz_xxxyz, g_0_y_xxxxyz_xxxyzz, g_0_y_xxxxyz_xxxzz, g_0_y_xxxxyz_xxxzzz, g_0_y_xxxxyz_xxyyy, g_0_y_xxxxyz_xxyyyy, g_0_y_xxxxyz_xxyyyz, g_0_y_xxxxyz_xxyyz, g_0_y_xxxxyz_xxyyzz, g_0_y_xxxxyz_xxyzz, g_0_y_xxxxyz_xxyzzz, g_0_y_xxxxyz_xxzzz, g_0_y_xxxxyz_xxzzzz, g_0_y_xxxxyz_xyyyy, g_0_y_xxxxyz_xyyyyy, g_0_y_xxxxyz_xyyyyz, g_0_y_xxxxyz_xyyyz, g_0_y_xxxxyz_xyyyzz, g_0_y_xxxxyz_xyyzz, g_0_y_xxxxyz_xyyzzz, g_0_y_xxxxyz_xyzzz, g_0_y_xxxxyz_xyzzzz, g_0_y_xxxxyz_xzzzz, g_0_y_xxxxyz_xzzzzz, g_0_y_xxxxyz_yyyyy, g_0_y_xxxxyz_yyyyz, g_0_y_xxxxyz_yyyzz, g_0_y_xxxxyz_yyzzz, g_0_y_xxxxyz_yzzzz, g_0_y_xxxxyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxyz_xxxxx[k] = -g_0_y_xxxxyz_xxxxx[k] * ab_x + g_0_y_xxxxyz_xxxxxx[k];

                g_0_y_xxxxxyz_xxxxy[k] = -g_0_y_xxxxyz_xxxxy[k] * ab_x + g_0_y_xxxxyz_xxxxxy[k];

                g_0_y_xxxxxyz_xxxxz[k] = -g_0_y_xxxxyz_xxxxz[k] * ab_x + g_0_y_xxxxyz_xxxxxz[k];

                g_0_y_xxxxxyz_xxxyy[k] = -g_0_y_xxxxyz_xxxyy[k] * ab_x + g_0_y_xxxxyz_xxxxyy[k];

                g_0_y_xxxxxyz_xxxyz[k] = -g_0_y_xxxxyz_xxxyz[k] * ab_x + g_0_y_xxxxyz_xxxxyz[k];

                g_0_y_xxxxxyz_xxxzz[k] = -g_0_y_xxxxyz_xxxzz[k] * ab_x + g_0_y_xxxxyz_xxxxzz[k];

                g_0_y_xxxxxyz_xxyyy[k] = -g_0_y_xxxxyz_xxyyy[k] * ab_x + g_0_y_xxxxyz_xxxyyy[k];

                g_0_y_xxxxxyz_xxyyz[k] = -g_0_y_xxxxyz_xxyyz[k] * ab_x + g_0_y_xxxxyz_xxxyyz[k];

                g_0_y_xxxxxyz_xxyzz[k] = -g_0_y_xxxxyz_xxyzz[k] * ab_x + g_0_y_xxxxyz_xxxyzz[k];

                g_0_y_xxxxxyz_xxzzz[k] = -g_0_y_xxxxyz_xxzzz[k] * ab_x + g_0_y_xxxxyz_xxxzzz[k];

                g_0_y_xxxxxyz_xyyyy[k] = -g_0_y_xxxxyz_xyyyy[k] * ab_x + g_0_y_xxxxyz_xxyyyy[k];

                g_0_y_xxxxxyz_xyyyz[k] = -g_0_y_xxxxyz_xyyyz[k] * ab_x + g_0_y_xxxxyz_xxyyyz[k];

                g_0_y_xxxxxyz_xyyzz[k] = -g_0_y_xxxxyz_xyyzz[k] * ab_x + g_0_y_xxxxyz_xxyyzz[k];

                g_0_y_xxxxxyz_xyzzz[k] = -g_0_y_xxxxyz_xyzzz[k] * ab_x + g_0_y_xxxxyz_xxyzzz[k];

                g_0_y_xxxxxyz_xzzzz[k] = -g_0_y_xxxxyz_xzzzz[k] * ab_x + g_0_y_xxxxyz_xxzzzz[k];

                g_0_y_xxxxxyz_yyyyy[k] = -g_0_y_xxxxyz_yyyyy[k] * ab_x + g_0_y_xxxxyz_xyyyyy[k];

                g_0_y_xxxxxyz_yyyyz[k] = -g_0_y_xxxxyz_yyyyz[k] * ab_x + g_0_y_xxxxyz_xyyyyz[k];

                g_0_y_xxxxxyz_yyyzz[k] = -g_0_y_xxxxyz_yyyzz[k] * ab_x + g_0_y_xxxxyz_xyyyzz[k];

                g_0_y_xxxxxyz_yyzzz[k] = -g_0_y_xxxxyz_yyzzz[k] * ab_x + g_0_y_xxxxyz_xyyzzz[k];

                g_0_y_xxxxxyz_yzzzz[k] = -g_0_y_xxxxyz_yzzzz[k] * ab_x + g_0_y_xxxxyz_xyzzzz[k];

                g_0_y_xxxxxyz_zzzzz[k] = -g_0_y_xxxxyz_zzzzz[k] * ab_x + g_0_y_xxxxyz_xzzzzz[k];
            }

            /// Set up 861-882 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxxzz_xxxxx = cbuffer.data(kh_geom_01_off + 861 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxxxy = cbuffer.data(kh_geom_01_off + 862 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxxxz = cbuffer.data(kh_geom_01_off + 863 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxxyy = cbuffer.data(kh_geom_01_off + 864 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxxyz = cbuffer.data(kh_geom_01_off + 865 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxxzz = cbuffer.data(kh_geom_01_off + 866 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxyyy = cbuffer.data(kh_geom_01_off + 867 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxyyz = cbuffer.data(kh_geom_01_off + 868 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxyzz = cbuffer.data(kh_geom_01_off + 869 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xxzzz = cbuffer.data(kh_geom_01_off + 870 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xyyyy = cbuffer.data(kh_geom_01_off + 871 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xyyyz = cbuffer.data(kh_geom_01_off + 872 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xyyzz = cbuffer.data(kh_geom_01_off + 873 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xyzzz = cbuffer.data(kh_geom_01_off + 874 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_xzzzz = cbuffer.data(kh_geom_01_off + 875 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_yyyyy = cbuffer.data(kh_geom_01_off + 876 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_yyyyz = cbuffer.data(kh_geom_01_off + 877 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_yyyzz = cbuffer.data(kh_geom_01_off + 878 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_yyzzz = cbuffer.data(kh_geom_01_off + 879 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_yzzzz = cbuffer.data(kh_geom_01_off + 880 * ccomps * dcomps);

            auto g_0_y_xxxxxzz_zzzzz = cbuffer.data(kh_geom_01_off + 881 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxxzz_xxxxx, g_0_y_xxxxxzz_xxxxy, g_0_y_xxxxxzz_xxxxz, g_0_y_xxxxxzz_xxxyy, g_0_y_xxxxxzz_xxxyz, g_0_y_xxxxxzz_xxxzz, g_0_y_xxxxxzz_xxyyy, g_0_y_xxxxxzz_xxyyz, g_0_y_xxxxxzz_xxyzz, g_0_y_xxxxxzz_xxzzz, g_0_y_xxxxxzz_xyyyy, g_0_y_xxxxxzz_xyyyz, g_0_y_xxxxxzz_xyyzz, g_0_y_xxxxxzz_xyzzz, g_0_y_xxxxxzz_xzzzz, g_0_y_xxxxxzz_yyyyy, g_0_y_xxxxxzz_yyyyz, g_0_y_xxxxxzz_yyyzz, g_0_y_xxxxxzz_yyzzz, g_0_y_xxxxxzz_yzzzz, g_0_y_xxxxxzz_zzzzz, g_0_y_xxxxzz_xxxxx, g_0_y_xxxxzz_xxxxxx, g_0_y_xxxxzz_xxxxxy, g_0_y_xxxxzz_xxxxxz, g_0_y_xxxxzz_xxxxy, g_0_y_xxxxzz_xxxxyy, g_0_y_xxxxzz_xxxxyz, g_0_y_xxxxzz_xxxxz, g_0_y_xxxxzz_xxxxzz, g_0_y_xxxxzz_xxxyy, g_0_y_xxxxzz_xxxyyy, g_0_y_xxxxzz_xxxyyz, g_0_y_xxxxzz_xxxyz, g_0_y_xxxxzz_xxxyzz, g_0_y_xxxxzz_xxxzz, g_0_y_xxxxzz_xxxzzz, g_0_y_xxxxzz_xxyyy, g_0_y_xxxxzz_xxyyyy, g_0_y_xxxxzz_xxyyyz, g_0_y_xxxxzz_xxyyz, g_0_y_xxxxzz_xxyyzz, g_0_y_xxxxzz_xxyzz, g_0_y_xxxxzz_xxyzzz, g_0_y_xxxxzz_xxzzz, g_0_y_xxxxzz_xxzzzz, g_0_y_xxxxzz_xyyyy, g_0_y_xxxxzz_xyyyyy, g_0_y_xxxxzz_xyyyyz, g_0_y_xxxxzz_xyyyz, g_0_y_xxxxzz_xyyyzz, g_0_y_xxxxzz_xyyzz, g_0_y_xxxxzz_xyyzzz, g_0_y_xxxxzz_xyzzz, g_0_y_xxxxzz_xyzzzz, g_0_y_xxxxzz_xzzzz, g_0_y_xxxxzz_xzzzzz, g_0_y_xxxxzz_yyyyy, g_0_y_xxxxzz_yyyyz, g_0_y_xxxxzz_yyyzz, g_0_y_xxxxzz_yyzzz, g_0_y_xxxxzz_yzzzz, g_0_y_xxxxzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxxzz_xxxxx[k] = -g_0_y_xxxxzz_xxxxx[k] * ab_x + g_0_y_xxxxzz_xxxxxx[k];

                g_0_y_xxxxxzz_xxxxy[k] = -g_0_y_xxxxzz_xxxxy[k] * ab_x + g_0_y_xxxxzz_xxxxxy[k];

                g_0_y_xxxxxzz_xxxxz[k] = -g_0_y_xxxxzz_xxxxz[k] * ab_x + g_0_y_xxxxzz_xxxxxz[k];

                g_0_y_xxxxxzz_xxxyy[k] = -g_0_y_xxxxzz_xxxyy[k] * ab_x + g_0_y_xxxxzz_xxxxyy[k];

                g_0_y_xxxxxzz_xxxyz[k] = -g_0_y_xxxxzz_xxxyz[k] * ab_x + g_0_y_xxxxzz_xxxxyz[k];

                g_0_y_xxxxxzz_xxxzz[k] = -g_0_y_xxxxzz_xxxzz[k] * ab_x + g_0_y_xxxxzz_xxxxzz[k];

                g_0_y_xxxxxzz_xxyyy[k] = -g_0_y_xxxxzz_xxyyy[k] * ab_x + g_0_y_xxxxzz_xxxyyy[k];

                g_0_y_xxxxxzz_xxyyz[k] = -g_0_y_xxxxzz_xxyyz[k] * ab_x + g_0_y_xxxxzz_xxxyyz[k];

                g_0_y_xxxxxzz_xxyzz[k] = -g_0_y_xxxxzz_xxyzz[k] * ab_x + g_0_y_xxxxzz_xxxyzz[k];

                g_0_y_xxxxxzz_xxzzz[k] = -g_0_y_xxxxzz_xxzzz[k] * ab_x + g_0_y_xxxxzz_xxxzzz[k];

                g_0_y_xxxxxzz_xyyyy[k] = -g_0_y_xxxxzz_xyyyy[k] * ab_x + g_0_y_xxxxzz_xxyyyy[k];

                g_0_y_xxxxxzz_xyyyz[k] = -g_0_y_xxxxzz_xyyyz[k] * ab_x + g_0_y_xxxxzz_xxyyyz[k];

                g_0_y_xxxxxzz_xyyzz[k] = -g_0_y_xxxxzz_xyyzz[k] * ab_x + g_0_y_xxxxzz_xxyyzz[k];

                g_0_y_xxxxxzz_xyzzz[k] = -g_0_y_xxxxzz_xyzzz[k] * ab_x + g_0_y_xxxxzz_xxyzzz[k];

                g_0_y_xxxxxzz_xzzzz[k] = -g_0_y_xxxxzz_xzzzz[k] * ab_x + g_0_y_xxxxzz_xxzzzz[k];

                g_0_y_xxxxxzz_yyyyy[k] = -g_0_y_xxxxzz_yyyyy[k] * ab_x + g_0_y_xxxxzz_xyyyyy[k];

                g_0_y_xxxxxzz_yyyyz[k] = -g_0_y_xxxxzz_yyyyz[k] * ab_x + g_0_y_xxxxzz_xyyyyz[k];

                g_0_y_xxxxxzz_yyyzz[k] = -g_0_y_xxxxzz_yyyzz[k] * ab_x + g_0_y_xxxxzz_xyyyzz[k];

                g_0_y_xxxxxzz_yyzzz[k] = -g_0_y_xxxxzz_yyzzz[k] * ab_x + g_0_y_xxxxzz_xyyzzz[k];

                g_0_y_xxxxxzz_yzzzz[k] = -g_0_y_xxxxzz_yzzzz[k] * ab_x + g_0_y_xxxxzz_xyzzzz[k];

                g_0_y_xxxxxzz_zzzzz[k] = -g_0_y_xxxxzz_zzzzz[k] * ab_x + g_0_y_xxxxzz_xzzzzz[k];
            }

            /// Set up 882-903 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxyyy_xxxxx = cbuffer.data(kh_geom_01_off + 882 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxxxy = cbuffer.data(kh_geom_01_off + 883 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxxxz = cbuffer.data(kh_geom_01_off + 884 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxxyy = cbuffer.data(kh_geom_01_off + 885 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxxyz = cbuffer.data(kh_geom_01_off + 886 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxxzz = cbuffer.data(kh_geom_01_off + 887 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxyyy = cbuffer.data(kh_geom_01_off + 888 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxyyz = cbuffer.data(kh_geom_01_off + 889 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxyzz = cbuffer.data(kh_geom_01_off + 890 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xxzzz = cbuffer.data(kh_geom_01_off + 891 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xyyyy = cbuffer.data(kh_geom_01_off + 892 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xyyyz = cbuffer.data(kh_geom_01_off + 893 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xyyzz = cbuffer.data(kh_geom_01_off + 894 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xyzzz = cbuffer.data(kh_geom_01_off + 895 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_xzzzz = cbuffer.data(kh_geom_01_off + 896 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_yyyyy = cbuffer.data(kh_geom_01_off + 897 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_yyyyz = cbuffer.data(kh_geom_01_off + 898 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_yyyzz = cbuffer.data(kh_geom_01_off + 899 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_yyzzz = cbuffer.data(kh_geom_01_off + 900 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_yzzzz = cbuffer.data(kh_geom_01_off + 901 * ccomps * dcomps);

            auto g_0_y_xxxxyyy_zzzzz = cbuffer.data(kh_geom_01_off + 902 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxyyy_xxxxx, g_0_y_xxxxyyy_xxxxy, g_0_y_xxxxyyy_xxxxz, g_0_y_xxxxyyy_xxxyy, g_0_y_xxxxyyy_xxxyz, g_0_y_xxxxyyy_xxxzz, g_0_y_xxxxyyy_xxyyy, g_0_y_xxxxyyy_xxyyz, g_0_y_xxxxyyy_xxyzz, g_0_y_xxxxyyy_xxzzz, g_0_y_xxxxyyy_xyyyy, g_0_y_xxxxyyy_xyyyz, g_0_y_xxxxyyy_xyyzz, g_0_y_xxxxyyy_xyzzz, g_0_y_xxxxyyy_xzzzz, g_0_y_xxxxyyy_yyyyy, g_0_y_xxxxyyy_yyyyz, g_0_y_xxxxyyy_yyyzz, g_0_y_xxxxyyy_yyzzz, g_0_y_xxxxyyy_yzzzz, g_0_y_xxxxyyy_zzzzz, g_0_y_xxxyyy_xxxxx, g_0_y_xxxyyy_xxxxxx, g_0_y_xxxyyy_xxxxxy, g_0_y_xxxyyy_xxxxxz, g_0_y_xxxyyy_xxxxy, g_0_y_xxxyyy_xxxxyy, g_0_y_xxxyyy_xxxxyz, g_0_y_xxxyyy_xxxxz, g_0_y_xxxyyy_xxxxzz, g_0_y_xxxyyy_xxxyy, g_0_y_xxxyyy_xxxyyy, g_0_y_xxxyyy_xxxyyz, g_0_y_xxxyyy_xxxyz, g_0_y_xxxyyy_xxxyzz, g_0_y_xxxyyy_xxxzz, g_0_y_xxxyyy_xxxzzz, g_0_y_xxxyyy_xxyyy, g_0_y_xxxyyy_xxyyyy, g_0_y_xxxyyy_xxyyyz, g_0_y_xxxyyy_xxyyz, g_0_y_xxxyyy_xxyyzz, g_0_y_xxxyyy_xxyzz, g_0_y_xxxyyy_xxyzzz, g_0_y_xxxyyy_xxzzz, g_0_y_xxxyyy_xxzzzz, g_0_y_xxxyyy_xyyyy, g_0_y_xxxyyy_xyyyyy, g_0_y_xxxyyy_xyyyyz, g_0_y_xxxyyy_xyyyz, g_0_y_xxxyyy_xyyyzz, g_0_y_xxxyyy_xyyzz, g_0_y_xxxyyy_xyyzzz, g_0_y_xxxyyy_xyzzz, g_0_y_xxxyyy_xyzzzz, g_0_y_xxxyyy_xzzzz, g_0_y_xxxyyy_xzzzzz, g_0_y_xxxyyy_yyyyy, g_0_y_xxxyyy_yyyyz, g_0_y_xxxyyy_yyyzz, g_0_y_xxxyyy_yyzzz, g_0_y_xxxyyy_yzzzz, g_0_y_xxxyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxyyy_xxxxx[k] = -g_0_y_xxxyyy_xxxxx[k] * ab_x + g_0_y_xxxyyy_xxxxxx[k];

                g_0_y_xxxxyyy_xxxxy[k] = -g_0_y_xxxyyy_xxxxy[k] * ab_x + g_0_y_xxxyyy_xxxxxy[k];

                g_0_y_xxxxyyy_xxxxz[k] = -g_0_y_xxxyyy_xxxxz[k] * ab_x + g_0_y_xxxyyy_xxxxxz[k];

                g_0_y_xxxxyyy_xxxyy[k] = -g_0_y_xxxyyy_xxxyy[k] * ab_x + g_0_y_xxxyyy_xxxxyy[k];

                g_0_y_xxxxyyy_xxxyz[k] = -g_0_y_xxxyyy_xxxyz[k] * ab_x + g_0_y_xxxyyy_xxxxyz[k];

                g_0_y_xxxxyyy_xxxzz[k] = -g_0_y_xxxyyy_xxxzz[k] * ab_x + g_0_y_xxxyyy_xxxxzz[k];

                g_0_y_xxxxyyy_xxyyy[k] = -g_0_y_xxxyyy_xxyyy[k] * ab_x + g_0_y_xxxyyy_xxxyyy[k];

                g_0_y_xxxxyyy_xxyyz[k] = -g_0_y_xxxyyy_xxyyz[k] * ab_x + g_0_y_xxxyyy_xxxyyz[k];

                g_0_y_xxxxyyy_xxyzz[k] = -g_0_y_xxxyyy_xxyzz[k] * ab_x + g_0_y_xxxyyy_xxxyzz[k];

                g_0_y_xxxxyyy_xxzzz[k] = -g_0_y_xxxyyy_xxzzz[k] * ab_x + g_0_y_xxxyyy_xxxzzz[k];

                g_0_y_xxxxyyy_xyyyy[k] = -g_0_y_xxxyyy_xyyyy[k] * ab_x + g_0_y_xxxyyy_xxyyyy[k];

                g_0_y_xxxxyyy_xyyyz[k] = -g_0_y_xxxyyy_xyyyz[k] * ab_x + g_0_y_xxxyyy_xxyyyz[k];

                g_0_y_xxxxyyy_xyyzz[k] = -g_0_y_xxxyyy_xyyzz[k] * ab_x + g_0_y_xxxyyy_xxyyzz[k];

                g_0_y_xxxxyyy_xyzzz[k] = -g_0_y_xxxyyy_xyzzz[k] * ab_x + g_0_y_xxxyyy_xxyzzz[k];

                g_0_y_xxxxyyy_xzzzz[k] = -g_0_y_xxxyyy_xzzzz[k] * ab_x + g_0_y_xxxyyy_xxzzzz[k];

                g_0_y_xxxxyyy_yyyyy[k] = -g_0_y_xxxyyy_yyyyy[k] * ab_x + g_0_y_xxxyyy_xyyyyy[k];

                g_0_y_xxxxyyy_yyyyz[k] = -g_0_y_xxxyyy_yyyyz[k] * ab_x + g_0_y_xxxyyy_xyyyyz[k];

                g_0_y_xxxxyyy_yyyzz[k] = -g_0_y_xxxyyy_yyyzz[k] * ab_x + g_0_y_xxxyyy_xyyyzz[k];

                g_0_y_xxxxyyy_yyzzz[k] = -g_0_y_xxxyyy_yyzzz[k] * ab_x + g_0_y_xxxyyy_xyyzzz[k];

                g_0_y_xxxxyyy_yzzzz[k] = -g_0_y_xxxyyy_yzzzz[k] * ab_x + g_0_y_xxxyyy_xyzzzz[k];

                g_0_y_xxxxyyy_zzzzz[k] = -g_0_y_xxxyyy_zzzzz[k] * ab_x + g_0_y_xxxyyy_xzzzzz[k];
            }

            /// Set up 903-924 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxyyz_xxxxx = cbuffer.data(kh_geom_01_off + 903 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxxxy = cbuffer.data(kh_geom_01_off + 904 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxxxz = cbuffer.data(kh_geom_01_off + 905 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxxyy = cbuffer.data(kh_geom_01_off + 906 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxxyz = cbuffer.data(kh_geom_01_off + 907 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxxzz = cbuffer.data(kh_geom_01_off + 908 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxyyy = cbuffer.data(kh_geom_01_off + 909 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxyyz = cbuffer.data(kh_geom_01_off + 910 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxyzz = cbuffer.data(kh_geom_01_off + 911 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xxzzz = cbuffer.data(kh_geom_01_off + 912 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xyyyy = cbuffer.data(kh_geom_01_off + 913 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xyyyz = cbuffer.data(kh_geom_01_off + 914 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xyyzz = cbuffer.data(kh_geom_01_off + 915 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xyzzz = cbuffer.data(kh_geom_01_off + 916 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_xzzzz = cbuffer.data(kh_geom_01_off + 917 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_yyyyy = cbuffer.data(kh_geom_01_off + 918 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_yyyyz = cbuffer.data(kh_geom_01_off + 919 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_yyyzz = cbuffer.data(kh_geom_01_off + 920 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_yyzzz = cbuffer.data(kh_geom_01_off + 921 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_yzzzz = cbuffer.data(kh_geom_01_off + 922 * ccomps * dcomps);

            auto g_0_y_xxxxyyz_zzzzz = cbuffer.data(kh_geom_01_off + 923 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxyyz_xxxxx, g_0_y_xxxxyyz_xxxxy, g_0_y_xxxxyyz_xxxxz, g_0_y_xxxxyyz_xxxyy, g_0_y_xxxxyyz_xxxyz, g_0_y_xxxxyyz_xxxzz, g_0_y_xxxxyyz_xxyyy, g_0_y_xxxxyyz_xxyyz, g_0_y_xxxxyyz_xxyzz, g_0_y_xxxxyyz_xxzzz, g_0_y_xxxxyyz_xyyyy, g_0_y_xxxxyyz_xyyyz, g_0_y_xxxxyyz_xyyzz, g_0_y_xxxxyyz_xyzzz, g_0_y_xxxxyyz_xzzzz, g_0_y_xxxxyyz_yyyyy, g_0_y_xxxxyyz_yyyyz, g_0_y_xxxxyyz_yyyzz, g_0_y_xxxxyyz_yyzzz, g_0_y_xxxxyyz_yzzzz, g_0_y_xxxxyyz_zzzzz, g_0_y_xxxyyz_xxxxx, g_0_y_xxxyyz_xxxxxx, g_0_y_xxxyyz_xxxxxy, g_0_y_xxxyyz_xxxxxz, g_0_y_xxxyyz_xxxxy, g_0_y_xxxyyz_xxxxyy, g_0_y_xxxyyz_xxxxyz, g_0_y_xxxyyz_xxxxz, g_0_y_xxxyyz_xxxxzz, g_0_y_xxxyyz_xxxyy, g_0_y_xxxyyz_xxxyyy, g_0_y_xxxyyz_xxxyyz, g_0_y_xxxyyz_xxxyz, g_0_y_xxxyyz_xxxyzz, g_0_y_xxxyyz_xxxzz, g_0_y_xxxyyz_xxxzzz, g_0_y_xxxyyz_xxyyy, g_0_y_xxxyyz_xxyyyy, g_0_y_xxxyyz_xxyyyz, g_0_y_xxxyyz_xxyyz, g_0_y_xxxyyz_xxyyzz, g_0_y_xxxyyz_xxyzz, g_0_y_xxxyyz_xxyzzz, g_0_y_xxxyyz_xxzzz, g_0_y_xxxyyz_xxzzzz, g_0_y_xxxyyz_xyyyy, g_0_y_xxxyyz_xyyyyy, g_0_y_xxxyyz_xyyyyz, g_0_y_xxxyyz_xyyyz, g_0_y_xxxyyz_xyyyzz, g_0_y_xxxyyz_xyyzz, g_0_y_xxxyyz_xyyzzz, g_0_y_xxxyyz_xyzzz, g_0_y_xxxyyz_xyzzzz, g_0_y_xxxyyz_xzzzz, g_0_y_xxxyyz_xzzzzz, g_0_y_xxxyyz_yyyyy, g_0_y_xxxyyz_yyyyz, g_0_y_xxxyyz_yyyzz, g_0_y_xxxyyz_yyzzz, g_0_y_xxxyyz_yzzzz, g_0_y_xxxyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxyyz_xxxxx[k] = -g_0_y_xxxyyz_xxxxx[k] * ab_x + g_0_y_xxxyyz_xxxxxx[k];

                g_0_y_xxxxyyz_xxxxy[k] = -g_0_y_xxxyyz_xxxxy[k] * ab_x + g_0_y_xxxyyz_xxxxxy[k];

                g_0_y_xxxxyyz_xxxxz[k] = -g_0_y_xxxyyz_xxxxz[k] * ab_x + g_0_y_xxxyyz_xxxxxz[k];

                g_0_y_xxxxyyz_xxxyy[k] = -g_0_y_xxxyyz_xxxyy[k] * ab_x + g_0_y_xxxyyz_xxxxyy[k];

                g_0_y_xxxxyyz_xxxyz[k] = -g_0_y_xxxyyz_xxxyz[k] * ab_x + g_0_y_xxxyyz_xxxxyz[k];

                g_0_y_xxxxyyz_xxxzz[k] = -g_0_y_xxxyyz_xxxzz[k] * ab_x + g_0_y_xxxyyz_xxxxzz[k];

                g_0_y_xxxxyyz_xxyyy[k] = -g_0_y_xxxyyz_xxyyy[k] * ab_x + g_0_y_xxxyyz_xxxyyy[k];

                g_0_y_xxxxyyz_xxyyz[k] = -g_0_y_xxxyyz_xxyyz[k] * ab_x + g_0_y_xxxyyz_xxxyyz[k];

                g_0_y_xxxxyyz_xxyzz[k] = -g_0_y_xxxyyz_xxyzz[k] * ab_x + g_0_y_xxxyyz_xxxyzz[k];

                g_0_y_xxxxyyz_xxzzz[k] = -g_0_y_xxxyyz_xxzzz[k] * ab_x + g_0_y_xxxyyz_xxxzzz[k];

                g_0_y_xxxxyyz_xyyyy[k] = -g_0_y_xxxyyz_xyyyy[k] * ab_x + g_0_y_xxxyyz_xxyyyy[k];

                g_0_y_xxxxyyz_xyyyz[k] = -g_0_y_xxxyyz_xyyyz[k] * ab_x + g_0_y_xxxyyz_xxyyyz[k];

                g_0_y_xxxxyyz_xyyzz[k] = -g_0_y_xxxyyz_xyyzz[k] * ab_x + g_0_y_xxxyyz_xxyyzz[k];

                g_0_y_xxxxyyz_xyzzz[k] = -g_0_y_xxxyyz_xyzzz[k] * ab_x + g_0_y_xxxyyz_xxyzzz[k];

                g_0_y_xxxxyyz_xzzzz[k] = -g_0_y_xxxyyz_xzzzz[k] * ab_x + g_0_y_xxxyyz_xxzzzz[k];

                g_0_y_xxxxyyz_yyyyy[k] = -g_0_y_xxxyyz_yyyyy[k] * ab_x + g_0_y_xxxyyz_xyyyyy[k];

                g_0_y_xxxxyyz_yyyyz[k] = -g_0_y_xxxyyz_yyyyz[k] * ab_x + g_0_y_xxxyyz_xyyyyz[k];

                g_0_y_xxxxyyz_yyyzz[k] = -g_0_y_xxxyyz_yyyzz[k] * ab_x + g_0_y_xxxyyz_xyyyzz[k];

                g_0_y_xxxxyyz_yyzzz[k] = -g_0_y_xxxyyz_yyzzz[k] * ab_x + g_0_y_xxxyyz_xyyzzz[k];

                g_0_y_xxxxyyz_yzzzz[k] = -g_0_y_xxxyyz_yzzzz[k] * ab_x + g_0_y_xxxyyz_xyzzzz[k];

                g_0_y_xxxxyyz_zzzzz[k] = -g_0_y_xxxyyz_zzzzz[k] * ab_x + g_0_y_xxxyyz_xzzzzz[k];
            }

            /// Set up 924-945 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxyzz_xxxxx = cbuffer.data(kh_geom_01_off + 924 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxxxy = cbuffer.data(kh_geom_01_off + 925 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxxxz = cbuffer.data(kh_geom_01_off + 926 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxxyy = cbuffer.data(kh_geom_01_off + 927 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxxyz = cbuffer.data(kh_geom_01_off + 928 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxxzz = cbuffer.data(kh_geom_01_off + 929 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxyyy = cbuffer.data(kh_geom_01_off + 930 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxyyz = cbuffer.data(kh_geom_01_off + 931 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxyzz = cbuffer.data(kh_geom_01_off + 932 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xxzzz = cbuffer.data(kh_geom_01_off + 933 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xyyyy = cbuffer.data(kh_geom_01_off + 934 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xyyyz = cbuffer.data(kh_geom_01_off + 935 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xyyzz = cbuffer.data(kh_geom_01_off + 936 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xyzzz = cbuffer.data(kh_geom_01_off + 937 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_xzzzz = cbuffer.data(kh_geom_01_off + 938 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_yyyyy = cbuffer.data(kh_geom_01_off + 939 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_yyyyz = cbuffer.data(kh_geom_01_off + 940 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_yyyzz = cbuffer.data(kh_geom_01_off + 941 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_yyzzz = cbuffer.data(kh_geom_01_off + 942 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_yzzzz = cbuffer.data(kh_geom_01_off + 943 * ccomps * dcomps);

            auto g_0_y_xxxxyzz_zzzzz = cbuffer.data(kh_geom_01_off + 944 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxyzz_xxxxx, g_0_y_xxxxyzz_xxxxy, g_0_y_xxxxyzz_xxxxz, g_0_y_xxxxyzz_xxxyy, g_0_y_xxxxyzz_xxxyz, g_0_y_xxxxyzz_xxxzz, g_0_y_xxxxyzz_xxyyy, g_0_y_xxxxyzz_xxyyz, g_0_y_xxxxyzz_xxyzz, g_0_y_xxxxyzz_xxzzz, g_0_y_xxxxyzz_xyyyy, g_0_y_xxxxyzz_xyyyz, g_0_y_xxxxyzz_xyyzz, g_0_y_xxxxyzz_xyzzz, g_0_y_xxxxyzz_xzzzz, g_0_y_xxxxyzz_yyyyy, g_0_y_xxxxyzz_yyyyz, g_0_y_xxxxyzz_yyyzz, g_0_y_xxxxyzz_yyzzz, g_0_y_xxxxyzz_yzzzz, g_0_y_xxxxyzz_zzzzz, g_0_y_xxxyzz_xxxxx, g_0_y_xxxyzz_xxxxxx, g_0_y_xxxyzz_xxxxxy, g_0_y_xxxyzz_xxxxxz, g_0_y_xxxyzz_xxxxy, g_0_y_xxxyzz_xxxxyy, g_0_y_xxxyzz_xxxxyz, g_0_y_xxxyzz_xxxxz, g_0_y_xxxyzz_xxxxzz, g_0_y_xxxyzz_xxxyy, g_0_y_xxxyzz_xxxyyy, g_0_y_xxxyzz_xxxyyz, g_0_y_xxxyzz_xxxyz, g_0_y_xxxyzz_xxxyzz, g_0_y_xxxyzz_xxxzz, g_0_y_xxxyzz_xxxzzz, g_0_y_xxxyzz_xxyyy, g_0_y_xxxyzz_xxyyyy, g_0_y_xxxyzz_xxyyyz, g_0_y_xxxyzz_xxyyz, g_0_y_xxxyzz_xxyyzz, g_0_y_xxxyzz_xxyzz, g_0_y_xxxyzz_xxyzzz, g_0_y_xxxyzz_xxzzz, g_0_y_xxxyzz_xxzzzz, g_0_y_xxxyzz_xyyyy, g_0_y_xxxyzz_xyyyyy, g_0_y_xxxyzz_xyyyyz, g_0_y_xxxyzz_xyyyz, g_0_y_xxxyzz_xyyyzz, g_0_y_xxxyzz_xyyzz, g_0_y_xxxyzz_xyyzzz, g_0_y_xxxyzz_xyzzz, g_0_y_xxxyzz_xyzzzz, g_0_y_xxxyzz_xzzzz, g_0_y_xxxyzz_xzzzzz, g_0_y_xxxyzz_yyyyy, g_0_y_xxxyzz_yyyyz, g_0_y_xxxyzz_yyyzz, g_0_y_xxxyzz_yyzzz, g_0_y_xxxyzz_yzzzz, g_0_y_xxxyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxyzz_xxxxx[k] = -g_0_y_xxxyzz_xxxxx[k] * ab_x + g_0_y_xxxyzz_xxxxxx[k];

                g_0_y_xxxxyzz_xxxxy[k] = -g_0_y_xxxyzz_xxxxy[k] * ab_x + g_0_y_xxxyzz_xxxxxy[k];

                g_0_y_xxxxyzz_xxxxz[k] = -g_0_y_xxxyzz_xxxxz[k] * ab_x + g_0_y_xxxyzz_xxxxxz[k];

                g_0_y_xxxxyzz_xxxyy[k] = -g_0_y_xxxyzz_xxxyy[k] * ab_x + g_0_y_xxxyzz_xxxxyy[k];

                g_0_y_xxxxyzz_xxxyz[k] = -g_0_y_xxxyzz_xxxyz[k] * ab_x + g_0_y_xxxyzz_xxxxyz[k];

                g_0_y_xxxxyzz_xxxzz[k] = -g_0_y_xxxyzz_xxxzz[k] * ab_x + g_0_y_xxxyzz_xxxxzz[k];

                g_0_y_xxxxyzz_xxyyy[k] = -g_0_y_xxxyzz_xxyyy[k] * ab_x + g_0_y_xxxyzz_xxxyyy[k];

                g_0_y_xxxxyzz_xxyyz[k] = -g_0_y_xxxyzz_xxyyz[k] * ab_x + g_0_y_xxxyzz_xxxyyz[k];

                g_0_y_xxxxyzz_xxyzz[k] = -g_0_y_xxxyzz_xxyzz[k] * ab_x + g_0_y_xxxyzz_xxxyzz[k];

                g_0_y_xxxxyzz_xxzzz[k] = -g_0_y_xxxyzz_xxzzz[k] * ab_x + g_0_y_xxxyzz_xxxzzz[k];

                g_0_y_xxxxyzz_xyyyy[k] = -g_0_y_xxxyzz_xyyyy[k] * ab_x + g_0_y_xxxyzz_xxyyyy[k];

                g_0_y_xxxxyzz_xyyyz[k] = -g_0_y_xxxyzz_xyyyz[k] * ab_x + g_0_y_xxxyzz_xxyyyz[k];

                g_0_y_xxxxyzz_xyyzz[k] = -g_0_y_xxxyzz_xyyzz[k] * ab_x + g_0_y_xxxyzz_xxyyzz[k];

                g_0_y_xxxxyzz_xyzzz[k] = -g_0_y_xxxyzz_xyzzz[k] * ab_x + g_0_y_xxxyzz_xxyzzz[k];

                g_0_y_xxxxyzz_xzzzz[k] = -g_0_y_xxxyzz_xzzzz[k] * ab_x + g_0_y_xxxyzz_xxzzzz[k];

                g_0_y_xxxxyzz_yyyyy[k] = -g_0_y_xxxyzz_yyyyy[k] * ab_x + g_0_y_xxxyzz_xyyyyy[k];

                g_0_y_xxxxyzz_yyyyz[k] = -g_0_y_xxxyzz_yyyyz[k] * ab_x + g_0_y_xxxyzz_xyyyyz[k];

                g_0_y_xxxxyzz_yyyzz[k] = -g_0_y_xxxyzz_yyyzz[k] * ab_x + g_0_y_xxxyzz_xyyyzz[k];

                g_0_y_xxxxyzz_yyzzz[k] = -g_0_y_xxxyzz_yyzzz[k] * ab_x + g_0_y_xxxyzz_xyyzzz[k];

                g_0_y_xxxxyzz_yzzzz[k] = -g_0_y_xxxyzz_yzzzz[k] * ab_x + g_0_y_xxxyzz_xyzzzz[k];

                g_0_y_xxxxyzz_zzzzz[k] = -g_0_y_xxxyzz_zzzzz[k] * ab_x + g_0_y_xxxyzz_xzzzzz[k];
            }

            /// Set up 945-966 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxxzzz_xxxxx = cbuffer.data(kh_geom_01_off + 945 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxxxy = cbuffer.data(kh_geom_01_off + 946 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxxxz = cbuffer.data(kh_geom_01_off + 947 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxxyy = cbuffer.data(kh_geom_01_off + 948 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxxyz = cbuffer.data(kh_geom_01_off + 949 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxxzz = cbuffer.data(kh_geom_01_off + 950 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxyyy = cbuffer.data(kh_geom_01_off + 951 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxyyz = cbuffer.data(kh_geom_01_off + 952 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxyzz = cbuffer.data(kh_geom_01_off + 953 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xxzzz = cbuffer.data(kh_geom_01_off + 954 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xyyyy = cbuffer.data(kh_geom_01_off + 955 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xyyyz = cbuffer.data(kh_geom_01_off + 956 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xyyzz = cbuffer.data(kh_geom_01_off + 957 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xyzzz = cbuffer.data(kh_geom_01_off + 958 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_xzzzz = cbuffer.data(kh_geom_01_off + 959 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_yyyyy = cbuffer.data(kh_geom_01_off + 960 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_yyyyz = cbuffer.data(kh_geom_01_off + 961 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_yyyzz = cbuffer.data(kh_geom_01_off + 962 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_yyzzz = cbuffer.data(kh_geom_01_off + 963 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_yzzzz = cbuffer.data(kh_geom_01_off + 964 * ccomps * dcomps);

            auto g_0_y_xxxxzzz_zzzzz = cbuffer.data(kh_geom_01_off + 965 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxxzzz_xxxxx, g_0_y_xxxxzzz_xxxxy, g_0_y_xxxxzzz_xxxxz, g_0_y_xxxxzzz_xxxyy, g_0_y_xxxxzzz_xxxyz, g_0_y_xxxxzzz_xxxzz, g_0_y_xxxxzzz_xxyyy, g_0_y_xxxxzzz_xxyyz, g_0_y_xxxxzzz_xxyzz, g_0_y_xxxxzzz_xxzzz, g_0_y_xxxxzzz_xyyyy, g_0_y_xxxxzzz_xyyyz, g_0_y_xxxxzzz_xyyzz, g_0_y_xxxxzzz_xyzzz, g_0_y_xxxxzzz_xzzzz, g_0_y_xxxxzzz_yyyyy, g_0_y_xxxxzzz_yyyyz, g_0_y_xxxxzzz_yyyzz, g_0_y_xxxxzzz_yyzzz, g_0_y_xxxxzzz_yzzzz, g_0_y_xxxxzzz_zzzzz, g_0_y_xxxzzz_xxxxx, g_0_y_xxxzzz_xxxxxx, g_0_y_xxxzzz_xxxxxy, g_0_y_xxxzzz_xxxxxz, g_0_y_xxxzzz_xxxxy, g_0_y_xxxzzz_xxxxyy, g_0_y_xxxzzz_xxxxyz, g_0_y_xxxzzz_xxxxz, g_0_y_xxxzzz_xxxxzz, g_0_y_xxxzzz_xxxyy, g_0_y_xxxzzz_xxxyyy, g_0_y_xxxzzz_xxxyyz, g_0_y_xxxzzz_xxxyz, g_0_y_xxxzzz_xxxyzz, g_0_y_xxxzzz_xxxzz, g_0_y_xxxzzz_xxxzzz, g_0_y_xxxzzz_xxyyy, g_0_y_xxxzzz_xxyyyy, g_0_y_xxxzzz_xxyyyz, g_0_y_xxxzzz_xxyyz, g_0_y_xxxzzz_xxyyzz, g_0_y_xxxzzz_xxyzz, g_0_y_xxxzzz_xxyzzz, g_0_y_xxxzzz_xxzzz, g_0_y_xxxzzz_xxzzzz, g_0_y_xxxzzz_xyyyy, g_0_y_xxxzzz_xyyyyy, g_0_y_xxxzzz_xyyyyz, g_0_y_xxxzzz_xyyyz, g_0_y_xxxzzz_xyyyzz, g_0_y_xxxzzz_xyyzz, g_0_y_xxxzzz_xyyzzz, g_0_y_xxxzzz_xyzzz, g_0_y_xxxzzz_xyzzzz, g_0_y_xxxzzz_xzzzz, g_0_y_xxxzzz_xzzzzz, g_0_y_xxxzzz_yyyyy, g_0_y_xxxzzz_yyyyz, g_0_y_xxxzzz_yyyzz, g_0_y_xxxzzz_yyzzz, g_0_y_xxxzzz_yzzzz, g_0_y_xxxzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxxzzz_xxxxx[k] = -g_0_y_xxxzzz_xxxxx[k] * ab_x + g_0_y_xxxzzz_xxxxxx[k];

                g_0_y_xxxxzzz_xxxxy[k] = -g_0_y_xxxzzz_xxxxy[k] * ab_x + g_0_y_xxxzzz_xxxxxy[k];

                g_0_y_xxxxzzz_xxxxz[k] = -g_0_y_xxxzzz_xxxxz[k] * ab_x + g_0_y_xxxzzz_xxxxxz[k];

                g_0_y_xxxxzzz_xxxyy[k] = -g_0_y_xxxzzz_xxxyy[k] * ab_x + g_0_y_xxxzzz_xxxxyy[k];

                g_0_y_xxxxzzz_xxxyz[k] = -g_0_y_xxxzzz_xxxyz[k] * ab_x + g_0_y_xxxzzz_xxxxyz[k];

                g_0_y_xxxxzzz_xxxzz[k] = -g_0_y_xxxzzz_xxxzz[k] * ab_x + g_0_y_xxxzzz_xxxxzz[k];

                g_0_y_xxxxzzz_xxyyy[k] = -g_0_y_xxxzzz_xxyyy[k] * ab_x + g_0_y_xxxzzz_xxxyyy[k];

                g_0_y_xxxxzzz_xxyyz[k] = -g_0_y_xxxzzz_xxyyz[k] * ab_x + g_0_y_xxxzzz_xxxyyz[k];

                g_0_y_xxxxzzz_xxyzz[k] = -g_0_y_xxxzzz_xxyzz[k] * ab_x + g_0_y_xxxzzz_xxxyzz[k];

                g_0_y_xxxxzzz_xxzzz[k] = -g_0_y_xxxzzz_xxzzz[k] * ab_x + g_0_y_xxxzzz_xxxzzz[k];

                g_0_y_xxxxzzz_xyyyy[k] = -g_0_y_xxxzzz_xyyyy[k] * ab_x + g_0_y_xxxzzz_xxyyyy[k];

                g_0_y_xxxxzzz_xyyyz[k] = -g_0_y_xxxzzz_xyyyz[k] * ab_x + g_0_y_xxxzzz_xxyyyz[k];

                g_0_y_xxxxzzz_xyyzz[k] = -g_0_y_xxxzzz_xyyzz[k] * ab_x + g_0_y_xxxzzz_xxyyzz[k];

                g_0_y_xxxxzzz_xyzzz[k] = -g_0_y_xxxzzz_xyzzz[k] * ab_x + g_0_y_xxxzzz_xxyzzz[k];

                g_0_y_xxxxzzz_xzzzz[k] = -g_0_y_xxxzzz_xzzzz[k] * ab_x + g_0_y_xxxzzz_xxzzzz[k];

                g_0_y_xxxxzzz_yyyyy[k] = -g_0_y_xxxzzz_yyyyy[k] * ab_x + g_0_y_xxxzzz_xyyyyy[k];

                g_0_y_xxxxzzz_yyyyz[k] = -g_0_y_xxxzzz_yyyyz[k] * ab_x + g_0_y_xxxzzz_xyyyyz[k];

                g_0_y_xxxxzzz_yyyzz[k] = -g_0_y_xxxzzz_yyyzz[k] * ab_x + g_0_y_xxxzzz_xyyyzz[k];

                g_0_y_xxxxzzz_yyzzz[k] = -g_0_y_xxxzzz_yyzzz[k] * ab_x + g_0_y_xxxzzz_xyyzzz[k];

                g_0_y_xxxxzzz_yzzzz[k] = -g_0_y_xxxzzz_yzzzz[k] * ab_x + g_0_y_xxxzzz_xyzzzz[k];

                g_0_y_xxxxzzz_zzzzz[k] = -g_0_y_xxxzzz_zzzzz[k] * ab_x + g_0_y_xxxzzz_xzzzzz[k];
            }

            /// Set up 966-987 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 966 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 967 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 968 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 969 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 970 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 971 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 972 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 973 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 974 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 975 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 976 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 977 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 978 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 979 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 980 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 981 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 982 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 983 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 984 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 985 * ccomps * dcomps);

            auto g_0_y_xxxyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 986 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxyyyy_xxxxx, g_0_y_xxxyyyy_xxxxy, g_0_y_xxxyyyy_xxxxz, g_0_y_xxxyyyy_xxxyy, g_0_y_xxxyyyy_xxxyz, g_0_y_xxxyyyy_xxxzz, g_0_y_xxxyyyy_xxyyy, g_0_y_xxxyyyy_xxyyz, g_0_y_xxxyyyy_xxyzz, g_0_y_xxxyyyy_xxzzz, g_0_y_xxxyyyy_xyyyy, g_0_y_xxxyyyy_xyyyz, g_0_y_xxxyyyy_xyyzz, g_0_y_xxxyyyy_xyzzz, g_0_y_xxxyyyy_xzzzz, g_0_y_xxxyyyy_yyyyy, g_0_y_xxxyyyy_yyyyz, g_0_y_xxxyyyy_yyyzz, g_0_y_xxxyyyy_yyzzz, g_0_y_xxxyyyy_yzzzz, g_0_y_xxxyyyy_zzzzz, g_0_y_xxyyyy_xxxxx, g_0_y_xxyyyy_xxxxxx, g_0_y_xxyyyy_xxxxxy, g_0_y_xxyyyy_xxxxxz, g_0_y_xxyyyy_xxxxy, g_0_y_xxyyyy_xxxxyy, g_0_y_xxyyyy_xxxxyz, g_0_y_xxyyyy_xxxxz, g_0_y_xxyyyy_xxxxzz, g_0_y_xxyyyy_xxxyy, g_0_y_xxyyyy_xxxyyy, g_0_y_xxyyyy_xxxyyz, g_0_y_xxyyyy_xxxyz, g_0_y_xxyyyy_xxxyzz, g_0_y_xxyyyy_xxxzz, g_0_y_xxyyyy_xxxzzz, g_0_y_xxyyyy_xxyyy, g_0_y_xxyyyy_xxyyyy, g_0_y_xxyyyy_xxyyyz, g_0_y_xxyyyy_xxyyz, g_0_y_xxyyyy_xxyyzz, g_0_y_xxyyyy_xxyzz, g_0_y_xxyyyy_xxyzzz, g_0_y_xxyyyy_xxzzz, g_0_y_xxyyyy_xxzzzz, g_0_y_xxyyyy_xyyyy, g_0_y_xxyyyy_xyyyyy, g_0_y_xxyyyy_xyyyyz, g_0_y_xxyyyy_xyyyz, g_0_y_xxyyyy_xyyyzz, g_0_y_xxyyyy_xyyzz, g_0_y_xxyyyy_xyyzzz, g_0_y_xxyyyy_xyzzz, g_0_y_xxyyyy_xyzzzz, g_0_y_xxyyyy_xzzzz, g_0_y_xxyyyy_xzzzzz, g_0_y_xxyyyy_yyyyy, g_0_y_xxyyyy_yyyyz, g_0_y_xxyyyy_yyyzz, g_0_y_xxyyyy_yyzzz, g_0_y_xxyyyy_yzzzz, g_0_y_xxyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxyyyy_xxxxx[k] = -g_0_y_xxyyyy_xxxxx[k] * ab_x + g_0_y_xxyyyy_xxxxxx[k];

                g_0_y_xxxyyyy_xxxxy[k] = -g_0_y_xxyyyy_xxxxy[k] * ab_x + g_0_y_xxyyyy_xxxxxy[k];

                g_0_y_xxxyyyy_xxxxz[k] = -g_0_y_xxyyyy_xxxxz[k] * ab_x + g_0_y_xxyyyy_xxxxxz[k];

                g_0_y_xxxyyyy_xxxyy[k] = -g_0_y_xxyyyy_xxxyy[k] * ab_x + g_0_y_xxyyyy_xxxxyy[k];

                g_0_y_xxxyyyy_xxxyz[k] = -g_0_y_xxyyyy_xxxyz[k] * ab_x + g_0_y_xxyyyy_xxxxyz[k];

                g_0_y_xxxyyyy_xxxzz[k] = -g_0_y_xxyyyy_xxxzz[k] * ab_x + g_0_y_xxyyyy_xxxxzz[k];

                g_0_y_xxxyyyy_xxyyy[k] = -g_0_y_xxyyyy_xxyyy[k] * ab_x + g_0_y_xxyyyy_xxxyyy[k];

                g_0_y_xxxyyyy_xxyyz[k] = -g_0_y_xxyyyy_xxyyz[k] * ab_x + g_0_y_xxyyyy_xxxyyz[k];

                g_0_y_xxxyyyy_xxyzz[k] = -g_0_y_xxyyyy_xxyzz[k] * ab_x + g_0_y_xxyyyy_xxxyzz[k];

                g_0_y_xxxyyyy_xxzzz[k] = -g_0_y_xxyyyy_xxzzz[k] * ab_x + g_0_y_xxyyyy_xxxzzz[k];

                g_0_y_xxxyyyy_xyyyy[k] = -g_0_y_xxyyyy_xyyyy[k] * ab_x + g_0_y_xxyyyy_xxyyyy[k];

                g_0_y_xxxyyyy_xyyyz[k] = -g_0_y_xxyyyy_xyyyz[k] * ab_x + g_0_y_xxyyyy_xxyyyz[k];

                g_0_y_xxxyyyy_xyyzz[k] = -g_0_y_xxyyyy_xyyzz[k] * ab_x + g_0_y_xxyyyy_xxyyzz[k];

                g_0_y_xxxyyyy_xyzzz[k] = -g_0_y_xxyyyy_xyzzz[k] * ab_x + g_0_y_xxyyyy_xxyzzz[k];

                g_0_y_xxxyyyy_xzzzz[k] = -g_0_y_xxyyyy_xzzzz[k] * ab_x + g_0_y_xxyyyy_xxzzzz[k];

                g_0_y_xxxyyyy_yyyyy[k] = -g_0_y_xxyyyy_yyyyy[k] * ab_x + g_0_y_xxyyyy_xyyyyy[k];

                g_0_y_xxxyyyy_yyyyz[k] = -g_0_y_xxyyyy_yyyyz[k] * ab_x + g_0_y_xxyyyy_xyyyyz[k];

                g_0_y_xxxyyyy_yyyzz[k] = -g_0_y_xxyyyy_yyyzz[k] * ab_x + g_0_y_xxyyyy_xyyyzz[k];

                g_0_y_xxxyyyy_yyzzz[k] = -g_0_y_xxyyyy_yyzzz[k] * ab_x + g_0_y_xxyyyy_xyyzzz[k];

                g_0_y_xxxyyyy_yzzzz[k] = -g_0_y_xxyyyy_yzzzz[k] * ab_x + g_0_y_xxyyyy_xyzzzz[k];

                g_0_y_xxxyyyy_zzzzz[k] = -g_0_y_xxyyyy_zzzzz[k] * ab_x + g_0_y_xxyyyy_xzzzzz[k];
            }

            /// Set up 987-1008 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 987 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 988 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 989 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 990 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 991 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 992 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 993 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 994 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 995 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 996 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 997 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 998 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 999 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1000 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1001 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1002 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1003 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1004 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1005 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1006 * ccomps * dcomps);

            auto g_0_y_xxxyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1007 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxyyyz_xxxxx, g_0_y_xxxyyyz_xxxxy, g_0_y_xxxyyyz_xxxxz, g_0_y_xxxyyyz_xxxyy, g_0_y_xxxyyyz_xxxyz, g_0_y_xxxyyyz_xxxzz, g_0_y_xxxyyyz_xxyyy, g_0_y_xxxyyyz_xxyyz, g_0_y_xxxyyyz_xxyzz, g_0_y_xxxyyyz_xxzzz, g_0_y_xxxyyyz_xyyyy, g_0_y_xxxyyyz_xyyyz, g_0_y_xxxyyyz_xyyzz, g_0_y_xxxyyyz_xyzzz, g_0_y_xxxyyyz_xzzzz, g_0_y_xxxyyyz_yyyyy, g_0_y_xxxyyyz_yyyyz, g_0_y_xxxyyyz_yyyzz, g_0_y_xxxyyyz_yyzzz, g_0_y_xxxyyyz_yzzzz, g_0_y_xxxyyyz_zzzzz, g_0_y_xxyyyz_xxxxx, g_0_y_xxyyyz_xxxxxx, g_0_y_xxyyyz_xxxxxy, g_0_y_xxyyyz_xxxxxz, g_0_y_xxyyyz_xxxxy, g_0_y_xxyyyz_xxxxyy, g_0_y_xxyyyz_xxxxyz, g_0_y_xxyyyz_xxxxz, g_0_y_xxyyyz_xxxxzz, g_0_y_xxyyyz_xxxyy, g_0_y_xxyyyz_xxxyyy, g_0_y_xxyyyz_xxxyyz, g_0_y_xxyyyz_xxxyz, g_0_y_xxyyyz_xxxyzz, g_0_y_xxyyyz_xxxzz, g_0_y_xxyyyz_xxxzzz, g_0_y_xxyyyz_xxyyy, g_0_y_xxyyyz_xxyyyy, g_0_y_xxyyyz_xxyyyz, g_0_y_xxyyyz_xxyyz, g_0_y_xxyyyz_xxyyzz, g_0_y_xxyyyz_xxyzz, g_0_y_xxyyyz_xxyzzz, g_0_y_xxyyyz_xxzzz, g_0_y_xxyyyz_xxzzzz, g_0_y_xxyyyz_xyyyy, g_0_y_xxyyyz_xyyyyy, g_0_y_xxyyyz_xyyyyz, g_0_y_xxyyyz_xyyyz, g_0_y_xxyyyz_xyyyzz, g_0_y_xxyyyz_xyyzz, g_0_y_xxyyyz_xyyzzz, g_0_y_xxyyyz_xyzzz, g_0_y_xxyyyz_xyzzzz, g_0_y_xxyyyz_xzzzz, g_0_y_xxyyyz_xzzzzz, g_0_y_xxyyyz_yyyyy, g_0_y_xxyyyz_yyyyz, g_0_y_xxyyyz_yyyzz, g_0_y_xxyyyz_yyzzz, g_0_y_xxyyyz_yzzzz, g_0_y_xxyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxyyyz_xxxxx[k] = -g_0_y_xxyyyz_xxxxx[k] * ab_x + g_0_y_xxyyyz_xxxxxx[k];

                g_0_y_xxxyyyz_xxxxy[k] = -g_0_y_xxyyyz_xxxxy[k] * ab_x + g_0_y_xxyyyz_xxxxxy[k];

                g_0_y_xxxyyyz_xxxxz[k] = -g_0_y_xxyyyz_xxxxz[k] * ab_x + g_0_y_xxyyyz_xxxxxz[k];

                g_0_y_xxxyyyz_xxxyy[k] = -g_0_y_xxyyyz_xxxyy[k] * ab_x + g_0_y_xxyyyz_xxxxyy[k];

                g_0_y_xxxyyyz_xxxyz[k] = -g_0_y_xxyyyz_xxxyz[k] * ab_x + g_0_y_xxyyyz_xxxxyz[k];

                g_0_y_xxxyyyz_xxxzz[k] = -g_0_y_xxyyyz_xxxzz[k] * ab_x + g_0_y_xxyyyz_xxxxzz[k];

                g_0_y_xxxyyyz_xxyyy[k] = -g_0_y_xxyyyz_xxyyy[k] * ab_x + g_0_y_xxyyyz_xxxyyy[k];

                g_0_y_xxxyyyz_xxyyz[k] = -g_0_y_xxyyyz_xxyyz[k] * ab_x + g_0_y_xxyyyz_xxxyyz[k];

                g_0_y_xxxyyyz_xxyzz[k] = -g_0_y_xxyyyz_xxyzz[k] * ab_x + g_0_y_xxyyyz_xxxyzz[k];

                g_0_y_xxxyyyz_xxzzz[k] = -g_0_y_xxyyyz_xxzzz[k] * ab_x + g_0_y_xxyyyz_xxxzzz[k];

                g_0_y_xxxyyyz_xyyyy[k] = -g_0_y_xxyyyz_xyyyy[k] * ab_x + g_0_y_xxyyyz_xxyyyy[k];

                g_0_y_xxxyyyz_xyyyz[k] = -g_0_y_xxyyyz_xyyyz[k] * ab_x + g_0_y_xxyyyz_xxyyyz[k];

                g_0_y_xxxyyyz_xyyzz[k] = -g_0_y_xxyyyz_xyyzz[k] * ab_x + g_0_y_xxyyyz_xxyyzz[k];

                g_0_y_xxxyyyz_xyzzz[k] = -g_0_y_xxyyyz_xyzzz[k] * ab_x + g_0_y_xxyyyz_xxyzzz[k];

                g_0_y_xxxyyyz_xzzzz[k] = -g_0_y_xxyyyz_xzzzz[k] * ab_x + g_0_y_xxyyyz_xxzzzz[k];

                g_0_y_xxxyyyz_yyyyy[k] = -g_0_y_xxyyyz_yyyyy[k] * ab_x + g_0_y_xxyyyz_xyyyyy[k];

                g_0_y_xxxyyyz_yyyyz[k] = -g_0_y_xxyyyz_yyyyz[k] * ab_x + g_0_y_xxyyyz_xyyyyz[k];

                g_0_y_xxxyyyz_yyyzz[k] = -g_0_y_xxyyyz_yyyzz[k] * ab_x + g_0_y_xxyyyz_xyyyzz[k];

                g_0_y_xxxyyyz_yyzzz[k] = -g_0_y_xxyyyz_yyzzz[k] * ab_x + g_0_y_xxyyyz_xyyzzz[k];

                g_0_y_xxxyyyz_yzzzz[k] = -g_0_y_xxyyyz_yzzzz[k] * ab_x + g_0_y_xxyyyz_xyzzzz[k];

                g_0_y_xxxyyyz_zzzzz[k] = -g_0_y_xxyyyz_zzzzz[k] * ab_x + g_0_y_xxyyyz_xzzzzz[k];
            }

            /// Set up 1008-1029 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1008 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1009 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1010 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1011 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1012 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1013 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1014 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1015 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1016 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1017 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1018 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1019 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1020 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1021 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1022 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1023 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1024 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1025 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1026 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1027 * ccomps * dcomps);

            auto g_0_y_xxxyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1028 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxyyzz_xxxxx, g_0_y_xxxyyzz_xxxxy, g_0_y_xxxyyzz_xxxxz, g_0_y_xxxyyzz_xxxyy, g_0_y_xxxyyzz_xxxyz, g_0_y_xxxyyzz_xxxzz, g_0_y_xxxyyzz_xxyyy, g_0_y_xxxyyzz_xxyyz, g_0_y_xxxyyzz_xxyzz, g_0_y_xxxyyzz_xxzzz, g_0_y_xxxyyzz_xyyyy, g_0_y_xxxyyzz_xyyyz, g_0_y_xxxyyzz_xyyzz, g_0_y_xxxyyzz_xyzzz, g_0_y_xxxyyzz_xzzzz, g_0_y_xxxyyzz_yyyyy, g_0_y_xxxyyzz_yyyyz, g_0_y_xxxyyzz_yyyzz, g_0_y_xxxyyzz_yyzzz, g_0_y_xxxyyzz_yzzzz, g_0_y_xxxyyzz_zzzzz, g_0_y_xxyyzz_xxxxx, g_0_y_xxyyzz_xxxxxx, g_0_y_xxyyzz_xxxxxy, g_0_y_xxyyzz_xxxxxz, g_0_y_xxyyzz_xxxxy, g_0_y_xxyyzz_xxxxyy, g_0_y_xxyyzz_xxxxyz, g_0_y_xxyyzz_xxxxz, g_0_y_xxyyzz_xxxxzz, g_0_y_xxyyzz_xxxyy, g_0_y_xxyyzz_xxxyyy, g_0_y_xxyyzz_xxxyyz, g_0_y_xxyyzz_xxxyz, g_0_y_xxyyzz_xxxyzz, g_0_y_xxyyzz_xxxzz, g_0_y_xxyyzz_xxxzzz, g_0_y_xxyyzz_xxyyy, g_0_y_xxyyzz_xxyyyy, g_0_y_xxyyzz_xxyyyz, g_0_y_xxyyzz_xxyyz, g_0_y_xxyyzz_xxyyzz, g_0_y_xxyyzz_xxyzz, g_0_y_xxyyzz_xxyzzz, g_0_y_xxyyzz_xxzzz, g_0_y_xxyyzz_xxzzzz, g_0_y_xxyyzz_xyyyy, g_0_y_xxyyzz_xyyyyy, g_0_y_xxyyzz_xyyyyz, g_0_y_xxyyzz_xyyyz, g_0_y_xxyyzz_xyyyzz, g_0_y_xxyyzz_xyyzz, g_0_y_xxyyzz_xyyzzz, g_0_y_xxyyzz_xyzzz, g_0_y_xxyyzz_xyzzzz, g_0_y_xxyyzz_xzzzz, g_0_y_xxyyzz_xzzzzz, g_0_y_xxyyzz_yyyyy, g_0_y_xxyyzz_yyyyz, g_0_y_xxyyzz_yyyzz, g_0_y_xxyyzz_yyzzz, g_0_y_xxyyzz_yzzzz, g_0_y_xxyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxyyzz_xxxxx[k] = -g_0_y_xxyyzz_xxxxx[k] * ab_x + g_0_y_xxyyzz_xxxxxx[k];

                g_0_y_xxxyyzz_xxxxy[k] = -g_0_y_xxyyzz_xxxxy[k] * ab_x + g_0_y_xxyyzz_xxxxxy[k];

                g_0_y_xxxyyzz_xxxxz[k] = -g_0_y_xxyyzz_xxxxz[k] * ab_x + g_0_y_xxyyzz_xxxxxz[k];

                g_0_y_xxxyyzz_xxxyy[k] = -g_0_y_xxyyzz_xxxyy[k] * ab_x + g_0_y_xxyyzz_xxxxyy[k];

                g_0_y_xxxyyzz_xxxyz[k] = -g_0_y_xxyyzz_xxxyz[k] * ab_x + g_0_y_xxyyzz_xxxxyz[k];

                g_0_y_xxxyyzz_xxxzz[k] = -g_0_y_xxyyzz_xxxzz[k] * ab_x + g_0_y_xxyyzz_xxxxzz[k];

                g_0_y_xxxyyzz_xxyyy[k] = -g_0_y_xxyyzz_xxyyy[k] * ab_x + g_0_y_xxyyzz_xxxyyy[k];

                g_0_y_xxxyyzz_xxyyz[k] = -g_0_y_xxyyzz_xxyyz[k] * ab_x + g_0_y_xxyyzz_xxxyyz[k];

                g_0_y_xxxyyzz_xxyzz[k] = -g_0_y_xxyyzz_xxyzz[k] * ab_x + g_0_y_xxyyzz_xxxyzz[k];

                g_0_y_xxxyyzz_xxzzz[k] = -g_0_y_xxyyzz_xxzzz[k] * ab_x + g_0_y_xxyyzz_xxxzzz[k];

                g_0_y_xxxyyzz_xyyyy[k] = -g_0_y_xxyyzz_xyyyy[k] * ab_x + g_0_y_xxyyzz_xxyyyy[k];

                g_0_y_xxxyyzz_xyyyz[k] = -g_0_y_xxyyzz_xyyyz[k] * ab_x + g_0_y_xxyyzz_xxyyyz[k];

                g_0_y_xxxyyzz_xyyzz[k] = -g_0_y_xxyyzz_xyyzz[k] * ab_x + g_0_y_xxyyzz_xxyyzz[k];

                g_0_y_xxxyyzz_xyzzz[k] = -g_0_y_xxyyzz_xyzzz[k] * ab_x + g_0_y_xxyyzz_xxyzzz[k];

                g_0_y_xxxyyzz_xzzzz[k] = -g_0_y_xxyyzz_xzzzz[k] * ab_x + g_0_y_xxyyzz_xxzzzz[k];

                g_0_y_xxxyyzz_yyyyy[k] = -g_0_y_xxyyzz_yyyyy[k] * ab_x + g_0_y_xxyyzz_xyyyyy[k];

                g_0_y_xxxyyzz_yyyyz[k] = -g_0_y_xxyyzz_yyyyz[k] * ab_x + g_0_y_xxyyzz_xyyyyz[k];

                g_0_y_xxxyyzz_yyyzz[k] = -g_0_y_xxyyzz_yyyzz[k] * ab_x + g_0_y_xxyyzz_xyyyzz[k];

                g_0_y_xxxyyzz_yyzzz[k] = -g_0_y_xxyyzz_yyzzz[k] * ab_x + g_0_y_xxyyzz_xyyzzz[k];

                g_0_y_xxxyyzz_yzzzz[k] = -g_0_y_xxyyzz_yzzzz[k] * ab_x + g_0_y_xxyyzz_xyzzzz[k];

                g_0_y_xxxyyzz_zzzzz[k] = -g_0_y_xxyyzz_zzzzz[k] * ab_x + g_0_y_xxyyzz_xzzzzz[k];
            }

            /// Set up 1029-1050 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1029 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1030 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1031 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1032 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1033 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1034 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1035 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1036 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1037 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1038 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1039 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1040 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1041 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1042 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1043 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1044 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1045 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1046 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1047 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1048 * ccomps * dcomps);

            auto g_0_y_xxxyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1049 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxyzzz_xxxxx, g_0_y_xxxyzzz_xxxxy, g_0_y_xxxyzzz_xxxxz, g_0_y_xxxyzzz_xxxyy, g_0_y_xxxyzzz_xxxyz, g_0_y_xxxyzzz_xxxzz, g_0_y_xxxyzzz_xxyyy, g_0_y_xxxyzzz_xxyyz, g_0_y_xxxyzzz_xxyzz, g_0_y_xxxyzzz_xxzzz, g_0_y_xxxyzzz_xyyyy, g_0_y_xxxyzzz_xyyyz, g_0_y_xxxyzzz_xyyzz, g_0_y_xxxyzzz_xyzzz, g_0_y_xxxyzzz_xzzzz, g_0_y_xxxyzzz_yyyyy, g_0_y_xxxyzzz_yyyyz, g_0_y_xxxyzzz_yyyzz, g_0_y_xxxyzzz_yyzzz, g_0_y_xxxyzzz_yzzzz, g_0_y_xxxyzzz_zzzzz, g_0_y_xxyzzz_xxxxx, g_0_y_xxyzzz_xxxxxx, g_0_y_xxyzzz_xxxxxy, g_0_y_xxyzzz_xxxxxz, g_0_y_xxyzzz_xxxxy, g_0_y_xxyzzz_xxxxyy, g_0_y_xxyzzz_xxxxyz, g_0_y_xxyzzz_xxxxz, g_0_y_xxyzzz_xxxxzz, g_0_y_xxyzzz_xxxyy, g_0_y_xxyzzz_xxxyyy, g_0_y_xxyzzz_xxxyyz, g_0_y_xxyzzz_xxxyz, g_0_y_xxyzzz_xxxyzz, g_0_y_xxyzzz_xxxzz, g_0_y_xxyzzz_xxxzzz, g_0_y_xxyzzz_xxyyy, g_0_y_xxyzzz_xxyyyy, g_0_y_xxyzzz_xxyyyz, g_0_y_xxyzzz_xxyyz, g_0_y_xxyzzz_xxyyzz, g_0_y_xxyzzz_xxyzz, g_0_y_xxyzzz_xxyzzz, g_0_y_xxyzzz_xxzzz, g_0_y_xxyzzz_xxzzzz, g_0_y_xxyzzz_xyyyy, g_0_y_xxyzzz_xyyyyy, g_0_y_xxyzzz_xyyyyz, g_0_y_xxyzzz_xyyyz, g_0_y_xxyzzz_xyyyzz, g_0_y_xxyzzz_xyyzz, g_0_y_xxyzzz_xyyzzz, g_0_y_xxyzzz_xyzzz, g_0_y_xxyzzz_xyzzzz, g_0_y_xxyzzz_xzzzz, g_0_y_xxyzzz_xzzzzz, g_0_y_xxyzzz_yyyyy, g_0_y_xxyzzz_yyyyz, g_0_y_xxyzzz_yyyzz, g_0_y_xxyzzz_yyzzz, g_0_y_xxyzzz_yzzzz, g_0_y_xxyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxyzzz_xxxxx[k] = -g_0_y_xxyzzz_xxxxx[k] * ab_x + g_0_y_xxyzzz_xxxxxx[k];

                g_0_y_xxxyzzz_xxxxy[k] = -g_0_y_xxyzzz_xxxxy[k] * ab_x + g_0_y_xxyzzz_xxxxxy[k];

                g_0_y_xxxyzzz_xxxxz[k] = -g_0_y_xxyzzz_xxxxz[k] * ab_x + g_0_y_xxyzzz_xxxxxz[k];

                g_0_y_xxxyzzz_xxxyy[k] = -g_0_y_xxyzzz_xxxyy[k] * ab_x + g_0_y_xxyzzz_xxxxyy[k];

                g_0_y_xxxyzzz_xxxyz[k] = -g_0_y_xxyzzz_xxxyz[k] * ab_x + g_0_y_xxyzzz_xxxxyz[k];

                g_0_y_xxxyzzz_xxxzz[k] = -g_0_y_xxyzzz_xxxzz[k] * ab_x + g_0_y_xxyzzz_xxxxzz[k];

                g_0_y_xxxyzzz_xxyyy[k] = -g_0_y_xxyzzz_xxyyy[k] * ab_x + g_0_y_xxyzzz_xxxyyy[k];

                g_0_y_xxxyzzz_xxyyz[k] = -g_0_y_xxyzzz_xxyyz[k] * ab_x + g_0_y_xxyzzz_xxxyyz[k];

                g_0_y_xxxyzzz_xxyzz[k] = -g_0_y_xxyzzz_xxyzz[k] * ab_x + g_0_y_xxyzzz_xxxyzz[k];

                g_0_y_xxxyzzz_xxzzz[k] = -g_0_y_xxyzzz_xxzzz[k] * ab_x + g_0_y_xxyzzz_xxxzzz[k];

                g_0_y_xxxyzzz_xyyyy[k] = -g_0_y_xxyzzz_xyyyy[k] * ab_x + g_0_y_xxyzzz_xxyyyy[k];

                g_0_y_xxxyzzz_xyyyz[k] = -g_0_y_xxyzzz_xyyyz[k] * ab_x + g_0_y_xxyzzz_xxyyyz[k];

                g_0_y_xxxyzzz_xyyzz[k] = -g_0_y_xxyzzz_xyyzz[k] * ab_x + g_0_y_xxyzzz_xxyyzz[k];

                g_0_y_xxxyzzz_xyzzz[k] = -g_0_y_xxyzzz_xyzzz[k] * ab_x + g_0_y_xxyzzz_xxyzzz[k];

                g_0_y_xxxyzzz_xzzzz[k] = -g_0_y_xxyzzz_xzzzz[k] * ab_x + g_0_y_xxyzzz_xxzzzz[k];

                g_0_y_xxxyzzz_yyyyy[k] = -g_0_y_xxyzzz_yyyyy[k] * ab_x + g_0_y_xxyzzz_xyyyyy[k];

                g_0_y_xxxyzzz_yyyyz[k] = -g_0_y_xxyzzz_yyyyz[k] * ab_x + g_0_y_xxyzzz_xyyyyz[k];

                g_0_y_xxxyzzz_yyyzz[k] = -g_0_y_xxyzzz_yyyzz[k] * ab_x + g_0_y_xxyzzz_xyyyzz[k];

                g_0_y_xxxyzzz_yyzzz[k] = -g_0_y_xxyzzz_yyzzz[k] * ab_x + g_0_y_xxyzzz_xyyzzz[k];

                g_0_y_xxxyzzz_yzzzz[k] = -g_0_y_xxyzzz_yzzzz[k] * ab_x + g_0_y_xxyzzz_xyzzzz[k];

                g_0_y_xxxyzzz_zzzzz[k] = -g_0_y_xxyzzz_zzzzz[k] * ab_x + g_0_y_xxyzzz_xzzzzz[k];
            }

            /// Set up 1050-1071 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxxzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1050 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1051 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1052 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1053 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1054 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1055 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1056 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1057 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1058 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1059 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1060 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1061 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1062 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1063 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1064 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1065 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1066 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1067 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1068 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1069 * ccomps * dcomps);

            auto g_0_y_xxxzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1070 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxxzzzz_xxxxx, g_0_y_xxxzzzz_xxxxy, g_0_y_xxxzzzz_xxxxz, g_0_y_xxxzzzz_xxxyy, g_0_y_xxxzzzz_xxxyz, g_0_y_xxxzzzz_xxxzz, g_0_y_xxxzzzz_xxyyy, g_0_y_xxxzzzz_xxyyz, g_0_y_xxxzzzz_xxyzz, g_0_y_xxxzzzz_xxzzz, g_0_y_xxxzzzz_xyyyy, g_0_y_xxxzzzz_xyyyz, g_0_y_xxxzzzz_xyyzz, g_0_y_xxxzzzz_xyzzz, g_0_y_xxxzzzz_xzzzz, g_0_y_xxxzzzz_yyyyy, g_0_y_xxxzzzz_yyyyz, g_0_y_xxxzzzz_yyyzz, g_0_y_xxxzzzz_yyzzz, g_0_y_xxxzzzz_yzzzz, g_0_y_xxxzzzz_zzzzz, g_0_y_xxzzzz_xxxxx, g_0_y_xxzzzz_xxxxxx, g_0_y_xxzzzz_xxxxxy, g_0_y_xxzzzz_xxxxxz, g_0_y_xxzzzz_xxxxy, g_0_y_xxzzzz_xxxxyy, g_0_y_xxzzzz_xxxxyz, g_0_y_xxzzzz_xxxxz, g_0_y_xxzzzz_xxxxzz, g_0_y_xxzzzz_xxxyy, g_0_y_xxzzzz_xxxyyy, g_0_y_xxzzzz_xxxyyz, g_0_y_xxzzzz_xxxyz, g_0_y_xxzzzz_xxxyzz, g_0_y_xxzzzz_xxxzz, g_0_y_xxzzzz_xxxzzz, g_0_y_xxzzzz_xxyyy, g_0_y_xxzzzz_xxyyyy, g_0_y_xxzzzz_xxyyyz, g_0_y_xxzzzz_xxyyz, g_0_y_xxzzzz_xxyyzz, g_0_y_xxzzzz_xxyzz, g_0_y_xxzzzz_xxyzzz, g_0_y_xxzzzz_xxzzz, g_0_y_xxzzzz_xxzzzz, g_0_y_xxzzzz_xyyyy, g_0_y_xxzzzz_xyyyyy, g_0_y_xxzzzz_xyyyyz, g_0_y_xxzzzz_xyyyz, g_0_y_xxzzzz_xyyyzz, g_0_y_xxzzzz_xyyzz, g_0_y_xxzzzz_xyyzzz, g_0_y_xxzzzz_xyzzz, g_0_y_xxzzzz_xyzzzz, g_0_y_xxzzzz_xzzzz, g_0_y_xxzzzz_xzzzzz, g_0_y_xxzzzz_yyyyy, g_0_y_xxzzzz_yyyyz, g_0_y_xxzzzz_yyyzz, g_0_y_xxzzzz_yyzzz, g_0_y_xxzzzz_yzzzz, g_0_y_xxzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxxzzzz_xxxxx[k] = -g_0_y_xxzzzz_xxxxx[k] * ab_x + g_0_y_xxzzzz_xxxxxx[k];

                g_0_y_xxxzzzz_xxxxy[k] = -g_0_y_xxzzzz_xxxxy[k] * ab_x + g_0_y_xxzzzz_xxxxxy[k];

                g_0_y_xxxzzzz_xxxxz[k] = -g_0_y_xxzzzz_xxxxz[k] * ab_x + g_0_y_xxzzzz_xxxxxz[k];

                g_0_y_xxxzzzz_xxxyy[k] = -g_0_y_xxzzzz_xxxyy[k] * ab_x + g_0_y_xxzzzz_xxxxyy[k];

                g_0_y_xxxzzzz_xxxyz[k] = -g_0_y_xxzzzz_xxxyz[k] * ab_x + g_0_y_xxzzzz_xxxxyz[k];

                g_0_y_xxxzzzz_xxxzz[k] = -g_0_y_xxzzzz_xxxzz[k] * ab_x + g_0_y_xxzzzz_xxxxzz[k];

                g_0_y_xxxzzzz_xxyyy[k] = -g_0_y_xxzzzz_xxyyy[k] * ab_x + g_0_y_xxzzzz_xxxyyy[k];

                g_0_y_xxxzzzz_xxyyz[k] = -g_0_y_xxzzzz_xxyyz[k] * ab_x + g_0_y_xxzzzz_xxxyyz[k];

                g_0_y_xxxzzzz_xxyzz[k] = -g_0_y_xxzzzz_xxyzz[k] * ab_x + g_0_y_xxzzzz_xxxyzz[k];

                g_0_y_xxxzzzz_xxzzz[k] = -g_0_y_xxzzzz_xxzzz[k] * ab_x + g_0_y_xxzzzz_xxxzzz[k];

                g_0_y_xxxzzzz_xyyyy[k] = -g_0_y_xxzzzz_xyyyy[k] * ab_x + g_0_y_xxzzzz_xxyyyy[k];

                g_0_y_xxxzzzz_xyyyz[k] = -g_0_y_xxzzzz_xyyyz[k] * ab_x + g_0_y_xxzzzz_xxyyyz[k];

                g_0_y_xxxzzzz_xyyzz[k] = -g_0_y_xxzzzz_xyyzz[k] * ab_x + g_0_y_xxzzzz_xxyyzz[k];

                g_0_y_xxxzzzz_xyzzz[k] = -g_0_y_xxzzzz_xyzzz[k] * ab_x + g_0_y_xxzzzz_xxyzzz[k];

                g_0_y_xxxzzzz_xzzzz[k] = -g_0_y_xxzzzz_xzzzz[k] * ab_x + g_0_y_xxzzzz_xxzzzz[k];

                g_0_y_xxxzzzz_yyyyy[k] = -g_0_y_xxzzzz_yyyyy[k] * ab_x + g_0_y_xxzzzz_xyyyyy[k];

                g_0_y_xxxzzzz_yyyyz[k] = -g_0_y_xxzzzz_yyyyz[k] * ab_x + g_0_y_xxzzzz_xyyyyz[k];

                g_0_y_xxxzzzz_yyyzz[k] = -g_0_y_xxzzzz_yyyzz[k] * ab_x + g_0_y_xxzzzz_xyyyzz[k];

                g_0_y_xxxzzzz_yyzzz[k] = -g_0_y_xxzzzz_yyzzz[k] * ab_x + g_0_y_xxzzzz_xyyzzz[k];

                g_0_y_xxxzzzz_yzzzz[k] = -g_0_y_xxzzzz_yzzzz[k] * ab_x + g_0_y_xxzzzz_xyzzzz[k];

                g_0_y_xxxzzzz_zzzzz[k] = -g_0_y_xxzzzz_zzzzz[k] * ab_x + g_0_y_xxzzzz_xzzzzz[k];
            }

            /// Set up 1071-1092 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1071 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1072 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1073 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1074 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1075 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1076 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1077 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1078 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1079 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1080 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1081 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1082 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1083 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1084 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1085 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1086 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1087 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1088 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1089 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1090 * ccomps * dcomps);

            auto g_0_y_xxyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1091 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxyyyyy_xxxxx, g_0_y_xxyyyyy_xxxxy, g_0_y_xxyyyyy_xxxxz, g_0_y_xxyyyyy_xxxyy, g_0_y_xxyyyyy_xxxyz, g_0_y_xxyyyyy_xxxzz, g_0_y_xxyyyyy_xxyyy, g_0_y_xxyyyyy_xxyyz, g_0_y_xxyyyyy_xxyzz, g_0_y_xxyyyyy_xxzzz, g_0_y_xxyyyyy_xyyyy, g_0_y_xxyyyyy_xyyyz, g_0_y_xxyyyyy_xyyzz, g_0_y_xxyyyyy_xyzzz, g_0_y_xxyyyyy_xzzzz, g_0_y_xxyyyyy_yyyyy, g_0_y_xxyyyyy_yyyyz, g_0_y_xxyyyyy_yyyzz, g_0_y_xxyyyyy_yyzzz, g_0_y_xxyyyyy_yzzzz, g_0_y_xxyyyyy_zzzzz, g_0_y_xyyyyy_xxxxx, g_0_y_xyyyyy_xxxxxx, g_0_y_xyyyyy_xxxxxy, g_0_y_xyyyyy_xxxxxz, g_0_y_xyyyyy_xxxxy, g_0_y_xyyyyy_xxxxyy, g_0_y_xyyyyy_xxxxyz, g_0_y_xyyyyy_xxxxz, g_0_y_xyyyyy_xxxxzz, g_0_y_xyyyyy_xxxyy, g_0_y_xyyyyy_xxxyyy, g_0_y_xyyyyy_xxxyyz, g_0_y_xyyyyy_xxxyz, g_0_y_xyyyyy_xxxyzz, g_0_y_xyyyyy_xxxzz, g_0_y_xyyyyy_xxxzzz, g_0_y_xyyyyy_xxyyy, g_0_y_xyyyyy_xxyyyy, g_0_y_xyyyyy_xxyyyz, g_0_y_xyyyyy_xxyyz, g_0_y_xyyyyy_xxyyzz, g_0_y_xyyyyy_xxyzz, g_0_y_xyyyyy_xxyzzz, g_0_y_xyyyyy_xxzzz, g_0_y_xyyyyy_xxzzzz, g_0_y_xyyyyy_xyyyy, g_0_y_xyyyyy_xyyyyy, g_0_y_xyyyyy_xyyyyz, g_0_y_xyyyyy_xyyyz, g_0_y_xyyyyy_xyyyzz, g_0_y_xyyyyy_xyyzz, g_0_y_xyyyyy_xyyzzz, g_0_y_xyyyyy_xyzzz, g_0_y_xyyyyy_xyzzzz, g_0_y_xyyyyy_xzzzz, g_0_y_xyyyyy_xzzzzz, g_0_y_xyyyyy_yyyyy, g_0_y_xyyyyy_yyyyz, g_0_y_xyyyyy_yyyzz, g_0_y_xyyyyy_yyzzz, g_0_y_xyyyyy_yzzzz, g_0_y_xyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxyyyyy_xxxxx[k] = -g_0_y_xyyyyy_xxxxx[k] * ab_x + g_0_y_xyyyyy_xxxxxx[k];

                g_0_y_xxyyyyy_xxxxy[k] = -g_0_y_xyyyyy_xxxxy[k] * ab_x + g_0_y_xyyyyy_xxxxxy[k];

                g_0_y_xxyyyyy_xxxxz[k] = -g_0_y_xyyyyy_xxxxz[k] * ab_x + g_0_y_xyyyyy_xxxxxz[k];

                g_0_y_xxyyyyy_xxxyy[k] = -g_0_y_xyyyyy_xxxyy[k] * ab_x + g_0_y_xyyyyy_xxxxyy[k];

                g_0_y_xxyyyyy_xxxyz[k] = -g_0_y_xyyyyy_xxxyz[k] * ab_x + g_0_y_xyyyyy_xxxxyz[k];

                g_0_y_xxyyyyy_xxxzz[k] = -g_0_y_xyyyyy_xxxzz[k] * ab_x + g_0_y_xyyyyy_xxxxzz[k];

                g_0_y_xxyyyyy_xxyyy[k] = -g_0_y_xyyyyy_xxyyy[k] * ab_x + g_0_y_xyyyyy_xxxyyy[k];

                g_0_y_xxyyyyy_xxyyz[k] = -g_0_y_xyyyyy_xxyyz[k] * ab_x + g_0_y_xyyyyy_xxxyyz[k];

                g_0_y_xxyyyyy_xxyzz[k] = -g_0_y_xyyyyy_xxyzz[k] * ab_x + g_0_y_xyyyyy_xxxyzz[k];

                g_0_y_xxyyyyy_xxzzz[k] = -g_0_y_xyyyyy_xxzzz[k] * ab_x + g_0_y_xyyyyy_xxxzzz[k];

                g_0_y_xxyyyyy_xyyyy[k] = -g_0_y_xyyyyy_xyyyy[k] * ab_x + g_0_y_xyyyyy_xxyyyy[k];

                g_0_y_xxyyyyy_xyyyz[k] = -g_0_y_xyyyyy_xyyyz[k] * ab_x + g_0_y_xyyyyy_xxyyyz[k];

                g_0_y_xxyyyyy_xyyzz[k] = -g_0_y_xyyyyy_xyyzz[k] * ab_x + g_0_y_xyyyyy_xxyyzz[k];

                g_0_y_xxyyyyy_xyzzz[k] = -g_0_y_xyyyyy_xyzzz[k] * ab_x + g_0_y_xyyyyy_xxyzzz[k];

                g_0_y_xxyyyyy_xzzzz[k] = -g_0_y_xyyyyy_xzzzz[k] * ab_x + g_0_y_xyyyyy_xxzzzz[k];

                g_0_y_xxyyyyy_yyyyy[k] = -g_0_y_xyyyyy_yyyyy[k] * ab_x + g_0_y_xyyyyy_xyyyyy[k];

                g_0_y_xxyyyyy_yyyyz[k] = -g_0_y_xyyyyy_yyyyz[k] * ab_x + g_0_y_xyyyyy_xyyyyz[k];

                g_0_y_xxyyyyy_yyyzz[k] = -g_0_y_xyyyyy_yyyzz[k] * ab_x + g_0_y_xyyyyy_xyyyzz[k];

                g_0_y_xxyyyyy_yyzzz[k] = -g_0_y_xyyyyy_yyzzz[k] * ab_x + g_0_y_xyyyyy_xyyzzz[k];

                g_0_y_xxyyyyy_yzzzz[k] = -g_0_y_xyyyyy_yzzzz[k] * ab_x + g_0_y_xyyyyy_xyzzzz[k];

                g_0_y_xxyyyyy_zzzzz[k] = -g_0_y_xyyyyy_zzzzz[k] * ab_x + g_0_y_xyyyyy_xzzzzz[k];
            }

            /// Set up 1092-1113 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1092 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1093 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1094 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1095 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1096 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1097 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1098 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1099 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1100 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1101 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1102 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1103 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1104 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1105 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1106 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1107 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1108 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1109 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1110 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1111 * ccomps * dcomps);

            auto g_0_y_xxyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1112 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxyyyyz_xxxxx, g_0_y_xxyyyyz_xxxxy, g_0_y_xxyyyyz_xxxxz, g_0_y_xxyyyyz_xxxyy, g_0_y_xxyyyyz_xxxyz, g_0_y_xxyyyyz_xxxzz, g_0_y_xxyyyyz_xxyyy, g_0_y_xxyyyyz_xxyyz, g_0_y_xxyyyyz_xxyzz, g_0_y_xxyyyyz_xxzzz, g_0_y_xxyyyyz_xyyyy, g_0_y_xxyyyyz_xyyyz, g_0_y_xxyyyyz_xyyzz, g_0_y_xxyyyyz_xyzzz, g_0_y_xxyyyyz_xzzzz, g_0_y_xxyyyyz_yyyyy, g_0_y_xxyyyyz_yyyyz, g_0_y_xxyyyyz_yyyzz, g_0_y_xxyyyyz_yyzzz, g_0_y_xxyyyyz_yzzzz, g_0_y_xxyyyyz_zzzzz, g_0_y_xyyyyz_xxxxx, g_0_y_xyyyyz_xxxxxx, g_0_y_xyyyyz_xxxxxy, g_0_y_xyyyyz_xxxxxz, g_0_y_xyyyyz_xxxxy, g_0_y_xyyyyz_xxxxyy, g_0_y_xyyyyz_xxxxyz, g_0_y_xyyyyz_xxxxz, g_0_y_xyyyyz_xxxxzz, g_0_y_xyyyyz_xxxyy, g_0_y_xyyyyz_xxxyyy, g_0_y_xyyyyz_xxxyyz, g_0_y_xyyyyz_xxxyz, g_0_y_xyyyyz_xxxyzz, g_0_y_xyyyyz_xxxzz, g_0_y_xyyyyz_xxxzzz, g_0_y_xyyyyz_xxyyy, g_0_y_xyyyyz_xxyyyy, g_0_y_xyyyyz_xxyyyz, g_0_y_xyyyyz_xxyyz, g_0_y_xyyyyz_xxyyzz, g_0_y_xyyyyz_xxyzz, g_0_y_xyyyyz_xxyzzz, g_0_y_xyyyyz_xxzzz, g_0_y_xyyyyz_xxzzzz, g_0_y_xyyyyz_xyyyy, g_0_y_xyyyyz_xyyyyy, g_0_y_xyyyyz_xyyyyz, g_0_y_xyyyyz_xyyyz, g_0_y_xyyyyz_xyyyzz, g_0_y_xyyyyz_xyyzz, g_0_y_xyyyyz_xyyzzz, g_0_y_xyyyyz_xyzzz, g_0_y_xyyyyz_xyzzzz, g_0_y_xyyyyz_xzzzz, g_0_y_xyyyyz_xzzzzz, g_0_y_xyyyyz_yyyyy, g_0_y_xyyyyz_yyyyz, g_0_y_xyyyyz_yyyzz, g_0_y_xyyyyz_yyzzz, g_0_y_xyyyyz_yzzzz, g_0_y_xyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxyyyyz_xxxxx[k] = -g_0_y_xyyyyz_xxxxx[k] * ab_x + g_0_y_xyyyyz_xxxxxx[k];

                g_0_y_xxyyyyz_xxxxy[k] = -g_0_y_xyyyyz_xxxxy[k] * ab_x + g_0_y_xyyyyz_xxxxxy[k];

                g_0_y_xxyyyyz_xxxxz[k] = -g_0_y_xyyyyz_xxxxz[k] * ab_x + g_0_y_xyyyyz_xxxxxz[k];

                g_0_y_xxyyyyz_xxxyy[k] = -g_0_y_xyyyyz_xxxyy[k] * ab_x + g_0_y_xyyyyz_xxxxyy[k];

                g_0_y_xxyyyyz_xxxyz[k] = -g_0_y_xyyyyz_xxxyz[k] * ab_x + g_0_y_xyyyyz_xxxxyz[k];

                g_0_y_xxyyyyz_xxxzz[k] = -g_0_y_xyyyyz_xxxzz[k] * ab_x + g_0_y_xyyyyz_xxxxzz[k];

                g_0_y_xxyyyyz_xxyyy[k] = -g_0_y_xyyyyz_xxyyy[k] * ab_x + g_0_y_xyyyyz_xxxyyy[k];

                g_0_y_xxyyyyz_xxyyz[k] = -g_0_y_xyyyyz_xxyyz[k] * ab_x + g_0_y_xyyyyz_xxxyyz[k];

                g_0_y_xxyyyyz_xxyzz[k] = -g_0_y_xyyyyz_xxyzz[k] * ab_x + g_0_y_xyyyyz_xxxyzz[k];

                g_0_y_xxyyyyz_xxzzz[k] = -g_0_y_xyyyyz_xxzzz[k] * ab_x + g_0_y_xyyyyz_xxxzzz[k];

                g_0_y_xxyyyyz_xyyyy[k] = -g_0_y_xyyyyz_xyyyy[k] * ab_x + g_0_y_xyyyyz_xxyyyy[k];

                g_0_y_xxyyyyz_xyyyz[k] = -g_0_y_xyyyyz_xyyyz[k] * ab_x + g_0_y_xyyyyz_xxyyyz[k];

                g_0_y_xxyyyyz_xyyzz[k] = -g_0_y_xyyyyz_xyyzz[k] * ab_x + g_0_y_xyyyyz_xxyyzz[k];

                g_0_y_xxyyyyz_xyzzz[k] = -g_0_y_xyyyyz_xyzzz[k] * ab_x + g_0_y_xyyyyz_xxyzzz[k];

                g_0_y_xxyyyyz_xzzzz[k] = -g_0_y_xyyyyz_xzzzz[k] * ab_x + g_0_y_xyyyyz_xxzzzz[k];

                g_0_y_xxyyyyz_yyyyy[k] = -g_0_y_xyyyyz_yyyyy[k] * ab_x + g_0_y_xyyyyz_xyyyyy[k];

                g_0_y_xxyyyyz_yyyyz[k] = -g_0_y_xyyyyz_yyyyz[k] * ab_x + g_0_y_xyyyyz_xyyyyz[k];

                g_0_y_xxyyyyz_yyyzz[k] = -g_0_y_xyyyyz_yyyzz[k] * ab_x + g_0_y_xyyyyz_xyyyzz[k];

                g_0_y_xxyyyyz_yyzzz[k] = -g_0_y_xyyyyz_yyzzz[k] * ab_x + g_0_y_xyyyyz_xyyzzz[k];

                g_0_y_xxyyyyz_yzzzz[k] = -g_0_y_xyyyyz_yzzzz[k] * ab_x + g_0_y_xyyyyz_xyzzzz[k];

                g_0_y_xxyyyyz_zzzzz[k] = -g_0_y_xyyyyz_zzzzz[k] * ab_x + g_0_y_xyyyyz_xzzzzz[k];
            }

            /// Set up 1113-1134 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1113 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1114 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1115 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1116 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1117 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1118 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1119 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1120 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1121 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1122 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1123 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1124 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1125 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1126 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1127 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1128 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1129 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1130 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1131 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1132 * ccomps * dcomps);

            auto g_0_y_xxyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1133 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxyyyzz_xxxxx, g_0_y_xxyyyzz_xxxxy, g_0_y_xxyyyzz_xxxxz, g_0_y_xxyyyzz_xxxyy, g_0_y_xxyyyzz_xxxyz, g_0_y_xxyyyzz_xxxzz, g_0_y_xxyyyzz_xxyyy, g_0_y_xxyyyzz_xxyyz, g_0_y_xxyyyzz_xxyzz, g_0_y_xxyyyzz_xxzzz, g_0_y_xxyyyzz_xyyyy, g_0_y_xxyyyzz_xyyyz, g_0_y_xxyyyzz_xyyzz, g_0_y_xxyyyzz_xyzzz, g_0_y_xxyyyzz_xzzzz, g_0_y_xxyyyzz_yyyyy, g_0_y_xxyyyzz_yyyyz, g_0_y_xxyyyzz_yyyzz, g_0_y_xxyyyzz_yyzzz, g_0_y_xxyyyzz_yzzzz, g_0_y_xxyyyzz_zzzzz, g_0_y_xyyyzz_xxxxx, g_0_y_xyyyzz_xxxxxx, g_0_y_xyyyzz_xxxxxy, g_0_y_xyyyzz_xxxxxz, g_0_y_xyyyzz_xxxxy, g_0_y_xyyyzz_xxxxyy, g_0_y_xyyyzz_xxxxyz, g_0_y_xyyyzz_xxxxz, g_0_y_xyyyzz_xxxxzz, g_0_y_xyyyzz_xxxyy, g_0_y_xyyyzz_xxxyyy, g_0_y_xyyyzz_xxxyyz, g_0_y_xyyyzz_xxxyz, g_0_y_xyyyzz_xxxyzz, g_0_y_xyyyzz_xxxzz, g_0_y_xyyyzz_xxxzzz, g_0_y_xyyyzz_xxyyy, g_0_y_xyyyzz_xxyyyy, g_0_y_xyyyzz_xxyyyz, g_0_y_xyyyzz_xxyyz, g_0_y_xyyyzz_xxyyzz, g_0_y_xyyyzz_xxyzz, g_0_y_xyyyzz_xxyzzz, g_0_y_xyyyzz_xxzzz, g_0_y_xyyyzz_xxzzzz, g_0_y_xyyyzz_xyyyy, g_0_y_xyyyzz_xyyyyy, g_0_y_xyyyzz_xyyyyz, g_0_y_xyyyzz_xyyyz, g_0_y_xyyyzz_xyyyzz, g_0_y_xyyyzz_xyyzz, g_0_y_xyyyzz_xyyzzz, g_0_y_xyyyzz_xyzzz, g_0_y_xyyyzz_xyzzzz, g_0_y_xyyyzz_xzzzz, g_0_y_xyyyzz_xzzzzz, g_0_y_xyyyzz_yyyyy, g_0_y_xyyyzz_yyyyz, g_0_y_xyyyzz_yyyzz, g_0_y_xyyyzz_yyzzz, g_0_y_xyyyzz_yzzzz, g_0_y_xyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxyyyzz_xxxxx[k] = -g_0_y_xyyyzz_xxxxx[k] * ab_x + g_0_y_xyyyzz_xxxxxx[k];

                g_0_y_xxyyyzz_xxxxy[k] = -g_0_y_xyyyzz_xxxxy[k] * ab_x + g_0_y_xyyyzz_xxxxxy[k];

                g_0_y_xxyyyzz_xxxxz[k] = -g_0_y_xyyyzz_xxxxz[k] * ab_x + g_0_y_xyyyzz_xxxxxz[k];

                g_0_y_xxyyyzz_xxxyy[k] = -g_0_y_xyyyzz_xxxyy[k] * ab_x + g_0_y_xyyyzz_xxxxyy[k];

                g_0_y_xxyyyzz_xxxyz[k] = -g_0_y_xyyyzz_xxxyz[k] * ab_x + g_0_y_xyyyzz_xxxxyz[k];

                g_0_y_xxyyyzz_xxxzz[k] = -g_0_y_xyyyzz_xxxzz[k] * ab_x + g_0_y_xyyyzz_xxxxzz[k];

                g_0_y_xxyyyzz_xxyyy[k] = -g_0_y_xyyyzz_xxyyy[k] * ab_x + g_0_y_xyyyzz_xxxyyy[k];

                g_0_y_xxyyyzz_xxyyz[k] = -g_0_y_xyyyzz_xxyyz[k] * ab_x + g_0_y_xyyyzz_xxxyyz[k];

                g_0_y_xxyyyzz_xxyzz[k] = -g_0_y_xyyyzz_xxyzz[k] * ab_x + g_0_y_xyyyzz_xxxyzz[k];

                g_0_y_xxyyyzz_xxzzz[k] = -g_0_y_xyyyzz_xxzzz[k] * ab_x + g_0_y_xyyyzz_xxxzzz[k];

                g_0_y_xxyyyzz_xyyyy[k] = -g_0_y_xyyyzz_xyyyy[k] * ab_x + g_0_y_xyyyzz_xxyyyy[k];

                g_0_y_xxyyyzz_xyyyz[k] = -g_0_y_xyyyzz_xyyyz[k] * ab_x + g_0_y_xyyyzz_xxyyyz[k];

                g_0_y_xxyyyzz_xyyzz[k] = -g_0_y_xyyyzz_xyyzz[k] * ab_x + g_0_y_xyyyzz_xxyyzz[k];

                g_0_y_xxyyyzz_xyzzz[k] = -g_0_y_xyyyzz_xyzzz[k] * ab_x + g_0_y_xyyyzz_xxyzzz[k];

                g_0_y_xxyyyzz_xzzzz[k] = -g_0_y_xyyyzz_xzzzz[k] * ab_x + g_0_y_xyyyzz_xxzzzz[k];

                g_0_y_xxyyyzz_yyyyy[k] = -g_0_y_xyyyzz_yyyyy[k] * ab_x + g_0_y_xyyyzz_xyyyyy[k];

                g_0_y_xxyyyzz_yyyyz[k] = -g_0_y_xyyyzz_yyyyz[k] * ab_x + g_0_y_xyyyzz_xyyyyz[k];

                g_0_y_xxyyyzz_yyyzz[k] = -g_0_y_xyyyzz_yyyzz[k] * ab_x + g_0_y_xyyyzz_xyyyzz[k];

                g_0_y_xxyyyzz_yyzzz[k] = -g_0_y_xyyyzz_yyzzz[k] * ab_x + g_0_y_xyyyzz_xyyzzz[k];

                g_0_y_xxyyyzz_yzzzz[k] = -g_0_y_xyyyzz_yzzzz[k] * ab_x + g_0_y_xyyyzz_xyzzzz[k];

                g_0_y_xxyyyzz_zzzzz[k] = -g_0_y_xyyyzz_zzzzz[k] * ab_x + g_0_y_xyyyzz_xzzzzz[k];
            }

            /// Set up 1134-1155 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1134 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1135 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1136 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1137 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1138 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1139 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1140 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1141 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1142 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1143 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1144 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1145 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1146 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1147 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1148 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1149 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1150 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1151 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1152 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1153 * ccomps * dcomps);

            auto g_0_y_xxyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1154 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxyyzzz_xxxxx, g_0_y_xxyyzzz_xxxxy, g_0_y_xxyyzzz_xxxxz, g_0_y_xxyyzzz_xxxyy, g_0_y_xxyyzzz_xxxyz, g_0_y_xxyyzzz_xxxzz, g_0_y_xxyyzzz_xxyyy, g_0_y_xxyyzzz_xxyyz, g_0_y_xxyyzzz_xxyzz, g_0_y_xxyyzzz_xxzzz, g_0_y_xxyyzzz_xyyyy, g_0_y_xxyyzzz_xyyyz, g_0_y_xxyyzzz_xyyzz, g_0_y_xxyyzzz_xyzzz, g_0_y_xxyyzzz_xzzzz, g_0_y_xxyyzzz_yyyyy, g_0_y_xxyyzzz_yyyyz, g_0_y_xxyyzzz_yyyzz, g_0_y_xxyyzzz_yyzzz, g_0_y_xxyyzzz_yzzzz, g_0_y_xxyyzzz_zzzzz, g_0_y_xyyzzz_xxxxx, g_0_y_xyyzzz_xxxxxx, g_0_y_xyyzzz_xxxxxy, g_0_y_xyyzzz_xxxxxz, g_0_y_xyyzzz_xxxxy, g_0_y_xyyzzz_xxxxyy, g_0_y_xyyzzz_xxxxyz, g_0_y_xyyzzz_xxxxz, g_0_y_xyyzzz_xxxxzz, g_0_y_xyyzzz_xxxyy, g_0_y_xyyzzz_xxxyyy, g_0_y_xyyzzz_xxxyyz, g_0_y_xyyzzz_xxxyz, g_0_y_xyyzzz_xxxyzz, g_0_y_xyyzzz_xxxzz, g_0_y_xyyzzz_xxxzzz, g_0_y_xyyzzz_xxyyy, g_0_y_xyyzzz_xxyyyy, g_0_y_xyyzzz_xxyyyz, g_0_y_xyyzzz_xxyyz, g_0_y_xyyzzz_xxyyzz, g_0_y_xyyzzz_xxyzz, g_0_y_xyyzzz_xxyzzz, g_0_y_xyyzzz_xxzzz, g_0_y_xyyzzz_xxzzzz, g_0_y_xyyzzz_xyyyy, g_0_y_xyyzzz_xyyyyy, g_0_y_xyyzzz_xyyyyz, g_0_y_xyyzzz_xyyyz, g_0_y_xyyzzz_xyyyzz, g_0_y_xyyzzz_xyyzz, g_0_y_xyyzzz_xyyzzz, g_0_y_xyyzzz_xyzzz, g_0_y_xyyzzz_xyzzzz, g_0_y_xyyzzz_xzzzz, g_0_y_xyyzzz_xzzzzz, g_0_y_xyyzzz_yyyyy, g_0_y_xyyzzz_yyyyz, g_0_y_xyyzzz_yyyzz, g_0_y_xyyzzz_yyzzz, g_0_y_xyyzzz_yzzzz, g_0_y_xyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxyyzzz_xxxxx[k] = -g_0_y_xyyzzz_xxxxx[k] * ab_x + g_0_y_xyyzzz_xxxxxx[k];

                g_0_y_xxyyzzz_xxxxy[k] = -g_0_y_xyyzzz_xxxxy[k] * ab_x + g_0_y_xyyzzz_xxxxxy[k];

                g_0_y_xxyyzzz_xxxxz[k] = -g_0_y_xyyzzz_xxxxz[k] * ab_x + g_0_y_xyyzzz_xxxxxz[k];

                g_0_y_xxyyzzz_xxxyy[k] = -g_0_y_xyyzzz_xxxyy[k] * ab_x + g_0_y_xyyzzz_xxxxyy[k];

                g_0_y_xxyyzzz_xxxyz[k] = -g_0_y_xyyzzz_xxxyz[k] * ab_x + g_0_y_xyyzzz_xxxxyz[k];

                g_0_y_xxyyzzz_xxxzz[k] = -g_0_y_xyyzzz_xxxzz[k] * ab_x + g_0_y_xyyzzz_xxxxzz[k];

                g_0_y_xxyyzzz_xxyyy[k] = -g_0_y_xyyzzz_xxyyy[k] * ab_x + g_0_y_xyyzzz_xxxyyy[k];

                g_0_y_xxyyzzz_xxyyz[k] = -g_0_y_xyyzzz_xxyyz[k] * ab_x + g_0_y_xyyzzz_xxxyyz[k];

                g_0_y_xxyyzzz_xxyzz[k] = -g_0_y_xyyzzz_xxyzz[k] * ab_x + g_0_y_xyyzzz_xxxyzz[k];

                g_0_y_xxyyzzz_xxzzz[k] = -g_0_y_xyyzzz_xxzzz[k] * ab_x + g_0_y_xyyzzz_xxxzzz[k];

                g_0_y_xxyyzzz_xyyyy[k] = -g_0_y_xyyzzz_xyyyy[k] * ab_x + g_0_y_xyyzzz_xxyyyy[k];

                g_0_y_xxyyzzz_xyyyz[k] = -g_0_y_xyyzzz_xyyyz[k] * ab_x + g_0_y_xyyzzz_xxyyyz[k];

                g_0_y_xxyyzzz_xyyzz[k] = -g_0_y_xyyzzz_xyyzz[k] * ab_x + g_0_y_xyyzzz_xxyyzz[k];

                g_0_y_xxyyzzz_xyzzz[k] = -g_0_y_xyyzzz_xyzzz[k] * ab_x + g_0_y_xyyzzz_xxyzzz[k];

                g_0_y_xxyyzzz_xzzzz[k] = -g_0_y_xyyzzz_xzzzz[k] * ab_x + g_0_y_xyyzzz_xxzzzz[k];

                g_0_y_xxyyzzz_yyyyy[k] = -g_0_y_xyyzzz_yyyyy[k] * ab_x + g_0_y_xyyzzz_xyyyyy[k];

                g_0_y_xxyyzzz_yyyyz[k] = -g_0_y_xyyzzz_yyyyz[k] * ab_x + g_0_y_xyyzzz_xyyyyz[k];

                g_0_y_xxyyzzz_yyyzz[k] = -g_0_y_xyyzzz_yyyzz[k] * ab_x + g_0_y_xyyzzz_xyyyzz[k];

                g_0_y_xxyyzzz_yyzzz[k] = -g_0_y_xyyzzz_yyzzz[k] * ab_x + g_0_y_xyyzzz_xyyzzz[k];

                g_0_y_xxyyzzz_yzzzz[k] = -g_0_y_xyyzzz_yzzzz[k] * ab_x + g_0_y_xyyzzz_xyzzzz[k];

                g_0_y_xxyyzzz_zzzzz[k] = -g_0_y_xyyzzz_zzzzz[k] * ab_x + g_0_y_xyyzzz_xzzzzz[k];
            }

            /// Set up 1155-1176 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1155 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1156 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1157 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1158 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1159 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1160 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1161 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1162 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1163 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1164 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1165 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1166 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1167 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1168 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1169 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1170 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1171 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1172 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1173 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1174 * ccomps * dcomps);

            auto g_0_y_xxyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1175 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxyzzzz_xxxxx, g_0_y_xxyzzzz_xxxxy, g_0_y_xxyzzzz_xxxxz, g_0_y_xxyzzzz_xxxyy, g_0_y_xxyzzzz_xxxyz, g_0_y_xxyzzzz_xxxzz, g_0_y_xxyzzzz_xxyyy, g_0_y_xxyzzzz_xxyyz, g_0_y_xxyzzzz_xxyzz, g_0_y_xxyzzzz_xxzzz, g_0_y_xxyzzzz_xyyyy, g_0_y_xxyzzzz_xyyyz, g_0_y_xxyzzzz_xyyzz, g_0_y_xxyzzzz_xyzzz, g_0_y_xxyzzzz_xzzzz, g_0_y_xxyzzzz_yyyyy, g_0_y_xxyzzzz_yyyyz, g_0_y_xxyzzzz_yyyzz, g_0_y_xxyzzzz_yyzzz, g_0_y_xxyzzzz_yzzzz, g_0_y_xxyzzzz_zzzzz, g_0_y_xyzzzz_xxxxx, g_0_y_xyzzzz_xxxxxx, g_0_y_xyzzzz_xxxxxy, g_0_y_xyzzzz_xxxxxz, g_0_y_xyzzzz_xxxxy, g_0_y_xyzzzz_xxxxyy, g_0_y_xyzzzz_xxxxyz, g_0_y_xyzzzz_xxxxz, g_0_y_xyzzzz_xxxxzz, g_0_y_xyzzzz_xxxyy, g_0_y_xyzzzz_xxxyyy, g_0_y_xyzzzz_xxxyyz, g_0_y_xyzzzz_xxxyz, g_0_y_xyzzzz_xxxyzz, g_0_y_xyzzzz_xxxzz, g_0_y_xyzzzz_xxxzzz, g_0_y_xyzzzz_xxyyy, g_0_y_xyzzzz_xxyyyy, g_0_y_xyzzzz_xxyyyz, g_0_y_xyzzzz_xxyyz, g_0_y_xyzzzz_xxyyzz, g_0_y_xyzzzz_xxyzz, g_0_y_xyzzzz_xxyzzz, g_0_y_xyzzzz_xxzzz, g_0_y_xyzzzz_xxzzzz, g_0_y_xyzzzz_xyyyy, g_0_y_xyzzzz_xyyyyy, g_0_y_xyzzzz_xyyyyz, g_0_y_xyzzzz_xyyyz, g_0_y_xyzzzz_xyyyzz, g_0_y_xyzzzz_xyyzz, g_0_y_xyzzzz_xyyzzz, g_0_y_xyzzzz_xyzzz, g_0_y_xyzzzz_xyzzzz, g_0_y_xyzzzz_xzzzz, g_0_y_xyzzzz_xzzzzz, g_0_y_xyzzzz_yyyyy, g_0_y_xyzzzz_yyyyz, g_0_y_xyzzzz_yyyzz, g_0_y_xyzzzz_yyzzz, g_0_y_xyzzzz_yzzzz, g_0_y_xyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxyzzzz_xxxxx[k] = -g_0_y_xyzzzz_xxxxx[k] * ab_x + g_0_y_xyzzzz_xxxxxx[k];

                g_0_y_xxyzzzz_xxxxy[k] = -g_0_y_xyzzzz_xxxxy[k] * ab_x + g_0_y_xyzzzz_xxxxxy[k];

                g_0_y_xxyzzzz_xxxxz[k] = -g_0_y_xyzzzz_xxxxz[k] * ab_x + g_0_y_xyzzzz_xxxxxz[k];

                g_0_y_xxyzzzz_xxxyy[k] = -g_0_y_xyzzzz_xxxyy[k] * ab_x + g_0_y_xyzzzz_xxxxyy[k];

                g_0_y_xxyzzzz_xxxyz[k] = -g_0_y_xyzzzz_xxxyz[k] * ab_x + g_0_y_xyzzzz_xxxxyz[k];

                g_0_y_xxyzzzz_xxxzz[k] = -g_0_y_xyzzzz_xxxzz[k] * ab_x + g_0_y_xyzzzz_xxxxzz[k];

                g_0_y_xxyzzzz_xxyyy[k] = -g_0_y_xyzzzz_xxyyy[k] * ab_x + g_0_y_xyzzzz_xxxyyy[k];

                g_0_y_xxyzzzz_xxyyz[k] = -g_0_y_xyzzzz_xxyyz[k] * ab_x + g_0_y_xyzzzz_xxxyyz[k];

                g_0_y_xxyzzzz_xxyzz[k] = -g_0_y_xyzzzz_xxyzz[k] * ab_x + g_0_y_xyzzzz_xxxyzz[k];

                g_0_y_xxyzzzz_xxzzz[k] = -g_0_y_xyzzzz_xxzzz[k] * ab_x + g_0_y_xyzzzz_xxxzzz[k];

                g_0_y_xxyzzzz_xyyyy[k] = -g_0_y_xyzzzz_xyyyy[k] * ab_x + g_0_y_xyzzzz_xxyyyy[k];

                g_0_y_xxyzzzz_xyyyz[k] = -g_0_y_xyzzzz_xyyyz[k] * ab_x + g_0_y_xyzzzz_xxyyyz[k];

                g_0_y_xxyzzzz_xyyzz[k] = -g_0_y_xyzzzz_xyyzz[k] * ab_x + g_0_y_xyzzzz_xxyyzz[k];

                g_0_y_xxyzzzz_xyzzz[k] = -g_0_y_xyzzzz_xyzzz[k] * ab_x + g_0_y_xyzzzz_xxyzzz[k];

                g_0_y_xxyzzzz_xzzzz[k] = -g_0_y_xyzzzz_xzzzz[k] * ab_x + g_0_y_xyzzzz_xxzzzz[k];

                g_0_y_xxyzzzz_yyyyy[k] = -g_0_y_xyzzzz_yyyyy[k] * ab_x + g_0_y_xyzzzz_xyyyyy[k];

                g_0_y_xxyzzzz_yyyyz[k] = -g_0_y_xyzzzz_yyyyz[k] * ab_x + g_0_y_xyzzzz_xyyyyz[k];

                g_0_y_xxyzzzz_yyyzz[k] = -g_0_y_xyzzzz_yyyzz[k] * ab_x + g_0_y_xyzzzz_xyyyzz[k];

                g_0_y_xxyzzzz_yyzzz[k] = -g_0_y_xyzzzz_yyzzz[k] * ab_x + g_0_y_xyzzzz_xyyzzz[k];

                g_0_y_xxyzzzz_yzzzz[k] = -g_0_y_xyzzzz_yzzzz[k] * ab_x + g_0_y_xyzzzz_xyzzzz[k];

                g_0_y_xxyzzzz_zzzzz[k] = -g_0_y_xyzzzz_zzzzz[k] * ab_x + g_0_y_xyzzzz_xzzzzz[k];
            }

            /// Set up 1176-1197 components of targeted buffer : cbuffer.data(

            auto g_0_y_xxzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1176 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1177 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1178 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1179 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1180 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1181 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1182 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1183 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1184 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1185 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1186 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1187 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1188 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1189 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1190 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1191 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1192 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1193 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1194 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1195 * ccomps * dcomps);

            auto g_0_y_xxzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1196 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xxzzzzz_xxxxx, g_0_y_xxzzzzz_xxxxy, g_0_y_xxzzzzz_xxxxz, g_0_y_xxzzzzz_xxxyy, g_0_y_xxzzzzz_xxxyz, g_0_y_xxzzzzz_xxxzz, g_0_y_xxzzzzz_xxyyy, g_0_y_xxzzzzz_xxyyz, g_0_y_xxzzzzz_xxyzz, g_0_y_xxzzzzz_xxzzz, g_0_y_xxzzzzz_xyyyy, g_0_y_xxzzzzz_xyyyz, g_0_y_xxzzzzz_xyyzz, g_0_y_xxzzzzz_xyzzz, g_0_y_xxzzzzz_xzzzz, g_0_y_xxzzzzz_yyyyy, g_0_y_xxzzzzz_yyyyz, g_0_y_xxzzzzz_yyyzz, g_0_y_xxzzzzz_yyzzz, g_0_y_xxzzzzz_yzzzz, g_0_y_xxzzzzz_zzzzz, g_0_y_xzzzzz_xxxxx, g_0_y_xzzzzz_xxxxxx, g_0_y_xzzzzz_xxxxxy, g_0_y_xzzzzz_xxxxxz, g_0_y_xzzzzz_xxxxy, g_0_y_xzzzzz_xxxxyy, g_0_y_xzzzzz_xxxxyz, g_0_y_xzzzzz_xxxxz, g_0_y_xzzzzz_xxxxzz, g_0_y_xzzzzz_xxxyy, g_0_y_xzzzzz_xxxyyy, g_0_y_xzzzzz_xxxyyz, g_0_y_xzzzzz_xxxyz, g_0_y_xzzzzz_xxxyzz, g_0_y_xzzzzz_xxxzz, g_0_y_xzzzzz_xxxzzz, g_0_y_xzzzzz_xxyyy, g_0_y_xzzzzz_xxyyyy, g_0_y_xzzzzz_xxyyyz, g_0_y_xzzzzz_xxyyz, g_0_y_xzzzzz_xxyyzz, g_0_y_xzzzzz_xxyzz, g_0_y_xzzzzz_xxyzzz, g_0_y_xzzzzz_xxzzz, g_0_y_xzzzzz_xxzzzz, g_0_y_xzzzzz_xyyyy, g_0_y_xzzzzz_xyyyyy, g_0_y_xzzzzz_xyyyyz, g_0_y_xzzzzz_xyyyz, g_0_y_xzzzzz_xyyyzz, g_0_y_xzzzzz_xyyzz, g_0_y_xzzzzz_xyyzzz, g_0_y_xzzzzz_xyzzz, g_0_y_xzzzzz_xyzzzz, g_0_y_xzzzzz_xzzzz, g_0_y_xzzzzz_xzzzzz, g_0_y_xzzzzz_yyyyy, g_0_y_xzzzzz_yyyyz, g_0_y_xzzzzz_yyyzz, g_0_y_xzzzzz_yyzzz, g_0_y_xzzzzz_yzzzz, g_0_y_xzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xxzzzzz_xxxxx[k] = -g_0_y_xzzzzz_xxxxx[k] * ab_x + g_0_y_xzzzzz_xxxxxx[k];

                g_0_y_xxzzzzz_xxxxy[k] = -g_0_y_xzzzzz_xxxxy[k] * ab_x + g_0_y_xzzzzz_xxxxxy[k];

                g_0_y_xxzzzzz_xxxxz[k] = -g_0_y_xzzzzz_xxxxz[k] * ab_x + g_0_y_xzzzzz_xxxxxz[k];

                g_0_y_xxzzzzz_xxxyy[k] = -g_0_y_xzzzzz_xxxyy[k] * ab_x + g_0_y_xzzzzz_xxxxyy[k];

                g_0_y_xxzzzzz_xxxyz[k] = -g_0_y_xzzzzz_xxxyz[k] * ab_x + g_0_y_xzzzzz_xxxxyz[k];

                g_0_y_xxzzzzz_xxxzz[k] = -g_0_y_xzzzzz_xxxzz[k] * ab_x + g_0_y_xzzzzz_xxxxzz[k];

                g_0_y_xxzzzzz_xxyyy[k] = -g_0_y_xzzzzz_xxyyy[k] * ab_x + g_0_y_xzzzzz_xxxyyy[k];

                g_0_y_xxzzzzz_xxyyz[k] = -g_0_y_xzzzzz_xxyyz[k] * ab_x + g_0_y_xzzzzz_xxxyyz[k];

                g_0_y_xxzzzzz_xxyzz[k] = -g_0_y_xzzzzz_xxyzz[k] * ab_x + g_0_y_xzzzzz_xxxyzz[k];

                g_0_y_xxzzzzz_xxzzz[k] = -g_0_y_xzzzzz_xxzzz[k] * ab_x + g_0_y_xzzzzz_xxxzzz[k];

                g_0_y_xxzzzzz_xyyyy[k] = -g_0_y_xzzzzz_xyyyy[k] * ab_x + g_0_y_xzzzzz_xxyyyy[k];

                g_0_y_xxzzzzz_xyyyz[k] = -g_0_y_xzzzzz_xyyyz[k] * ab_x + g_0_y_xzzzzz_xxyyyz[k];

                g_0_y_xxzzzzz_xyyzz[k] = -g_0_y_xzzzzz_xyyzz[k] * ab_x + g_0_y_xzzzzz_xxyyzz[k];

                g_0_y_xxzzzzz_xyzzz[k] = -g_0_y_xzzzzz_xyzzz[k] * ab_x + g_0_y_xzzzzz_xxyzzz[k];

                g_0_y_xxzzzzz_xzzzz[k] = -g_0_y_xzzzzz_xzzzz[k] * ab_x + g_0_y_xzzzzz_xxzzzz[k];

                g_0_y_xxzzzzz_yyyyy[k] = -g_0_y_xzzzzz_yyyyy[k] * ab_x + g_0_y_xzzzzz_xyyyyy[k];

                g_0_y_xxzzzzz_yyyyz[k] = -g_0_y_xzzzzz_yyyyz[k] * ab_x + g_0_y_xzzzzz_xyyyyz[k];

                g_0_y_xxzzzzz_yyyzz[k] = -g_0_y_xzzzzz_yyyzz[k] * ab_x + g_0_y_xzzzzz_xyyyzz[k];

                g_0_y_xxzzzzz_yyzzz[k] = -g_0_y_xzzzzz_yyzzz[k] * ab_x + g_0_y_xzzzzz_xyyzzz[k];

                g_0_y_xxzzzzz_yzzzz[k] = -g_0_y_xzzzzz_yzzzz[k] * ab_x + g_0_y_xzzzzz_xyzzzz[k];

                g_0_y_xxzzzzz_zzzzz[k] = -g_0_y_xzzzzz_zzzzz[k] * ab_x + g_0_y_xzzzzz_xzzzzz[k];
            }

            /// Set up 1197-1218 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1197 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1198 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1199 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1200 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1201 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1202 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1203 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1204 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1205 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1206 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1207 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1208 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1209 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1210 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1211 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1212 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1213 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1214 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1215 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1216 * ccomps * dcomps);

            auto g_0_y_xyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1217 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyyyyyy_xxxxx, g_0_y_xyyyyyy_xxxxy, g_0_y_xyyyyyy_xxxxz, g_0_y_xyyyyyy_xxxyy, g_0_y_xyyyyyy_xxxyz, g_0_y_xyyyyyy_xxxzz, g_0_y_xyyyyyy_xxyyy, g_0_y_xyyyyyy_xxyyz, g_0_y_xyyyyyy_xxyzz, g_0_y_xyyyyyy_xxzzz, g_0_y_xyyyyyy_xyyyy, g_0_y_xyyyyyy_xyyyz, g_0_y_xyyyyyy_xyyzz, g_0_y_xyyyyyy_xyzzz, g_0_y_xyyyyyy_xzzzz, g_0_y_xyyyyyy_yyyyy, g_0_y_xyyyyyy_yyyyz, g_0_y_xyyyyyy_yyyzz, g_0_y_xyyyyyy_yyzzz, g_0_y_xyyyyyy_yzzzz, g_0_y_xyyyyyy_zzzzz, g_0_y_yyyyyy_xxxxx, g_0_y_yyyyyy_xxxxxx, g_0_y_yyyyyy_xxxxxy, g_0_y_yyyyyy_xxxxxz, g_0_y_yyyyyy_xxxxy, g_0_y_yyyyyy_xxxxyy, g_0_y_yyyyyy_xxxxyz, g_0_y_yyyyyy_xxxxz, g_0_y_yyyyyy_xxxxzz, g_0_y_yyyyyy_xxxyy, g_0_y_yyyyyy_xxxyyy, g_0_y_yyyyyy_xxxyyz, g_0_y_yyyyyy_xxxyz, g_0_y_yyyyyy_xxxyzz, g_0_y_yyyyyy_xxxzz, g_0_y_yyyyyy_xxxzzz, g_0_y_yyyyyy_xxyyy, g_0_y_yyyyyy_xxyyyy, g_0_y_yyyyyy_xxyyyz, g_0_y_yyyyyy_xxyyz, g_0_y_yyyyyy_xxyyzz, g_0_y_yyyyyy_xxyzz, g_0_y_yyyyyy_xxyzzz, g_0_y_yyyyyy_xxzzz, g_0_y_yyyyyy_xxzzzz, g_0_y_yyyyyy_xyyyy, g_0_y_yyyyyy_xyyyyy, g_0_y_yyyyyy_xyyyyz, g_0_y_yyyyyy_xyyyz, g_0_y_yyyyyy_xyyyzz, g_0_y_yyyyyy_xyyzz, g_0_y_yyyyyy_xyyzzz, g_0_y_yyyyyy_xyzzz, g_0_y_yyyyyy_xyzzzz, g_0_y_yyyyyy_xzzzz, g_0_y_yyyyyy_xzzzzz, g_0_y_yyyyyy_yyyyy, g_0_y_yyyyyy_yyyyz, g_0_y_yyyyyy_yyyzz, g_0_y_yyyyyy_yyzzz, g_0_y_yyyyyy_yzzzz, g_0_y_yyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyyyyyy_xxxxx[k] = -g_0_y_yyyyyy_xxxxx[k] * ab_x + g_0_y_yyyyyy_xxxxxx[k];

                g_0_y_xyyyyyy_xxxxy[k] = -g_0_y_yyyyyy_xxxxy[k] * ab_x + g_0_y_yyyyyy_xxxxxy[k];

                g_0_y_xyyyyyy_xxxxz[k] = -g_0_y_yyyyyy_xxxxz[k] * ab_x + g_0_y_yyyyyy_xxxxxz[k];

                g_0_y_xyyyyyy_xxxyy[k] = -g_0_y_yyyyyy_xxxyy[k] * ab_x + g_0_y_yyyyyy_xxxxyy[k];

                g_0_y_xyyyyyy_xxxyz[k] = -g_0_y_yyyyyy_xxxyz[k] * ab_x + g_0_y_yyyyyy_xxxxyz[k];

                g_0_y_xyyyyyy_xxxzz[k] = -g_0_y_yyyyyy_xxxzz[k] * ab_x + g_0_y_yyyyyy_xxxxzz[k];

                g_0_y_xyyyyyy_xxyyy[k] = -g_0_y_yyyyyy_xxyyy[k] * ab_x + g_0_y_yyyyyy_xxxyyy[k];

                g_0_y_xyyyyyy_xxyyz[k] = -g_0_y_yyyyyy_xxyyz[k] * ab_x + g_0_y_yyyyyy_xxxyyz[k];

                g_0_y_xyyyyyy_xxyzz[k] = -g_0_y_yyyyyy_xxyzz[k] * ab_x + g_0_y_yyyyyy_xxxyzz[k];

                g_0_y_xyyyyyy_xxzzz[k] = -g_0_y_yyyyyy_xxzzz[k] * ab_x + g_0_y_yyyyyy_xxxzzz[k];

                g_0_y_xyyyyyy_xyyyy[k] = -g_0_y_yyyyyy_xyyyy[k] * ab_x + g_0_y_yyyyyy_xxyyyy[k];

                g_0_y_xyyyyyy_xyyyz[k] = -g_0_y_yyyyyy_xyyyz[k] * ab_x + g_0_y_yyyyyy_xxyyyz[k];

                g_0_y_xyyyyyy_xyyzz[k] = -g_0_y_yyyyyy_xyyzz[k] * ab_x + g_0_y_yyyyyy_xxyyzz[k];

                g_0_y_xyyyyyy_xyzzz[k] = -g_0_y_yyyyyy_xyzzz[k] * ab_x + g_0_y_yyyyyy_xxyzzz[k];

                g_0_y_xyyyyyy_xzzzz[k] = -g_0_y_yyyyyy_xzzzz[k] * ab_x + g_0_y_yyyyyy_xxzzzz[k];

                g_0_y_xyyyyyy_yyyyy[k] = -g_0_y_yyyyyy_yyyyy[k] * ab_x + g_0_y_yyyyyy_xyyyyy[k];

                g_0_y_xyyyyyy_yyyyz[k] = -g_0_y_yyyyyy_yyyyz[k] * ab_x + g_0_y_yyyyyy_xyyyyz[k];

                g_0_y_xyyyyyy_yyyzz[k] = -g_0_y_yyyyyy_yyyzz[k] * ab_x + g_0_y_yyyyyy_xyyyzz[k];

                g_0_y_xyyyyyy_yyzzz[k] = -g_0_y_yyyyyy_yyzzz[k] * ab_x + g_0_y_yyyyyy_xyyzzz[k];

                g_0_y_xyyyyyy_yzzzz[k] = -g_0_y_yyyyyy_yzzzz[k] * ab_x + g_0_y_yyyyyy_xyzzzz[k];

                g_0_y_xyyyyyy_zzzzz[k] = -g_0_y_yyyyyy_zzzzz[k] * ab_x + g_0_y_yyyyyy_xzzzzz[k];
            }

            /// Set up 1218-1239 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1218 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1219 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1220 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1221 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1222 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1223 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1224 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1225 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1226 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1227 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1228 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1229 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1230 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1231 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1232 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1233 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1234 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1235 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1236 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1237 * ccomps * dcomps);

            auto g_0_y_xyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1238 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyyyyyz_xxxxx, g_0_y_xyyyyyz_xxxxy, g_0_y_xyyyyyz_xxxxz, g_0_y_xyyyyyz_xxxyy, g_0_y_xyyyyyz_xxxyz, g_0_y_xyyyyyz_xxxzz, g_0_y_xyyyyyz_xxyyy, g_0_y_xyyyyyz_xxyyz, g_0_y_xyyyyyz_xxyzz, g_0_y_xyyyyyz_xxzzz, g_0_y_xyyyyyz_xyyyy, g_0_y_xyyyyyz_xyyyz, g_0_y_xyyyyyz_xyyzz, g_0_y_xyyyyyz_xyzzz, g_0_y_xyyyyyz_xzzzz, g_0_y_xyyyyyz_yyyyy, g_0_y_xyyyyyz_yyyyz, g_0_y_xyyyyyz_yyyzz, g_0_y_xyyyyyz_yyzzz, g_0_y_xyyyyyz_yzzzz, g_0_y_xyyyyyz_zzzzz, g_0_y_yyyyyz_xxxxx, g_0_y_yyyyyz_xxxxxx, g_0_y_yyyyyz_xxxxxy, g_0_y_yyyyyz_xxxxxz, g_0_y_yyyyyz_xxxxy, g_0_y_yyyyyz_xxxxyy, g_0_y_yyyyyz_xxxxyz, g_0_y_yyyyyz_xxxxz, g_0_y_yyyyyz_xxxxzz, g_0_y_yyyyyz_xxxyy, g_0_y_yyyyyz_xxxyyy, g_0_y_yyyyyz_xxxyyz, g_0_y_yyyyyz_xxxyz, g_0_y_yyyyyz_xxxyzz, g_0_y_yyyyyz_xxxzz, g_0_y_yyyyyz_xxxzzz, g_0_y_yyyyyz_xxyyy, g_0_y_yyyyyz_xxyyyy, g_0_y_yyyyyz_xxyyyz, g_0_y_yyyyyz_xxyyz, g_0_y_yyyyyz_xxyyzz, g_0_y_yyyyyz_xxyzz, g_0_y_yyyyyz_xxyzzz, g_0_y_yyyyyz_xxzzz, g_0_y_yyyyyz_xxzzzz, g_0_y_yyyyyz_xyyyy, g_0_y_yyyyyz_xyyyyy, g_0_y_yyyyyz_xyyyyz, g_0_y_yyyyyz_xyyyz, g_0_y_yyyyyz_xyyyzz, g_0_y_yyyyyz_xyyzz, g_0_y_yyyyyz_xyyzzz, g_0_y_yyyyyz_xyzzz, g_0_y_yyyyyz_xyzzzz, g_0_y_yyyyyz_xzzzz, g_0_y_yyyyyz_xzzzzz, g_0_y_yyyyyz_yyyyy, g_0_y_yyyyyz_yyyyz, g_0_y_yyyyyz_yyyzz, g_0_y_yyyyyz_yyzzz, g_0_y_yyyyyz_yzzzz, g_0_y_yyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyyyyyz_xxxxx[k] = -g_0_y_yyyyyz_xxxxx[k] * ab_x + g_0_y_yyyyyz_xxxxxx[k];

                g_0_y_xyyyyyz_xxxxy[k] = -g_0_y_yyyyyz_xxxxy[k] * ab_x + g_0_y_yyyyyz_xxxxxy[k];

                g_0_y_xyyyyyz_xxxxz[k] = -g_0_y_yyyyyz_xxxxz[k] * ab_x + g_0_y_yyyyyz_xxxxxz[k];

                g_0_y_xyyyyyz_xxxyy[k] = -g_0_y_yyyyyz_xxxyy[k] * ab_x + g_0_y_yyyyyz_xxxxyy[k];

                g_0_y_xyyyyyz_xxxyz[k] = -g_0_y_yyyyyz_xxxyz[k] * ab_x + g_0_y_yyyyyz_xxxxyz[k];

                g_0_y_xyyyyyz_xxxzz[k] = -g_0_y_yyyyyz_xxxzz[k] * ab_x + g_0_y_yyyyyz_xxxxzz[k];

                g_0_y_xyyyyyz_xxyyy[k] = -g_0_y_yyyyyz_xxyyy[k] * ab_x + g_0_y_yyyyyz_xxxyyy[k];

                g_0_y_xyyyyyz_xxyyz[k] = -g_0_y_yyyyyz_xxyyz[k] * ab_x + g_0_y_yyyyyz_xxxyyz[k];

                g_0_y_xyyyyyz_xxyzz[k] = -g_0_y_yyyyyz_xxyzz[k] * ab_x + g_0_y_yyyyyz_xxxyzz[k];

                g_0_y_xyyyyyz_xxzzz[k] = -g_0_y_yyyyyz_xxzzz[k] * ab_x + g_0_y_yyyyyz_xxxzzz[k];

                g_0_y_xyyyyyz_xyyyy[k] = -g_0_y_yyyyyz_xyyyy[k] * ab_x + g_0_y_yyyyyz_xxyyyy[k];

                g_0_y_xyyyyyz_xyyyz[k] = -g_0_y_yyyyyz_xyyyz[k] * ab_x + g_0_y_yyyyyz_xxyyyz[k];

                g_0_y_xyyyyyz_xyyzz[k] = -g_0_y_yyyyyz_xyyzz[k] * ab_x + g_0_y_yyyyyz_xxyyzz[k];

                g_0_y_xyyyyyz_xyzzz[k] = -g_0_y_yyyyyz_xyzzz[k] * ab_x + g_0_y_yyyyyz_xxyzzz[k];

                g_0_y_xyyyyyz_xzzzz[k] = -g_0_y_yyyyyz_xzzzz[k] * ab_x + g_0_y_yyyyyz_xxzzzz[k];

                g_0_y_xyyyyyz_yyyyy[k] = -g_0_y_yyyyyz_yyyyy[k] * ab_x + g_0_y_yyyyyz_xyyyyy[k];

                g_0_y_xyyyyyz_yyyyz[k] = -g_0_y_yyyyyz_yyyyz[k] * ab_x + g_0_y_yyyyyz_xyyyyz[k];

                g_0_y_xyyyyyz_yyyzz[k] = -g_0_y_yyyyyz_yyyzz[k] * ab_x + g_0_y_yyyyyz_xyyyzz[k];

                g_0_y_xyyyyyz_yyzzz[k] = -g_0_y_yyyyyz_yyzzz[k] * ab_x + g_0_y_yyyyyz_xyyzzz[k];

                g_0_y_xyyyyyz_yzzzz[k] = -g_0_y_yyyyyz_yzzzz[k] * ab_x + g_0_y_yyyyyz_xyzzzz[k];

                g_0_y_xyyyyyz_zzzzz[k] = -g_0_y_yyyyyz_zzzzz[k] * ab_x + g_0_y_yyyyyz_xzzzzz[k];
            }

            /// Set up 1239-1260 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1239 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1240 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1241 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1242 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1243 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1244 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1245 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1246 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1247 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1248 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1249 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1250 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1251 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1252 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1253 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1254 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1255 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1256 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1257 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1258 * ccomps * dcomps);

            auto g_0_y_xyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1259 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyyyyzz_xxxxx, g_0_y_xyyyyzz_xxxxy, g_0_y_xyyyyzz_xxxxz, g_0_y_xyyyyzz_xxxyy, g_0_y_xyyyyzz_xxxyz, g_0_y_xyyyyzz_xxxzz, g_0_y_xyyyyzz_xxyyy, g_0_y_xyyyyzz_xxyyz, g_0_y_xyyyyzz_xxyzz, g_0_y_xyyyyzz_xxzzz, g_0_y_xyyyyzz_xyyyy, g_0_y_xyyyyzz_xyyyz, g_0_y_xyyyyzz_xyyzz, g_0_y_xyyyyzz_xyzzz, g_0_y_xyyyyzz_xzzzz, g_0_y_xyyyyzz_yyyyy, g_0_y_xyyyyzz_yyyyz, g_0_y_xyyyyzz_yyyzz, g_0_y_xyyyyzz_yyzzz, g_0_y_xyyyyzz_yzzzz, g_0_y_xyyyyzz_zzzzz, g_0_y_yyyyzz_xxxxx, g_0_y_yyyyzz_xxxxxx, g_0_y_yyyyzz_xxxxxy, g_0_y_yyyyzz_xxxxxz, g_0_y_yyyyzz_xxxxy, g_0_y_yyyyzz_xxxxyy, g_0_y_yyyyzz_xxxxyz, g_0_y_yyyyzz_xxxxz, g_0_y_yyyyzz_xxxxzz, g_0_y_yyyyzz_xxxyy, g_0_y_yyyyzz_xxxyyy, g_0_y_yyyyzz_xxxyyz, g_0_y_yyyyzz_xxxyz, g_0_y_yyyyzz_xxxyzz, g_0_y_yyyyzz_xxxzz, g_0_y_yyyyzz_xxxzzz, g_0_y_yyyyzz_xxyyy, g_0_y_yyyyzz_xxyyyy, g_0_y_yyyyzz_xxyyyz, g_0_y_yyyyzz_xxyyz, g_0_y_yyyyzz_xxyyzz, g_0_y_yyyyzz_xxyzz, g_0_y_yyyyzz_xxyzzz, g_0_y_yyyyzz_xxzzz, g_0_y_yyyyzz_xxzzzz, g_0_y_yyyyzz_xyyyy, g_0_y_yyyyzz_xyyyyy, g_0_y_yyyyzz_xyyyyz, g_0_y_yyyyzz_xyyyz, g_0_y_yyyyzz_xyyyzz, g_0_y_yyyyzz_xyyzz, g_0_y_yyyyzz_xyyzzz, g_0_y_yyyyzz_xyzzz, g_0_y_yyyyzz_xyzzzz, g_0_y_yyyyzz_xzzzz, g_0_y_yyyyzz_xzzzzz, g_0_y_yyyyzz_yyyyy, g_0_y_yyyyzz_yyyyz, g_0_y_yyyyzz_yyyzz, g_0_y_yyyyzz_yyzzz, g_0_y_yyyyzz_yzzzz, g_0_y_yyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyyyyzz_xxxxx[k] = -g_0_y_yyyyzz_xxxxx[k] * ab_x + g_0_y_yyyyzz_xxxxxx[k];

                g_0_y_xyyyyzz_xxxxy[k] = -g_0_y_yyyyzz_xxxxy[k] * ab_x + g_0_y_yyyyzz_xxxxxy[k];

                g_0_y_xyyyyzz_xxxxz[k] = -g_0_y_yyyyzz_xxxxz[k] * ab_x + g_0_y_yyyyzz_xxxxxz[k];

                g_0_y_xyyyyzz_xxxyy[k] = -g_0_y_yyyyzz_xxxyy[k] * ab_x + g_0_y_yyyyzz_xxxxyy[k];

                g_0_y_xyyyyzz_xxxyz[k] = -g_0_y_yyyyzz_xxxyz[k] * ab_x + g_0_y_yyyyzz_xxxxyz[k];

                g_0_y_xyyyyzz_xxxzz[k] = -g_0_y_yyyyzz_xxxzz[k] * ab_x + g_0_y_yyyyzz_xxxxzz[k];

                g_0_y_xyyyyzz_xxyyy[k] = -g_0_y_yyyyzz_xxyyy[k] * ab_x + g_0_y_yyyyzz_xxxyyy[k];

                g_0_y_xyyyyzz_xxyyz[k] = -g_0_y_yyyyzz_xxyyz[k] * ab_x + g_0_y_yyyyzz_xxxyyz[k];

                g_0_y_xyyyyzz_xxyzz[k] = -g_0_y_yyyyzz_xxyzz[k] * ab_x + g_0_y_yyyyzz_xxxyzz[k];

                g_0_y_xyyyyzz_xxzzz[k] = -g_0_y_yyyyzz_xxzzz[k] * ab_x + g_0_y_yyyyzz_xxxzzz[k];

                g_0_y_xyyyyzz_xyyyy[k] = -g_0_y_yyyyzz_xyyyy[k] * ab_x + g_0_y_yyyyzz_xxyyyy[k];

                g_0_y_xyyyyzz_xyyyz[k] = -g_0_y_yyyyzz_xyyyz[k] * ab_x + g_0_y_yyyyzz_xxyyyz[k];

                g_0_y_xyyyyzz_xyyzz[k] = -g_0_y_yyyyzz_xyyzz[k] * ab_x + g_0_y_yyyyzz_xxyyzz[k];

                g_0_y_xyyyyzz_xyzzz[k] = -g_0_y_yyyyzz_xyzzz[k] * ab_x + g_0_y_yyyyzz_xxyzzz[k];

                g_0_y_xyyyyzz_xzzzz[k] = -g_0_y_yyyyzz_xzzzz[k] * ab_x + g_0_y_yyyyzz_xxzzzz[k];

                g_0_y_xyyyyzz_yyyyy[k] = -g_0_y_yyyyzz_yyyyy[k] * ab_x + g_0_y_yyyyzz_xyyyyy[k];

                g_0_y_xyyyyzz_yyyyz[k] = -g_0_y_yyyyzz_yyyyz[k] * ab_x + g_0_y_yyyyzz_xyyyyz[k];

                g_0_y_xyyyyzz_yyyzz[k] = -g_0_y_yyyyzz_yyyzz[k] * ab_x + g_0_y_yyyyzz_xyyyzz[k];

                g_0_y_xyyyyzz_yyzzz[k] = -g_0_y_yyyyzz_yyzzz[k] * ab_x + g_0_y_yyyyzz_xyyzzz[k];

                g_0_y_xyyyyzz_yzzzz[k] = -g_0_y_yyyyzz_yzzzz[k] * ab_x + g_0_y_yyyyzz_xyzzzz[k];

                g_0_y_xyyyyzz_zzzzz[k] = -g_0_y_yyyyzz_zzzzz[k] * ab_x + g_0_y_yyyyzz_xzzzzz[k];
            }

            /// Set up 1260-1281 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1260 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1261 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1262 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1263 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1264 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1265 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1266 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1267 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1268 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1269 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1270 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1271 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1272 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1273 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1274 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1275 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1276 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1277 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1278 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1279 * ccomps * dcomps);

            auto g_0_y_xyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1280 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyyyzzz_xxxxx, g_0_y_xyyyzzz_xxxxy, g_0_y_xyyyzzz_xxxxz, g_0_y_xyyyzzz_xxxyy, g_0_y_xyyyzzz_xxxyz, g_0_y_xyyyzzz_xxxzz, g_0_y_xyyyzzz_xxyyy, g_0_y_xyyyzzz_xxyyz, g_0_y_xyyyzzz_xxyzz, g_0_y_xyyyzzz_xxzzz, g_0_y_xyyyzzz_xyyyy, g_0_y_xyyyzzz_xyyyz, g_0_y_xyyyzzz_xyyzz, g_0_y_xyyyzzz_xyzzz, g_0_y_xyyyzzz_xzzzz, g_0_y_xyyyzzz_yyyyy, g_0_y_xyyyzzz_yyyyz, g_0_y_xyyyzzz_yyyzz, g_0_y_xyyyzzz_yyzzz, g_0_y_xyyyzzz_yzzzz, g_0_y_xyyyzzz_zzzzz, g_0_y_yyyzzz_xxxxx, g_0_y_yyyzzz_xxxxxx, g_0_y_yyyzzz_xxxxxy, g_0_y_yyyzzz_xxxxxz, g_0_y_yyyzzz_xxxxy, g_0_y_yyyzzz_xxxxyy, g_0_y_yyyzzz_xxxxyz, g_0_y_yyyzzz_xxxxz, g_0_y_yyyzzz_xxxxzz, g_0_y_yyyzzz_xxxyy, g_0_y_yyyzzz_xxxyyy, g_0_y_yyyzzz_xxxyyz, g_0_y_yyyzzz_xxxyz, g_0_y_yyyzzz_xxxyzz, g_0_y_yyyzzz_xxxzz, g_0_y_yyyzzz_xxxzzz, g_0_y_yyyzzz_xxyyy, g_0_y_yyyzzz_xxyyyy, g_0_y_yyyzzz_xxyyyz, g_0_y_yyyzzz_xxyyz, g_0_y_yyyzzz_xxyyzz, g_0_y_yyyzzz_xxyzz, g_0_y_yyyzzz_xxyzzz, g_0_y_yyyzzz_xxzzz, g_0_y_yyyzzz_xxzzzz, g_0_y_yyyzzz_xyyyy, g_0_y_yyyzzz_xyyyyy, g_0_y_yyyzzz_xyyyyz, g_0_y_yyyzzz_xyyyz, g_0_y_yyyzzz_xyyyzz, g_0_y_yyyzzz_xyyzz, g_0_y_yyyzzz_xyyzzz, g_0_y_yyyzzz_xyzzz, g_0_y_yyyzzz_xyzzzz, g_0_y_yyyzzz_xzzzz, g_0_y_yyyzzz_xzzzzz, g_0_y_yyyzzz_yyyyy, g_0_y_yyyzzz_yyyyz, g_0_y_yyyzzz_yyyzz, g_0_y_yyyzzz_yyzzz, g_0_y_yyyzzz_yzzzz, g_0_y_yyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyyyzzz_xxxxx[k] = -g_0_y_yyyzzz_xxxxx[k] * ab_x + g_0_y_yyyzzz_xxxxxx[k];

                g_0_y_xyyyzzz_xxxxy[k] = -g_0_y_yyyzzz_xxxxy[k] * ab_x + g_0_y_yyyzzz_xxxxxy[k];

                g_0_y_xyyyzzz_xxxxz[k] = -g_0_y_yyyzzz_xxxxz[k] * ab_x + g_0_y_yyyzzz_xxxxxz[k];

                g_0_y_xyyyzzz_xxxyy[k] = -g_0_y_yyyzzz_xxxyy[k] * ab_x + g_0_y_yyyzzz_xxxxyy[k];

                g_0_y_xyyyzzz_xxxyz[k] = -g_0_y_yyyzzz_xxxyz[k] * ab_x + g_0_y_yyyzzz_xxxxyz[k];

                g_0_y_xyyyzzz_xxxzz[k] = -g_0_y_yyyzzz_xxxzz[k] * ab_x + g_0_y_yyyzzz_xxxxzz[k];

                g_0_y_xyyyzzz_xxyyy[k] = -g_0_y_yyyzzz_xxyyy[k] * ab_x + g_0_y_yyyzzz_xxxyyy[k];

                g_0_y_xyyyzzz_xxyyz[k] = -g_0_y_yyyzzz_xxyyz[k] * ab_x + g_0_y_yyyzzz_xxxyyz[k];

                g_0_y_xyyyzzz_xxyzz[k] = -g_0_y_yyyzzz_xxyzz[k] * ab_x + g_0_y_yyyzzz_xxxyzz[k];

                g_0_y_xyyyzzz_xxzzz[k] = -g_0_y_yyyzzz_xxzzz[k] * ab_x + g_0_y_yyyzzz_xxxzzz[k];

                g_0_y_xyyyzzz_xyyyy[k] = -g_0_y_yyyzzz_xyyyy[k] * ab_x + g_0_y_yyyzzz_xxyyyy[k];

                g_0_y_xyyyzzz_xyyyz[k] = -g_0_y_yyyzzz_xyyyz[k] * ab_x + g_0_y_yyyzzz_xxyyyz[k];

                g_0_y_xyyyzzz_xyyzz[k] = -g_0_y_yyyzzz_xyyzz[k] * ab_x + g_0_y_yyyzzz_xxyyzz[k];

                g_0_y_xyyyzzz_xyzzz[k] = -g_0_y_yyyzzz_xyzzz[k] * ab_x + g_0_y_yyyzzz_xxyzzz[k];

                g_0_y_xyyyzzz_xzzzz[k] = -g_0_y_yyyzzz_xzzzz[k] * ab_x + g_0_y_yyyzzz_xxzzzz[k];

                g_0_y_xyyyzzz_yyyyy[k] = -g_0_y_yyyzzz_yyyyy[k] * ab_x + g_0_y_yyyzzz_xyyyyy[k];

                g_0_y_xyyyzzz_yyyyz[k] = -g_0_y_yyyzzz_yyyyz[k] * ab_x + g_0_y_yyyzzz_xyyyyz[k];

                g_0_y_xyyyzzz_yyyzz[k] = -g_0_y_yyyzzz_yyyzz[k] * ab_x + g_0_y_yyyzzz_xyyyzz[k];

                g_0_y_xyyyzzz_yyzzz[k] = -g_0_y_yyyzzz_yyzzz[k] * ab_x + g_0_y_yyyzzz_xyyzzz[k];

                g_0_y_xyyyzzz_yzzzz[k] = -g_0_y_yyyzzz_yzzzz[k] * ab_x + g_0_y_yyyzzz_xyzzzz[k];

                g_0_y_xyyyzzz_zzzzz[k] = -g_0_y_yyyzzz_zzzzz[k] * ab_x + g_0_y_yyyzzz_xzzzzz[k];
            }

            /// Set up 1281-1302 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1281 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1282 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1283 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1284 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1285 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1286 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1287 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1288 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1289 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1290 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1291 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1292 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1293 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1294 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1295 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1296 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1297 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1298 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1299 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1300 * ccomps * dcomps);

            auto g_0_y_xyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1301 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyyzzzz_xxxxx, g_0_y_xyyzzzz_xxxxy, g_0_y_xyyzzzz_xxxxz, g_0_y_xyyzzzz_xxxyy, g_0_y_xyyzzzz_xxxyz, g_0_y_xyyzzzz_xxxzz, g_0_y_xyyzzzz_xxyyy, g_0_y_xyyzzzz_xxyyz, g_0_y_xyyzzzz_xxyzz, g_0_y_xyyzzzz_xxzzz, g_0_y_xyyzzzz_xyyyy, g_0_y_xyyzzzz_xyyyz, g_0_y_xyyzzzz_xyyzz, g_0_y_xyyzzzz_xyzzz, g_0_y_xyyzzzz_xzzzz, g_0_y_xyyzzzz_yyyyy, g_0_y_xyyzzzz_yyyyz, g_0_y_xyyzzzz_yyyzz, g_0_y_xyyzzzz_yyzzz, g_0_y_xyyzzzz_yzzzz, g_0_y_xyyzzzz_zzzzz, g_0_y_yyzzzz_xxxxx, g_0_y_yyzzzz_xxxxxx, g_0_y_yyzzzz_xxxxxy, g_0_y_yyzzzz_xxxxxz, g_0_y_yyzzzz_xxxxy, g_0_y_yyzzzz_xxxxyy, g_0_y_yyzzzz_xxxxyz, g_0_y_yyzzzz_xxxxz, g_0_y_yyzzzz_xxxxzz, g_0_y_yyzzzz_xxxyy, g_0_y_yyzzzz_xxxyyy, g_0_y_yyzzzz_xxxyyz, g_0_y_yyzzzz_xxxyz, g_0_y_yyzzzz_xxxyzz, g_0_y_yyzzzz_xxxzz, g_0_y_yyzzzz_xxxzzz, g_0_y_yyzzzz_xxyyy, g_0_y_yyzzzz_xxyyyy, g_0_y_yyzzzz_xxyyyz, g_0_y_yyzzzz_xxyyz, g_0_y_yyzzzz_xxyyzz, g_0_y_yyzzzz_xxyzz, g_0_y_yyzzzz_xxyzzz, g_0_y_yyzzzz_xxzzz, g_0_y_yyzzzz_xxzzzz, g_0_y_yyzzzz_xyyyy, g_0_y_yyzzzz_xyyyyy, g_0_y_yyzzzz_xyyyyz, g_0_y_yyzzzz_xyyyz, g_0_y_yyzzzz_xyyyzz, g_0_y_yyzzzz_xyyzz, g_0_y_yyzzzz_xyyzzz, g_0_y_yyzzzz_xyzzz, g_0_y_yyzzzz_xyzzzz, g_0_y_yyzzzz_xzzzz, g_0_y_yyzzzz_xzzzzz, g_0_y_yyzzzz_yyyyy, g_0_y_yyzzzz_yyyyz, g_0_y_yyzzzz_yyyzz, g_0_y_yyzzzz_yyzzz, g_0_y_yyzzzz_yzzzz, g_0_y_yyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyyzzzz_xxxxx[k] = -g_0_y_yyzzzz_xxxxx[k] * ab_x + g_0_y_yyzzzz_xxxxxx[k];

                g_0_y_xyyzzzz_xxxxy[k] = -g_0_y_yyzzzz_xxxxy[k] * ab_x + g_0_y_yyzzzz_xxxxxy[k];

                g_0_y_xyyzzzz_xxxxz[k] = -g_0_y_yyzzzz_xxxxz[k] * ab_x + g_0_y_yyzzzz_xxxxxz[k];

                g_0_y_xyyzzzz_xxxyy[k] = -g_0_y_yyzzzz_xxxyy[k] * ab_x + g_0_y_yyzzzz_xxxxyy[k];

                g_0_y_xyyzzzz_xxxyz[k] = -g_0_y_yyzzzz_xxxyz[k] * ab_x + g_0_y_yyzzzz_xxxxyz[k];

                g_0_y_xyyzzzz_xxxzz[k] = -g_0_y_yyzzzz_xxxzz[k] * ab_x + g_0_y_yyzzzz_xxxxzz[k];

                g_0_y_xyyzzzz_xxyyy[k] = -g_0_y_yyzzzz_xxyyy[k] * ab_x + g_0_y_yyzzzz_xxxyyy[k];

                g_0_y_xyyzzzz_xxyyz[k] = -g_0_y_yyzzzz_xxyyz[k] * ab_x + g_0_y_yyzzzz_xxxyyz[k];

                g_0_y_xyyzzzz_xxyzz[k] = -g_0_y_yyzzzz_xxyzz[k] * ab_x + g_0_y_yyzzzz_xxxyzz[k];

                g_0_y_xyyzzzz_xxzzz[k] = -g_0_y_yyzzzz_xxzzz[k] * ab_x + g_0_y_yyzzzz_xxxzzz[k];

                g_0_y_xyyzzzz_xyyyy[k] = -g_0_y_yyzzzz_xyyyy[k] * ab_x + g_0_y_yyzzzz_xxyyyy[k];

                g_0_y_xyyzzzz_xyyyz[k] = -g_0_y_yyzzzz_xyyyz[k] * ab_x + g_0_y_yyzzzz_xxyyyz[k];

                g_0_y_xyyzzzz_xyyzz[k] = -g_0_y_yyzzzz_xyyzz[k] * ab_x + g_0_y_yyzzzz_xxyyzz[k];

                g_0_y_xyyzzzz_xyzzz[k] = -g_0_y_yyzzzz_xyzzz[k] * ab_x + g_0_y_yyzzzz_xxyzzz[k];

                g_0_y_xyyzzzz_xzzzz[k] = -g_0_y_yyzzzz_xzzzz[k] * ab_x + g_0_y_yyzzzz_xxzzzz[k];

                g_0_y_xyyzzzz_yyyyy[k] = -g_0_y_yyzzzz_yyyyy[k] * ab_x + g_0_y_yyzzzz_xyyyyy[k];

                g_0_y_xyyzzzz_yyyyz[k] = -g_0_y_yyzzzz_yyyyz[k] * ab_x + g_0_y_yyzzzz_xyyyyz[k];

                g_0_y_xyyzzzz_yyyzz[k] = -g_0_y_yyzzzz_yyyzz[k] * ab_x + g_0_y_yyzzzz_xyyyzz[k];

                g_0_y_xyyzzzz_yyzzz[k] = -g_0_y_yyzzzz_yyzzz[k] * ab_x + g_0_y_yyzzzz_xyyzzz[k];

                g_0_y_xyyzzzz_yzzzz[k] = -g_0_y_yyzzzz_yzzzz[k] * ab_x + g_0_y_yyzzzz_xyzzzz[k];

                g_0_y_xyyzzzz_zzzzz[k] = -g_0_y_yyzzzz_zzzzz[k] * ab_x + g_0_y_yyzzzz_xzzzzz[k];
            }

            /// Set up 1302-1323 components of targeted buffer : cbuffer.data(

            auto g_0_y_xyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1302 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1303 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1304 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1305 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1306 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1307 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1308 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1309 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1310 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1311 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1312 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1313 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1314 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1315 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1316 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1317 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1318 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1319 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1320 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1321 * ccomps * dcomps);

            auto g_0_y_xyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1322 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xyzzzzz_xxxxx, g_0_y_xyzzzzz_xxxxy, g_0_y_xyzzzzz_xxxxz, g_0_y_xyzzzzz_xxxyy, g_0_y_xyzzzzz_xxxyz, g_0_y_xyzzzzz_xxxzz, g_0_y_xyzzzzz_xxyyy, g_0_y_xyzzzzz_xxyyz, g_0_y_xyzzzzz_xxyzz, g_0_y_xyzzzzz_xxzzz, g_0_y_xyzzzzz_xyyyy, g_0_y_xyzzzzz_xyyyz, g_0_y_xyzzzzz_xyyzz, g_0_y_xyzzzzz_xyzzz, g_0_y_xyzzzzz_xzzzz, g_0_y_xyzzzzz_yyyyy, g_0_y_xyzzzzz_yyyyz, g_0_y_xyzzzzz_yyyzz, g_0_y_xyzzzzz_yyzzz, g_0_y_xyzzzzz_yzzzz, g_0_y_xyzzzzz_zzzzz, g_0_y_yzzzzz_xxxxx, g_0_y_yzzzzz_xxxxxx, g_0_y_yzzzzz_xxxxxy, g_0_y_yzzzzz_xxxxxz, g_0_y_yzzzzz_xxxxy, g_0_y_yzzzzz_xxxxyy, g_0_y_yzzzzz_xxxxyz, g_0_y_yzzzzz_xxxxz, g_0_y_yzzzzz_xxxxzz, g_0_y_yzzzzz_xxxyy, g_0_y_yzzzzz_xxxyyy, g_0_y_yzzzzz_xxxyyz, g_0_y_yzzzzz_xxxyz, g_0_y_yzzzzz_xxxyzz, g_0_y_yzzzzz_xxxzz, g_0_y_yzzzzz_xxxzzz, g_0_y_yzzzzz_xxyyy, g_0_y_yzzzzz_xxyyyy, g_0_y_yzzzzz_xxyyyz, g_0_y_yzzzzz_xxyyz, g_0_y_yzzzzz_xxyyzz, g_0_y_yzzzzz_xxyzz, g_0_y_yzzzzz_xxyzzz, g_0_y_yzzzzz_xxzzz, g_0_y_yzzzzz_xxzzzz, g_0_y_yzzzzz_xyyyy, g_0_y_yzzzzz_xyyyyy, g_0_y_yzzzzz_xyyyyz, g_0_y_yzzzzz_xyyyz, g_0_y_yzzzzz_xyyyzz, g_0_y_yzzzzz_xyyzz, g_0_y_yzzzzz_xyyzzz, g_0_y_yzzzzz_xyzzz, g_0_y_yzzzzz_xyzzzz, g_0_y_yzzzzz_xzzzz, g_0_y_yzzzzz_xzzzzz, g_0_y_yzzzzz_yyyyy, g_0_y_yzzzzz_yyyyz, g_0_y_yzzzzz_yyyzz, g_0_y_yzzzzz_yyzzz, g_0_y_yzzzzz_yzzzz, g_0_y_yzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xyzzzzz_xxxxx[k] = -g_0_y_yzzzzz_xxxxx[k] * ab_x + g_0_y_yzzzzz_xxxxxx[k];

                g_0_y_xyzzzzz_xxxxy[k] = -g_0_y_yzzzzz_xxxxy[k] * ab_x + g_0_y_yzzzzz_xxxxxy[k];

                g_0_y_xyzzzzz_xxxxz[k] = -g_0_y_yzzzzz_xxxxz[k] * ab_x + g_0_y_yzzzzz_xxxxxz[k];

                g_0_y_xyzzzzz_xxxyy[k] = -g_0_y_yzzzzz_xxxyy[k] * ab_x + g_0_y_yzzzzz_xxxxyy[k];

                g_0_y_xyzzzzz_xxxyz[k] = -g_0_y_yzzzzz_xxxyz[k] * ab_x + g_0_y_yzzzzz_xxxxyz[k];

                g_0_y_xyzzzzz_xxxzz[k] = -g_0_y_yzzzzz_xxxzz[k] * ab_x + g_0_y_yzzzzz_xxxxzz[k];

                g_0_y_xyzzzzz_xxyyy[k] = -g_0_y_yzzzzz_xxyyy[k] * ab_x + g_0_y_yzzzzz_xxxyyy[k];

                g_0_y_xyzzzzz_xxyyz[k] = -g_0_y_yzzzzz_xxyyz[k] * ab_x + g_0_y_yzzzzz_xxxyyz[k];

                g_0_y_xyzzzzz_xxyzz[k] = -g_0_y_yzzzzz_xxyzz[k] * ab_x + g_0_y_yzzzzz_xxxyzz[k];

                g_0_y_xyzzzzz_xxzzz[k] = -g_0_y_yzzzzz_xxzzz[k] * ab_x + g_0_y_yzzzzz_xxxzzz[k];

                g_0_y_xyzzzzz_xyyyy[k] = -g_0_y_yzzzzz_xyyyy[k] * ab_x + g_0_y_yzzzzz_xxyyyy[k];

                g_0_y_xyzzzzz_xyyyz[k] = -g_0_y_yzzzzz_xyyyz[k] * ab_x + g_0_y_yzzzzz_xxyyyz[k];

                g_0_y_xyzzzzz_xyyzz[k] = -g_0_y_yzzzzz_xyyzz[k] * ab_x + g_0_y_yzzzzz_xxyyzz[k];

                g_0_y_xyzzzzz_xyzzz[k] = -g_0_y_yzzzzz_xyzzz[k] * ab_x + g_0_y_yzzzzz_xxyzzz[k];

                g_0_y_xyzzzzz_xzzzz[k] = -g_0_y_yzzzzz_xzzzz[k] * ab_x + g_0_y_yzzzzz_xxzzzz[k];

                g_0_y_xyzzzzz_yyyyy[k] = -g_0_y_yzzzzz_yyyyy[k] * ab_x + g_0_y_yzzzzz_xyyyyy[k];

                g_0_y_xyzzzzz_yyyyz[k] = -g_0_y_yzzzzz_yyyyz[k] * ab_x + g_0_y_yzzzzz_xyyyyz[k];

                g_0_y_xyzzzzz_yyyzz[k] = -g_0_y_yzzzzz_yyyzz[k] * ab_x + g_0_y_yzzzzz_xyyyzz[k];

                g_0_y_xyzzzzz_yyzzz[k] = -g_0_y_yzzzzz_yyzzz[k] * ab_x + g_0_y_yzzzzz_xyyzzz[k];

                g_0_y_xyzzzzz_yzzzz[k] = -g_0_y_yzzzzz_yzzzz[k] * ab_x + g_0_y_yzzzzz_xyzzzz[k];

                g_0_y_xyzzzzz_zzzzz[k] = -g_0_y_yzzzzz_zzzzz[k] * ab_x + g_0_y_yzzzzz_xzzzzz[k];
            }

            /// Set up 1323-1344 components of targeted buffer : cbuffer.data(

            auto g_0_y_xzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1323 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1324 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1325 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1326 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1327 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1328 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1329 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1330 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1331 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1332 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1333 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1334 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1335 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1336 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1337 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1338 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1339 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1340 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1341 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1342 * ccomps * dcomps);

            auto g_0_y_xzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1343 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_xzzzzzz_xxxxx, g_0_y_xzzzzzz_xxxxy, g_0_y_xzzzzzz_xxxxz, g_0_y_xzzzzzz_xxxyy, g_0_y_xzzzzzz_xxxyz, g_0_y_xzzzzzz_xxxzz, g_0_y_xzzzzzz_xxyyy, g_0_y_xzzzzzz_xxyyz, g_0_y_xzzzzzz_xxyzz, g_0_y_xzzzzzz_xxzzz, g_0_y_xzzzzzz_xyyyy, g_0_y_xzzzzzz_xyyyz, g_0_y_xzzzzzz_xyyzz, g_0_y_xzzzzzz_xyzzz, g_0_y_xzzzzzz_xzzzz, g_0_y_xzzzzzz_yyyyy, g_0_y_xzzzzzz_yyyyz, g_0_y_xzzzzzz_yyyzz, g_0_y_xzzzzzz_yyzzz, g_0_y_xzzzzzz_yzzzz, g_0_y_xzzzzzz_zzzzz, g_0_y_zzzzzz_xxxxx, g_0_y_zzzzzz_xxxxxx, g_0_y_zzzzzz_xxxxxy, g_0_y_zzzzzz_xxxxxz, g_0_y_zzzzzz_xxxxy, g_0_y_zzzzzz_xxxxyy, g_0_y_zzzzzz_xxxxyz, g_0_y_zzzzzz_xxxxz, g_0_y_zzzzzz_xxxxzz, g_0_y_zzzzzz_xxxyy, g_0_y_zzzzzz_xxxyyy, g_0_y_zzzzzz_xxxyyz, g_0_y_zzzzzz_xxxyz, g_0_y_zzzzzz_xxxyzz, g_0_y_zzzzzz_xxxzz, g_0_y_zzzzzz_xxxzzz, g_0_y_zzzzzz_xxyyy, g_0_y_zzzzzz_xxyyyy, g_0_y_zzzzzz_xxyyyz, g_0_y_zzzzzz_xxyyz, g_0_y_zzzzzz_xxyyzz, g_0_y_zzzzzz_xxyzz, g_0_y_zzzzzz_xxyzzz, g_0_y_zzzzzz_xxzzz, g_0_y_zzzzzz_xxzzzz, g_0_y_zzzzzz_xyyyy, g_0_y_zzzzzz_xyyyyy, g_0_y_zzzzzz_xyyyyz, g_0_y_zzzzzz_xyyyz, g_0_y_zzzzzz_xyyyzz, g_0_y_zzzzzz_xyyzz, g_0_y_zzzzzz_xyyzzz, g_0_y_zzzzzz_xyzzz, g_0_y_zzzzzz_xyzzzz, g_0_y_zzzzzz_xzzzz, g_0_y_zzzzzz_xzzzzz, g_0_y_zzzzzz_yyyyy, g_0_y_zzzzzz_yyyyz, g_0_y_zzzzzz_yyyzz, g_0_y_zzzzzz_yyzzz, g_0_y_zzzzzz_yzzzz, g_0_y_zzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_xzzzzzz_xxxxx[k] = -g_0_y_zzzzzz_xxxxx[k] * ab_x + g_0_y_zzzzzz_xxxxxx[k];

                g_0_y_xzzzzzz_xxxxy[k] = -g_0_y_zzzzzz_xxxxy[k] * ab_x + g_0_y_zzzzzz_xxxxxy[k];

                g_0_y_xzzzzzz_xxxxz[k] = -g_0_y_zzzzzz_xxxxz[k] * ab_x + g_0_y_zzzzzz_xxxxxz[k];

                g_0_y_xzzzzzz_xxxyy[k] = -g_0_y_zzzzzz_xxxyy[k] * ab_x + g_0_y_zzzzzz_xxxxyy[k];

                g_0_y_xzzzzzz_xxxyz[k] = -g_0_y_zzzzzz_xxxyz[k] * ab_x + g_0_y_zzzzzz_xxxxyz[k];

                g_0_y_xzzzzzz_xxxzz[k] = -g_0_y_zzzzzz_xxxzz[k] * ab_x + g_0_y_zzzzzz_xxxxzz[k];

                g_0_y_xzzzzzz_xxyyy[k] = -g_0_y_zzzzzz_xxyyy[k] * ab_x + g_0_y_zzzzzz_xxxyyy[k];

                g_0_y_xzzzzzz_xxyyz[k] = -g_0_y_zzzzzz_xxyyz[k] * ab_x + g_0_y_zzzzzz_xxxyyz[k];

                g_0_y_xzzzzzz_xxyzz[k] = -g_0_y_zzzzzz_xxyzz[k] * ab_x + g_0_y_zzzzzz_xxxyzz[k];

                g_0_y_xzzzzzz_xxzzz[k] = -g_0_y_zzzzzz_xxzzz[k] * ab_x + g_0_y_zzzzzz_xxxzzz[k];

                g_0_y_xzzzzzz_xyyyy[k] = -g_0_y_zzzzzz_xyyyy[k] * ab_x + g_0_y_zzzzzz_xxyyyy[k];

                g_0_y_xzzzzzz_xyyyz[k] = -g_0_y_zzzzzz_xyyyz[k] * ab_x + g_0_y_zzzzzz_xxyyyz[k];

                g_0_y_xzzzzzz_xyyzz[k] = -g_0_y_zzzzzz_xyyzz[k] * ab_x + g_0_y_zzzzzz_xxyyzz[k];

                g_0_y_xzzzzzz_xyzzz[k] = -g_0_y_zzzzzz_xyzzz[k] * ab_x + g_0_y_zzzzzz_xxyzzz[k];

                g_0_y_xzzzzzz_xzzzz[k] = -g_0_y_zzzzzz_xzzzz[k] * ab_x + g_0_y_zzzzzz_xxzzzz[k];

                g_0_y_xzzzzzz_yyyyy[k] = -g_0_y_zzzzzz_yyyyy[k] * ab_x + g_0_y_zzzzzz_xyyyyy[k];

                g_0_y_xzzzzzz_yyyyz[k] = -g_0_y_zzzzzz_yyyyz[k] * ab_x + g_0_y_zzzzzz_xyyyyz[k];

                g_0_y_xzzzzzz_yyyzz[k] = -g_0_y_zzzzzz_yyyzz[k] * ab_x + g_0_y_zzzzzz_xyyyzz[k];

                g_0_y_xzzzzzz_yyzzz[k] = -g_0_y_zzzzzz_yyzzz[k] * ab_x + g_0_y_zzzzzz_xyyzzz[k];

                g_0_y_xzzzzzz_yzzzz[k] = -g_0_y_zzzzzz_yzzzz[k] * ab_x + g_0_y_zzzzzz_xyzzzz[k];

                g_0_y_xzzzzzz_zzzzz[k] = -g_0_y_zzzzzz_zzzzz[k] * ab_x + g_0_y_zzzzzz_xzzzzz[k];
            }

            /// Set up 1344-1365 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1344 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1345 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1346 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1347 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1348 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1349 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1350 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1351 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1352 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1353 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1354 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1355 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1356 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1357 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1358 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1359 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1360 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1361 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1362 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1363 * ccomps * dcomps);

            auto g_0_y_yyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1364 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyyyyy_xxxxx, g_0_y_yyyyyy_xxxxxy, g_0_y_yyyyyy_xxxxy, g_0_y_yyyyyy_xxxxyy, g_0_y_yyyyyy_xxxxyz, g_0_y_yyyyyy_xxxxz, g_0_y_yyyyyy_xxxyy, g_0_y_yyyyyy_xxxyyy, g_0_y_yyyyyy_xxxyyz, g_0_y_yyyyyy_xxxyz, g_0_y_yyyyyy_xxxyzz, g_0_y_yyyyyy_xxxzz, g_0_y_yyyyyy_xxyyy, g_0_y_yyyyyy_xxyyyy, g_0_y_yyyyyy_xxyyyz, g_0_y_yyyyyy_xxyyz, g_0_y_yyyyyy_xxyyzz, g_0_y_yyyyyy_xxyzz, g_0_y_yyyyyy_xxyzzz, g_0_y_yyyyyy_xxzzz, g_0_y_yyyyyy_xyyyy, g_0_y_yyyyyy_xyyyyy, g_0_y_yyyyyy_xyyyyz, g_0_y_yyyyyy_xyyyz, g_0_y_yyyyyy_xyyyzz, g_0_y_yyyyyy_xyyzz, g_0_y_yyyyyy_xyyzzz, g_0_y_yyyyyy_xyzzz, g_0_y_yyyyyy_xyzzzz, g_0_y_yyyyyy_xzzzz, g_0_y_yyyyyy_yyyyy, g_0_y_yyyyyy_yyyyyy, g_0_y_yyyyyy_yyyyyz, g_0_y_yyyyyy_yyyyz, g_0_y_yyyyyy_yyyyzz, g_0_y_yyyyyy_yyyzz, g_0_y_yyyyyy_yyyzzz, g_0_y_yyyyyy_yyzzz, g_0_y_yyyyyy_yyzzzz, g_0_y_yyyyyy_yzzzz, g_0_y_yyyyyy_yzzzzz, g_0_y_yyyyyy_zzzzz, g_0_y_yyyyyyy_xxxxx, g_0_y_yyyyyyy_xxxxy, g_0_y_yyyyyyy_xxxxz, g_0_y_yyyyyyy_xxxyy, g_0_y_yyyyyyy_xxxyz, g_0_y_yyyyyyy_xxxzz, g_0_y_yyyyyyy_xxyyy, g_0_y_yyyyyyy_xxyyz, g_0_y_yyyyyyy_xxyzz, g_0_y_yyyyyyy_xxzzz, g_0_y_yyyyyyy_xyyyy, g_0_y_yyyyyyy_xyyyz, g_0_y_yyyyyyy_xyyzz, g_0_y_yyyyyyy_xyzzz, g_0_y_yyyyyyy_xzzzz, g_0_y_yyyyyyy_yyyyy, g_0_y_yyyyyyy_yyyyz, g_0_y_yyyyyyy_yyyzz, g_0_y_yyyyyyy_yyzzz, g_0_y_yyyyyyy_yzzzz, g_0_y_yyyyyyy_zzzzz, g_yyyyyy_xxxxx, g_yyyyyy_xxxxy, g_yyyyyy_xxxxz, g_yyyyyy_xxxyy, g_yyyyyy_xxxyz, g_yyyyyy_xxxzz, g_yyyyyy_xxyyy, g_yyyyyy_xxyyz, g_yyyyyy_xxyzz, g_yyyyyy_xxzzz, g_yyyyyy_xyyyy, g_yyyyyy_xyyyz, g_yyyyyy_xyyzz, g_yyyyyy_xyzzz, g_yyyyyy_xzzzz, g_yyyyyy_yyyyy, g_yyyyyy_yyyyz, g_yyyyyy_yyyzz, g_yyyyyy_yyzzz, g_yyyyyy_yzzzz, g_yyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyyyyyy_xxxxx[k] = g_yyyyyy_xxxxx[k] - g_0_y_yyyyyy_xxxxx[k] * ab_y + g_0_y_yyyyyy_xxxxxy[k];

                g_0_y_yyyyyyy_xxxxy[k] = g_yyyyyy_xxxxy[k] - g_0_y_yyyyyy_xxxxy[k] * ab_y + g_0_y_yyyyyy_xxxxyy[k];

                g_0_y_yyyyyyy_xxxxz[k] = g_yyyyyy_xxxxz[k] - g_0_y_yyyyyy_xxxxz[k] * ab_y + g_0_y_yyyyyy_xxxxyz[k];

                g_0_y_yyyyyyy_xxxyy[k] = g_yyyyyy_xxxyy[k] - g_0_y_yyyyyy_xxxyy[k] * ab_y + g_0_y_yyyyyy_xxxyyy[k];

                g_0_y_yyyyyyy_xxxyz[k] = g_yyyyyy_xxxyz[k] - g_0_y_yyyyyy_xxxyz[k] * ab_y + g_0_y_yyyyyy_xxxyyz[k];

                g_0_y_yyyyyyy_xxxzz[k] = g_yyyyyy_xxxzz[k] - g_0_y_yyyyyy_xxxzz[k] * ab_y + g_0_y_yyyyyy_xxxyzz[k];

                g_0_y_yyyyyyy_xxyyy[k] = g_yyyyyy_xxyyy[k] - g_0_y_yyyyyy_xxyyy[k] * ab_y + g_0_y_yyyyyy_xxyyyy[k];

                g_0_y_yyyyyyy_xxyyz[k] = g_yyyyyy_xxyyz[k] - g_0_y_yyyyyy_xxyyz[k] * ab_y + g_0_y_yyyyyy_xxyyyz[k];

                g_0_y_yyyyyyy_xxyzz[k] = g_yyyyyy_xxyzz[k] - g_0_y_yyyyyy_xxyzz[k] * ab_y + g_0_y_yyyyyy_xxyyzz[k];

                g_0_y_yyyyyyy_xxzzz[k] = g_yyyyyy_xxzzz[k] - g_0_y_yyyyyy_xxzzz[k] * ab_y + g_0_y_yyyyyy_xxyzzz[k];

                g_0_y_yyyyyyy_xyyyy[k] = g_yyyyyy_xyyyy[k] - g_0_y_yyyyyy_xyyyy[k] * ab_y + g_0_y_yyyyyy_xyyyyy[k];

                g_0_y_yyyyyyy_xyyyz[k] = g_yyyyyy_xyyyz[k] - g_0_y_yyyyyy_xyyyz[k] * ab_y + g_0_y_yyyyyy_xyyyyz[k];

                g_0_y_yyyyyyy_xyyzz[k] = g_yyyyyy_xyyzz[k] - g_0_y_yyyyyy_xyyzz[k] * ab_y + g_0_y_yyyyyy_xyyyzz[k];

                g_0_y_yyyyyyy_xyzzz[k] = g_yyyyyy_xyzzz[k] - g_0_y_yyyyyy_xyzzz[k] * ab_y + g_0_y_yyyyyy_xyyzzz[k];

                g_0_y_yyyyyyy_xzzzz[k] = g_yyyyyy_xzzzz[k] - g_0_y_yyyyyy_xzzzz[k] * ab_y + g_0_y_yyyyyy_xyzzzz[k];

                g_0_y_yyyyyyy_yyyyy[k] = g_yyyyyy_yyyyy[k] - g_0_y_yyyyyy_yyyyy[k] * ab_y + g_0_y_yyyyyy_yyyyyy[k];

                g_0_y_yyyyyyy_yyyyz[k] = g_yyyyyy_yyyyz[k] - g_0_y_yyyyyy_yyyyz[k] * ab_y + g_0_y_yyyyyy_yyyyyz[k];

                g_0_y_yyyyyyy_yyyzz[k] = g_yyyyyy_yyyzz[k] - g_0_y_yyyyyy_yyyzz[k] * ab_y + g_0_y_yyyyyy_yyyyzz[k];

                g_0_y_yyyyyyy_yyzzz[k] = g_yyyyyy_yyzzz[k] - g_0_y_yyyyyy_yyzzz[k] * ab_y + g_0_y_yyyyyy_yyyzzz[k];

                g_0_y_yyyyyyy_yzzzz[k] = g_yyyyyy_yzzzz[k] - g_0_y_yyyyyy_yzzzz[k] * ab_y + g_0_y_yyyyyy_yyzzzz[k];

                g_0_y_yyyyyyy_zzzzz[k] = g_yyyyyy_zzzzz[k] - g_0_y_yyyyyy_zzzzz[k] * ab_y + g_0_y_yyyyyy_yzzzzz[k];
            }

            /// Set up 1365-1386 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1365 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1366 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1367 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1368 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1369 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1370 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1371 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1372 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1373 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1374 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1375 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1376 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1377 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1378 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1379 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1380 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1381 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1382 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1383 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1384 * ccomps * dcomps);

            auto g_0_y_yyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1385 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyyyyy_xxxxx, g_0_y_yyyyyy_xxxxxz, g_0_y_yyyyyy_xxxxy, g_0_y_yyyyyy_xxxxyz, g_0_y_yyyyyy_xxxxz, g_0_y_yyyyyy_xxxxzz, g_0_y_yyyyyy_xxxyy, g_0_y_yyyyyy_xxxyyz, g_0_y_yyyyyy_xxxyz, g_0_y_yyyyyy_xxxyzz, g_0_y_yyyyyy_xxxzz, g_0_y_yyyyyy_xxxzzz, g_0_y_yyyyyy_xxyyy, g_0_y_yyyyyy_xxyyyz, g_0_y_yyyyyy_xxyyz, g_0_y_yyyyyy_xxyyzz, g_0_y_yyyyyy_xxyzz, g_0_y_yyyyyy_xxyzzz, g_0_y_yyyyyy_xxzzz, g_0_y_yyyyyy_xxzzzz, g_0_y_yyyyyy_xyyyy, g_0_y_yyyyyy_xyyyyz, g_0_y_yyyyyy_xyyyz, g_0_y_yyyyyy_xyyyzz, g_0_y_yyyyyy_xyyzz, g_0_y_yyyyyy_xyyzzz, g_0_y_yyyyyy_xyzzz, g_0_y_yyyyyy_xyzzzz, g_0_y_yyyyyy_xzzzz, g_0_y_yyyyyy_xzzzzz, g_0_y_yyyyyy_yyyyy, g_0_y_yyyyyy_yyyyyz, g_0_y_yyyyyy_yyyyz, g_0_y_yyyyyy_yyyyzz, g_0_y_yyyyyy_yyyzz, g_0_y_yyyyyy_yyyzzz, g_0_y_yyyyyy_yyzzz, g_0_y_yyyyyy_yyzzzz, g_0_y_yyyyyy_yzzzz, g_0_y_yyyyyy_yzzzzz, g_0_y_yyyyyy_zzzzz, g_0_y_yyyyyy_zzzzzz, g_0_y_yyyyyyz_xxxxx, g_0_y_yyyyyyz_xxxxy, g_0_y_yyyyyyz_xxxxz, g_0_y_yyyyyyz_xxxyy, g_0_y_yyyyyyz_xxxyz, g_0_y_yyyyyyz_xxxzz, g_0_y_yyyyyyz_xxyyy, g_0_y_yyyyyyz_xxyyz, g_0_y_yyyyyyz_xxyzz, g_0_y_yyyyyyz_xxzzz, g_0_y_yyyyyyz_xyyyy, g_0_y_yyyyyyz_xyyyz, g_0_y_yyyyyyz_xyyzz, g_0_y_yyyyyyz_xyzzz, g_0_y_yyyyyyz_xzzzz, g_0_y_yyyyyyz_yyyyy, g_0_y_yyyyyyz_yyyyz, g_0_y_yyyyyyz_yyyzz, g_0_y_yyyyyyz_yyzzz, g_0_y_yyyyyyz_yzzzz, g_0_y_yyyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyyyyyz_xxxxx[k] = -g_0_y_yyyyyy_xxxxx[k] * ab_z + g_0_y_yyyyyy_xxxxxz[k];

                g_0_y_yyyyyyz_xxxxy[k] = -g_0_y_yyyyyy_xxxxy[k] * ab_z + g_0_y_yyyyyy_xxxxyz[k];

                g_0_y_yyyyyyz_xxxxz[k] = -g_0_y_yyyyyy_xxxxz[k] * ab_z + g_0_y_yyyyyy_xxxxzz[k];

                g_0_y_yyyyyyz_xxxyy[k] = -g_0_y_yyyyyy_xxxyy[k] * ab_z + g_0_y_yyyyyy_xxxyyz[k];

                g_0_y_yyyyyyz_xxxyz[k] = -g_0_y_yyyyyy_xxxyz[k] * ab_z + g_0_y_yyyyyy_xxxyzz[k];

                g_0_y_yyyyyyz_xxxzz[k] = -g_0_y_yyyyyy_xxxzz[k] * ab_z + g_0_y_yyyyyy_xxxzzz[k];

                g_0_y_yyyyyyz_xxyyy[k] = -g_0_y_yyyyyy_xxyyy[k] * ab_z + g_0_y_yyyyyy_xxyyyz[k];

                g_0_y_yyyyyyz_xxyyz[k] = -g_0_y_yyyyyy_xxyyz[k] * ab_z + g_0_y_yyyyyy_xxyyzz[k];

                g_0_y_yyyyyyz_xxyzz[k] = -g_0_y_yyyyyy_xxyzz[k] * ab_z + g_0_y_yyyyyy_xxyzzz[k];

                g_0_y_yyyyyyz_xxzzz[k] = -g_0_y_yyyyyy_xxzzz[k] * ab_z + g_0_y_yyyyyy_xxzzzz[k];

                g_0_y_yyyyyyz_xyyyy[k] = -g_0_y_yyyyyy_xyyyy[k] * ab_z + g_0_y_yyyyyy_xyyyyz[k];

                g_0_y_yyyyyyz_xyyyz[k] = -g_0_y_yyyyyy_xyyyz[k] * ab_z + g_0_y_yyyyyy_xyyyzz[k];

                g_0_y_yyyyyyz_xyyzz[k] = -g_0_y_yyyyyy_xyyzz[k] * ab_z + g_0_y_yyyyyy_xyyzzz[k];

                g_0_y_yyyyyyz_xyzzz[k] = -g_0_y_yyyyyy_xyzzz[k] * ab_z + g_0_y_yyyyyy_xyzzzz[k];

                g_0_y_yyyyyyz_xzzzz[k] = -g_0_y_yyyyyy_xzzzz[k] * ab_z + g_0_y_yyyyyy_xzzzzz[k];

                g_0_y_yyyyyyz_yyyyy[k] = -g_0_y_yyyyyy_yyyyy[k] * ab_z + g_0_y_yyyyyy_yyyyyz[k];

                g_0_y_yyyyyyz_yyyyz[k] = -g_0_y_yyyyyy_yyyyz[k] * ab_z + g_0_y_yyyyyy_yyyyzz[k];

                g_0_y_yyyyyyz_yyyzz[k] = -g_0_y_yyyyyy_yyyzz[k] * ab_z + g_0_y_yyyyyy_yyyzzz[k];

                g_0_y_yyyyyyz_yyzzz[k] = -g_0_y_yyyyyy_yyzzz[k] * ab_z + g_0_y_yyyyyy_yyzzzz[k];

                g_0_y_yyyyyyz_yzzzz[k] = -g_0_y_yyyyyy_yzzzz[k] * ab_z + g_0_y_yyyyyy_yzzzzz[k];

                g_0_y_yyyyyyz_zzzzz[k] = -g_0_y_yyyyyy_zzzzz[k] * ab_z + g_0_y_yyyyyy_zzzzzz[k];
            }

            /// Set up 1386-1407 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1386 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1387 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1388 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1389 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1390 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1391 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1392 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1393 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1394 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1395 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1396 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1397 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1398 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1399 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1400 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1401 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1402 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1403 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1404 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1405 * ccomps * dcomps);

            auto g_0_y_yyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1406 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyyyyz_xxxxx, g_0_y_yyyyyz_xxxxxz, g_0_y_yyyyyz_xxxxy, g_0_y_yyyyyz_xxxxyz, g_0_y_yyyyyz_xxxxz, g_0_y_yyyyyz_xxxxzz, g_0_y_yyyyyz_xxxyy, g_0_y_yyyyyz_xxxyyz, g_0_y_yyyyyz_xxxyz, g_0_y_yyyyyz_xxxyzz, g_0_y_yyyyyz_xxxzz, g_0_y_yyyyyz_xxxzzz, g_0_y_yyyyyz_xxyyy, g_0_y_yyyyyz_xxyyyz, g_0_y_yyyyyz_xxyyz, g_0_y_yyyyyz_xxyyzz, g_0_y_yyyyyz_xxyzz, g_0_y_yyyyyz_xxyzzz, g_0_y_yyyyyz_xxzzz, g_0_y_yyyyyz_xxzzzz, g_0_y_yyyyyz_xyyyy, g_0_y_yyyyyz_xyyyyz, g_0_y_yyyyyz_xyyyz, g_0_y_yyyyyz_xyyyzz, g_0_y_yyyyyz_xyyzz, g_0_y_yyyyyz_xyyzzz, g_0_y_yyyyyz_xyzzz, g_0_y_yyyyyz_xyzzzz, g_0_y_yyyyyz_xzzzz, g_0_y_yyyyyz_xzzzzz, g_0_y_yyyyyz_yyyyy, g_0_y_yyyyyz_yyyyyz, g_0_y_yyyyyz_yyyyz, g_0_y_yyyyyz_yyyyzz, g_0_y_yyyyyz_yyyzz, g_0_y_yyyyyz_yyyzzz, g_0_y_yyyyyz_yyzzz, g_0_y_yyyyyz_yyzzzz, g_0_y_yyyyyz_yzzzz, g_0_y_yyyyyz_yzzzzz, g_0_y_yyyyyz_zzzzz, g_0_y_yyyyyz_zzzzzz, g_0_y_yyyyyzz_xxxxx, g_0_y_yyyyyzz_xxxxy, g_0_y_yyyyyzz_xxxxz, g_0_y_yyyyyzz_xxxyy, g_0_y_yyyyyzz_xxxyz, g_0_y_yyyyyzz_xxxzz, g_0_y_yyyyyzz_xxyyy, g_0_y_yyyyyzz_xxyyz, g_0_y_yyyyyzz_xxyzz, g_0_y_yyyyyzz_xxzzz, g_0_y_yyyyyzz_xyyyy, g_0_y_yyyyyzz_xyyyz, g_0_y_yyyyyzz_xyyzz, g_0_y_yyyyyzz_xyzzz, g_0_y_yyyyyzz_xzzzz, g_0_y_yyyyyzz_yyyyy, g_0_y_yyyyyzz_yyyyz, g_0_y_yyyyyzz_yyyzz, g_0_y_yyyyyzz_yyzzz, g_0_y_yyyyyzz_yzzzz, g_0_y_yyyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyyyyzz_xxxxx[k] = -g_0_y_yyyyyz_xxxxx[k] * ab_z + g_0_y_yyyyyz_xxxxxz[k];

                g_0_y_yyyyyzz_xxxxy[k] = -g_0_y_yyyyyz_xxxxy[k] * ab_z + g_0_y_yyyyyz_xxxxyz[k];

                g_0_y_yyyyyzz_xxxxz[k] = -g_0_y_yyyyyz_xxxxz[k] * ab_z + g_0_y_yyyyyz_xxxxzz[k];

                g_0_y_yyyyyzz_xxxyy[k] = -g_0_y_yyyyyz_xxxyy[k] * ab_z + g_0_y_yyyyyz_xxxyyz[k];

                g_0_y_yyyyyzz_xxxyz[k] = -g_0_y_yyyyyz_xxxyz[k] * ab_z + g_0_y_yyyyyz_xxxyzz[k];

                g_0_y_yyyyyzz_xxxzz[k] = -g_0_y_yyyyyz_xxxzz[k] * ab_z + g_0_y_yyyyyz_xxxzzz[k];

                g_0_y_yyyyyzz_xxyyy[k] = -g_0_y_yyyyyz_xxyyy[k] * ab_z + g_0_y_yyyyyz_xxyyyz[k];

                g_0_y_yyyyyzz_xxyyz[k] = -g_0_y_yyyyyz_xxyyz[k] * ab_z + g_0_y_yyyyyz_xxyyzz[k];

                g_0_y_yyyyyzz_xxyzz[k] = -g_0_y_yyyyyz_xxyzz[k] * ab_z + g_0_y_yyyyyz_xxyzzz[k];

                g_0_y_yyyyyzz_xxzzz[k] = -g_0_y_yyyyyz_xxzzz[k] * ab_z + g_0_y_yyyyyz_xxzzzz[k];

                g_0_y_yyyyyzz_xyyyy[k] = -g_0_y_yyyyyz_xyyyy[k] * ab_z + g_0_y_yyyyyz_xyyyyz[k];

                g_0_y_yyyyyzz_xyyyz[k] = -g_0_y_yyyyyz_xyyyz[k] * ab_z + g_0_y_yyyyyz_xyyyzz[k];

                g_0_y_yyyyyzz_xyyzz[k] = -g_0_y_yyyyyz_xyyzz[k] * ab_z + g_0_y_yyyyyz_xyyzzz[k];

                g_0_y_yyyyyzz_xyzzz[k] = -g_0_y_yyyyyz_xyzzz[k] * ab_z + g_0_y_yyyyyz_xyzzzz[k];

                g_0_y_yyyyyzz_xzzzz[k] = -g_0_y_yyyyyz_xzzzz[k] * ab_z + g_0_y_yyyyyz_xzzzzz[k];

                g_0_y_yyyyyzz_yyyyy[k] = -g_0_y_yyyyyz_yyyyy[k] * ab_z + g_0_y_yyyyyz_yyyyyz[k];

                g_0_y_yyyyyzz_yyyyz[k] = -g_0_y_yyyyyz_yyyyz[k] * ab_z + g_0_y_yyyyyz_yyyyzz[k];

                g_0_y_yyyyyzz_yyyzz[k] = -g_0_y_yyyyyz_yyyzz[k] * ab_z + g_0_y_yyyyyz_yyyzzz[k];

                g_0_y_yyyyyzz_yyzzz[k] = -g_0_y_yyyyyz_yyzzz[k] * ab_z + g_0_y_yyyyyz_yyzzzz[k];

                g_0_y_yyyyyzz_yzzzz[k] = -g_0_y_yyyyyz_yzzzz[k] * ab_z + g_0_y_yyyyyz_yzzzzz[k];

                g_0_y_yyyyyzz_zzzzz[k] = -g_0_y_yyyyyz_zzzzz[k] * ab_z + g_0_y_yyyyyz_zzzzzz[k];
            }

            /// Set up 1407-1428 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1407 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1408 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1409 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1410 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1411 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1412 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1413 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1414 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1415 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1416 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1417 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1418 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1419 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1420 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1421 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1422 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1423 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1424 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1425 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1426 * ccomps * dcomps);

            auto g_0_y_yyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1427 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyyyzz_xxxxx, g_0_y_yyyyzz_xxxxxz, g_0_y_yyyyzz_xxxxy, g_0_y_yyyyzz_xxxxyz, g_0_y_yyyyzz_xxxxz, g_0_y_yyyyzz_xxxxzz, g_0_y_yyyyzz_xxxyy, g_0_y_yyyyzz_xxxyyz, g_0_y_yyyyzz_xxxyz, g_0_y_yyyyzz_xxxyzz, g_0_y_yyyyzz_xxxzz, g_0_y_yyyyzz_xxxzzz, g_0_y_yyyyzz_xxyyy, g_0_y_yyyyzz_xxyyyz, g_0_y_yyyyzz_xxyyz, g_0_y_yyyyzz_xxyyzz, g_0_y_yyyyzz_xxyzz, g_0_y_yyyyzz_xxyzzz, g_0_y_yyyyzz_xxzzz, g_0_y_yyyyzz_xxzzzz, g_0_y_yyyyzz_xyyyy, g_0_y_yyyyzz_xyyyyz, g_0_y_yyyyzz_xyyyz, g_0_y_yyyyzz_xyyyzz, g_0_y_yyyyzz_xyyzz, g_0_y_yyyyzz_xyyzzz, g_0_y_yyyyzz_xyzzz, g_0_y_yyyyzz_xyzzzz, g_0_y_yyyyzz_xzzzz, g_0_y_yyyyzz_xzzzzz, g_0_y_yyyyzz_yyyyy, g_0_y_yyyyzz_yyyyyz, g_0_y_yyyyzz_yyyyz, g_0_y_yyyyzz_yyyyzz, g_0_y_yyyyzz_yyyzz, g_0_y_yyyyzz_yyyzzz, g_0_y_yyyyzz_yyzzz, g_0_y_yyyyzz_yyzzzz, g_0_y_yyyyzz_yzzzz, g_0_y_yyyyzz_yzzzzz, g_0_y_yyyyzz_zzzzz, g_0_y_yyyyzz_zzzzzz, g_0_y_yyyyzzz_xxxxx, g_0_y_yyyyzzz_xxxxy, g_0_y_yyyyzzz_xxxxz, g_0_y_yyyyzzz_xxxyy, g_0_y_yyyyzzz_xxxyz, g_0_y_yyyyzzz_xxxzz, g_0_y_yyyyzzz_xxyyy, g_0_y_yyyyzzz_xxyyz, g_0_y_yyyyzzz_xxyzz, g_0_y_yyyyzzz_xxzzz, g_0_y_yyyyzzz_xyyyy, g_0_y_yyyyzzz_xyyyz, g_0_y_yyyyzzz_xyyzz, g_0_y_yyyyzzz_xyzzz, g_0_y_yyyyzzz_xzzzz, g_0_y_yyyyzzz_yyyyy, g_0_y_yyyyzzz_yyyyz, g_0_y_yyyyzzz_yyyzz, g_0_y_yyyyzzz_yyzzz, g_0_y_yyyyzzz_yzzzz, g_0_y_yyyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyyyzzz_xxxxx[k] = -g_0_y_yyyyzz_xxxxx[k] * ab_z + g_0_y_yyyyzz_xxxxxz[k];

                g_0_y_yyyyzzz_xxxxy[k] = -g_0_y_yyyyzz_xxxxy[k] * ab_z + g_0_y_yyyyzz_xxxxyz[k];

                g_0_y_yyyyzzz_xxxxz[k] = -g_0_y_yyyyzz_xxxxz[k] * ab_z + g_0_y_yyyyzz_xxxxzz[k];

                g_0_y_yyyyzzz_xxxyy[k] = -g_0_y_yyyyzz_xxxyy[k] * ab_z + g_0_y_yyyyzz_xxxyyz[k];

                g_0_y_yyyyzzz_xxxyz[k] = -g_0_y_yyyyzz_xxxyz[k] * ab_z + g_0_y_yyyyzz_xxxyzz[k];

                g_0_y_yyyyzzz_xxxzz[k] = -g_0_y_yyyyzz_xxxzz[k] * ab_z + g_0_y_yyyyzz_xxxzzz[k];

                g_0_y_yyyyzzz_xxyyy[k] = -g_0_y_yyyyzz_xxyyy[k] * ab_z + g_0_y_yyyyzz_xxyyyz[k];

                g_0_y_yyyyzzz_xxyyz[k] = -g_0_y_yyyyzz_xxyyz[k] * ab_z + g_0_y_yyyyzz_xxyyzz[k];

                g_0_y_yyyyzzz_xxyzz[k] = -g_0_y_yyyyzz_xxyzz[k] * ab_z + g_0_y_yyyyzz_xxyzzz[k];

                g_0_y_yyyyzzz_xxzzz[k] = -g_0_y_yyyyzz_xxzzz[k] * ab_z + g_0_y_yyyyzz_xxzzzz[k];

                g_0_y_yyyyzzz_xyyyy[k] = -g_0_y_yyyyzz_xyyyy[k] * ab_z + g_0_y_yyyyzz_xyyyyz[k];

                g_0_y_yyyyzzz_xyyyz[k] = -g_0_y_yyyyzz_xyyyz[k] * ab_z + g_0_y_yyyyzz_xyyyzz[k];

                g_0_y_yyyyzzz_xyyzz[k] = -g_0_y_yyyyzz_xyyzz[k] * ab_z + g_0_y_yyyyzz_xyyzzz[k];

                g_0_y_yyyyzzz_xyzzz[k] = -g_0_y_yyyyzz_xyzzz[k] * ab_z + g_0_y_yyyyzz_xyzzzz[k];

                g_0_y_yyyyzzz_xzzzz[k] = -g_0_y_yyyyzz_xzzzz[k] * ab_z + g_0_y_yyyyzz_xzzzzz[k];

                g_0_y_yyyyzzz_yyyyy[k] = -g_0_y_yyyyzz_yyyyy[k] * ab_z + g_0_y_yyyyzz_yyyyyz[k];

                g_0_y_yyyyzzz_yyyyz[k] = -g_0_y_yyyyzz_yyyyz[k] * ab_z + g_0_y_yyyyzz_yyyyzz[k];

                g_0_y_yyyyzzz_yyyzz[k] = -g_0_y_yyyyzz_yyyzz[k] * ab_z + g_0_y_yyyyzz_yyyzzz[k];

                g_0_y_yyyyzzz_yyzzz[k] = -g_0_y_yyyyzz_yyzzz[k] * ab_z + g_0_y_yyyyzz_yyzzzz[k];

                g_0_y_yyyyzzz_yzzzz[k] = -g_0_y_yyyyzz_yzzzz[k] * ab_z + g_0_y_yyyyzz_yzzzzz[k];

                g_0_y_yyyyzzz_zzzzz[k] = -g_0_y_yyyyzz_zzzzz[k] * ab_z + g_0_y_yyyyzz_zzzzzz[k];
            }

            /// Set up 1428-1449 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1428 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1429 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1430 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1431 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1432 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1433 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1434 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1435 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1436 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1437 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1438 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1439 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1440 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1441 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1442 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1443 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1444 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1445 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1446 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1447 * ccomps * dcomps);

            auto g_0_y_yyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1448 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyyzzz_xxxxx, g_0_y_yyyzzz_xxxxxz, g_0_y_yyyzzz_xxxxy, g_0_y_yyyzzz_xxxxyz, g_0_y_yyyzzz_xxxxz, g_0_y_yyyzzz_xxxxzz, g_0_y_yyyzzz_xxxyy, g_0_y_yyyzzz_xxxyyz, g_0_y_yyyzzz_xxxyz, g_0_y_yyyzzz_xxxyzz, g_0_y_yyyzzz_xxxzz, g_0_y_yyyzzz_xxxzzz, g_0_y_yyyzzz_xxyyy, g_0_y_yyyzzz_xxyyyz, g_0_y_yyyzzz_xxyyz, g_0_y_yyyzzz_xxyyzz, g_0_y_yyyzzz_xxyzz, g_0_y_yyyzzz_xxyzzz, g_0_y_yyyzzz_xxzzz, g_0_y_yyyzzz_xxzzzz, g_0_y_yyyzzz_xyyyy, g_0_y_yyyzzz_xyyyyz, g_0_y_yyyzzz_xyyyz, g_0_y_yyyzzz_xyyyzz, g_0_y_yyyzzz_xyyzz, g_0_y_yyyzzz_xyyzzz, g_0_y_yyyzzz_xyzzz, g_0_y_yyyzzz_xyzzzz, g_0_y_yyyzzz_xzzzz, g_0_y_yyyzzz_xzzzzz, g_0_y_yyyzzz_yyyyy, g_0_y_yyyzzz_yyyyyz, g_0_y_yyyzzz_yyyyz, g_0_y_yyyzzz_yyyyzz, g_0_y_yyyzzz_yyyzz, g_0_y_yyyzzz_yyyzzz, g_0_y_yyyzzz_yyzzz, g_0_y_yyyzzz_yyzzzz, g_0_y_yyyzzz_yzzzz, g_0_y_yyyzzz_yzzzzz, g_0_y_yyyzzz_zzzzz, g_0_y_yyyzzz_zzzzzz, g_0_y_yyyzzzz_xxxxx, g_0_y_yyyzzzz_xxxxy, g_0_y_yyyzzzz_xxxxz, g_0_y_yyyzzzz_xxxyy, g_0_y_yyyzzzz_xxxyz, g_0_y_yyyzzzz_xxxzz, g_0_y_yyyzzzz_xxyyy, g_0_y_yyyzzzz_xxyyz, g_0_y_yyyzzzz_xxyzz, g_0_y_yyyzzzz_xxzzz, g_0_y_yyyzzzz_xyyyy, g_0_y_yyyzzzz_xyyyz, g_0_y_yyyzzzz_xyyzz, g_0_y_yyyzzzz_xyzzz, g_0_y_yyyzzzz_xzzzz, g_0_y_yyyzzzz_yyyyy, g_0_y_yyyzzzz_yyyyz, g_0_y_yyyzzzz_yyyzz, g_0_y_yyyzzzz_yyzzz, g_0_y_yyyzzzz_yzzzz, g_0_y_yyyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyyzzzz_xxxxx[k] = -g_0_y_yyyzzz_xxxxx[k] * ab_z + g_0_y_yyyzzz_xxxxxz[k];

                g_0_y_yyyzzzz_xxxxy[k] = -g_0_y_yyyzzz_xxxxy[k] * ab_z + g_0_y_yyyzzz_xxxxyz[k];

                g_0_y_yyyzzzz_xxxxz[k] = -g_0_y_yyyzzz_xxxxz[k] * ab_z + g_0_y_yyyzzz_xxxxzz[k];

                g_0_y_yyyzzzz_xxxyy[k] = -g_0_y_yyyzzz_xxxyy[k] * ab_z + g_0_y_yyyzzz_xxxyyz[k];

                g_0_y_yyyzzzz_xxxyz[k] = -g_0_y_yyyzzz_xxxyz[k] * ab_z + g_0_y_yyyzzz_xxxyzz[k];

                g_0_y_yyyzzzz_xxxzz[k] = -g_0_y_yyyzzz_xxxzz[k] * ab_z + g_0_y_yyyzzz_xxxzzz[k];

                g_0_y_yyyzzzz_xxyyy[k] = -g_0_y_yyyzzz_xxyyy[k] * ab_z + g_0_y_yyyzzz_xxyyyz[k];

                g_0_y_yyyzzzz_xxyyz[k] = -g_0_y_yyyzzz_xxyyz[k] * ab_z + g_0_y_yyyzzz_xxyyzz[k];

                g_0_y_yyyzzzz_xxyzz[k] = -g_0_y_yyyzzz_xxyzz[k] * ab_z + g_0_y_yyyzzz_xxyzzz[k];

                g_0_y_yyyzzzz_xxzzz[k] = -g_0_y_yyyzzz_xxzzz[k] * ab_z + g_0_y_yyyzzz_xxzzzz[k];

                g_0_y_yyyzzzz_xyyyy[k] = -g_0_y_yyyzzz_xyyyy[k] * ab_z + g_0_y_yyyzzz_xyyyyz[k];

                g_0_y_yyyzzzz_xyyyz[k] = -g_0_y_yyyzzz_xyyyz[k] * ab_z + g_0_y_yyyzzz_xyyyzz[k];

                g_0_y_yyyzzzz_xyyzz[k] = -g_0_y_yyyzzz_xyyzz[k] * ab_z + g_0_y_yyyzzz_xyyzzz[k];

                g_0_y_yyyzzzz_xyzzz[k] = -g_0_y_yyyzzz_xyzzz[k] * ab_z + g_0_y_yyyzzz_xyzzzz[k];

                g_0_y_yyyzzzz_xzzzz[k] = -g_0_y_yyyzzz_xzzzz[k] * ab_z + g_0_y_yyyzzz_xzzzzz[k];

                g_0_y_yyyzzzz_yyyyy[k] = -g_0_y_yyyzzz_yyyyy[k] * ab_z + g_0_y_yyyzzz_yyyyyz[k];

                g_0_y_yyyzzzz_yyyyz[k] = -g_0_y_yyyzzz_yyyyz[k] * ab_z + g_0_y_yyyzzz_yyyyzz[k];

                g_0_y_yyyzzzz_yyyzz[k] = -g_0_y_yyyzzz_yyyzz[k] * ab_z + g_0_y_yyyzzz_yyyzzz[k];

                g_0_y_yyyzzzz_yyzzz[k] = -g_0_y_yyyzzz_yyzzz[k] * ab_z + g_0_y_yyyzzz_yyzzzz[k];

                g_0_y_yyyzzzz_yzzzz[k] = -g_0_y_yyyzzz_yzzzz[k] * ab_z + g_0_y_yyyzzz_yzzzzz[k];

                g_0_y_yyyzzzz_zzzzz[k] = -g_0_y_yyyzzz_zzzzz[k] * ab_z + g_0_y_yyyzzz_zzzzzz[k];
            }

            /// Set up 1449-1470 components of targeted buffer : cbuffer.data(

            auto g_0_y_yyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1449 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1450 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1451 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1452 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1453 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1454 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1455 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1456 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1457 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1458 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1459 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1460 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1461 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1462 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1463 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1464 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1465 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1466 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1467 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1468 * ccomps * dcomps);

            auto g_0_y_yyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1469 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yyzzzz_xxxxx, g_0_y_yyzzzz_xxxxxz, g_0_y_yyzzzz_xxxxy, g_0_y_yyzzzz_xxxxyz, g_0_y_yyzzzz_xxxxz, g_0_y_yyzzzz_xxxxzz, g_0_y_yyzzzz_xxxyy, g_0_y_yyzzzz_xxxyyz, g_0_y_yyzzzz_xxxyz, g_0_y_yyzzzz_xxxyzz, g_0_y_yyzzzz_xxxzz, g_0_y_yyzzzz_xxxzzz, g_0_y_yyzzzz_xxyyy, g_0_y_yyzzzz_xxyyyz, g_0_y_yyzzzz_xxyyz, g_0_y_yyzzzz_xxyyzz, g_0_y_yyzzzz_xxyzz, g_0_y_yyzzzz_xxyzzz, g_0_y_yyzzzz_xxzzz, g_0_y_yyzzzz_xxzzzz, g_0_y_yyzzzz_xyyyy, g_0_y_yyzzzz_xyyyyz, g_0_y_yyzzzz_xyyyz, g_0_y_yyzzzz_xyyyzz, g_0_y_yyzzzz_xyyzz, g_0_y_yyzzzz_xyyzzz, g_0_y_yyzzzz_xyzzz, g_0_y_yyzzzz_xyzzzz, g_0_y_yyzzzz_xzzzz, g_0_y_yyzzzz_xzzzzz, g_0_y_yyzzzz_yyyyy, g_0_y_yyzzzz_yyyyyz, g_0_y_yyzzzz_yyyyz, g_0_y_yyzzzz_yyyyzz, g_0_y_yyzzzz_yyyzz, g_0_y_yyzzzz_yyyzzz, g_0_y_yyzzzz_yyzzz, g_0_y_yyzzzz_yyzzzz, g_0_y_yyzzzz_yzzzz, g_0_y_yyzzzz_yzzzzz, g_0_y_yyzzzz_zzzzz, g_0_y_yyzzzz_zzzzzz, g_0_y_yyzzzzz_xxxxx, g_0_y_yyzzzzz_xxxxy, g_0_y_yyzzzzz_xxxxz, g_0_y_yyzzzzz_xxxyy, g_0_y_yyzzzzz_xxxyz, g_0_y_yyzzzzz_xxxzz, g_0_y_yyzzzzz_xxyyy, g_0_y_yyzzzzz_xxyyz, g_0_y_yyzzzzz_xxyzz, g_0_y_yyzzzzz_xxzzz, g_0_y_yyzzzzz_xyyyy, g_0_y_yyzzzzz_xyyyz, g_0_y_yyzzzzz_xyyzz, g_0_y_yyzzzzz_xyzzz, g_0_y_yyzzzzz_xzzzz, g_0_y_yyzzzzz_yyyyy, g_0_y_yyzzzzz_yyyyz, g_0_y_yyzzzzz_yyyzz, g_0_y_yyzzzzz_yyzzz, g_0_y_yyzzzzz_yzzzz, g_0_y_yyzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yyzzzzz_xxxxx[k] = -g_0_y_yyzzzz_xxxxx[k] * ab_z + g_0_y_yyzzzz_xxxxxz[k];

                g_0_y_yyzzzzz_xxxxy[k] = -g_0_y_yyzzzz_xxxxy[k] * ab_z + g_0_y_yyzzzz_xxxxyz[k];

                g_0_y_yyzzzzz_xxxxz[k] = -g_0_y_yyzzzz_xxxxz[k] * ab_z + g_0_y_yyzzzz_xxxxzz[k];

                g_0_y_yyzzzzz_xxxyy[k] = -g_0_y_yyzzzz_xxxyy[k] * ab_z + g_0_y_yyzzzz_xxxyyz[k];

                g_0_y_yyzzzzz_xxxyz[k] = -g_0_y_yyzzzz_xxxyz[k] * ab_z + g_0_y_yyzzzz_xxxyzz[k];

                g_0_y_yyzzzzz_xxxzz[k] = -g_0_y_yyzzzz_xxxzz[k] * ab_z + g_0_y_yyzzzz_xxxzzz[k];

                g_0_y_yyzzzzz_xxyyy[k] = -g_0_y_yyzzzz_xxyyy[k] * ab_z + g_0_y_yyzzzz_xxyyyz[k];

                g_0_y_yyzzzzz_xxyyz[k] = -g_0_y_yyzzzz_xxyyz[k] * ab_z + g_0_y_yyzzzz_xxyyzz[k];

                g_0_y_yyzzzzz_xxyzz[k] = -g_0_y_yyzzzz_xxyzz[k] * ab_z + g_0_y_yyzzzz_xxyzzz[k];

                g_0_y_yyzzzzz_xxzzz[k] = -g_0_y_yyzzzz_xxzzz[k] * ab_z + g_0_y_yyzzzz_xxzzzz[k];

                g_0_y_yyzzzzz_xyyyy[k] = -g_0_y_yyzzzz_xyyyy[k] * ab_z + g_0_y_yyzzzz_xyyyyz[k];

                g_0_y_yyzzzzz_xyyyz[k] = -g_0_y_yyzzzz_xyyyz[k] * ab_z + g_0_y_yyzzzz_xyyyzz[k];

                g_0_y_yyzzzzz_xyyzz[k] = -g_0_y_yyzzzz_xyyzz[k] * ab_z + g_0_y_yyzzzz_xyyzzz[k];

                g_0_y_yyzzzzz_xyzzz[k] = -g_0_y_yyzzzz_xyzzz[k] * ab_z + g_0_y_yyzzzz_xyzzzz[k];

                g_0_y_yyzzzzz_xzzzz[k] = -g_0_y_yyzzzz_xzzzz[k] * ab_z + g_0_y_yyzzzz_xzzzzz[k];

                g_0_y_yyzzzzz_yyyyy[k] = -g_0_y_yyzzzz_yyyyy[k] * ab_z + g_0_y_yyzzzz_yyyyyz[k];

                g_0_y_yyzzzzz_yyyyz[k] = -g_0_y_yyzzzz_yyyyz[k] * ab_z + g_0_y_yyzzzz_yyyyzz[k];

                g_0_y_yyzzzzz_yyyzz[k] = -g_0_y_yyzzzz_yyyzz[k] * ab_z + g_0_y_yyzzzz_yyyzzz[k];

                g_0_y_yyzzzzz_yyzzz[k] = -g_0_y_yyzzzz_yyzzz[k] * ab_z + g_0_y_yyzzzz_yyzzzz[k];

                g_0_y_yyzzzzz_yzzzz[k] = -g_0_y_yyzzzz_yzzzz[k] * ab_z + g_0_y_yyzzzz_yzzzzz[k];

                g_0_y_yyzzzzz_zzzzz[k] = -g_0_y_yyzzzz_zzzzz[k] * ab_z + g_0_y_yyzzzz_zzzzzz[k];
            }

            /// Set up 1470-1491 components of targeted buffer : cbuffer.data(

            auto g_0_y_yzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1470 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1471 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1472 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1473 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1474 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1475 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1476 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1477 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1478 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1479 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1480 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1481 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1482 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1483 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1484 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1485 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1486 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1487 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1488 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1489 * ccomps * dcomps);

            auto g_0_y_yzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1490 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_yzzzzz_xxxxx, g_0_y_yzzzzz_xxxxxz, g_0_y_yzzzzz_xxxxy, g_0_y_yzzzzz_xxxxyz, g_0_y_yzzzzz_xxxxz, g_0_y_yzzzzz_xxxxzz, g_0_y_yzzzzz_xxxyy, g_0_y_yzzzzz_xxxyyz, g_0_y_yzzzzz_xxxyz, g_0_y_yzzzzz_xxxyzz, g_0_y_yzzzzz_xxxzz, g_0_y_yzzzzz_xxxzzz, g_0_y_yzzzzz_xxyyy, g_0_y_yzzzzz_xxyyyz, g_0_y_yzzzzz_xxyyz, g_0_y_yzzzzz_xxyyzz, g_0_y_yzzzzz_xxyzz, g_0_y_yzzzzz_xxyzzz, g_0_y_yzzzzz_xxzzz, g_0_y_yzzzzz_xxzzzz, g_0_y_yzzzzz_xyyyy, g_0_y_yzzzzz_xyyyyz, g_0_y_yzzzzz_xyyyz, g_0_y_yzzzzz_xyyyzz, g_0_y_yzzzzz_xyyzz, g_0_y_yzzzzz_xyyzzz, g_0_y_yzzzzz_xyzzz, g_0_y_yzzzzz_xyzzzz, g_0_y_yzzzzz_xzzzz, g_0_y_yzzzzz_xzzzzz, g_0_y_yzzzzz_yyyyy, g_0_y_yzzzzz_yyyyyz, g_0_y_yzzzzz_yyyyz, g_0_y_yzzzzz_yyyyzz, g_0_y_yzzzzz_yyyzz, g_0_y_yzzzzz_yyyzzz, g_0_y_yzzzzz_yyzzz, g_0_y_yzzzzz_yyzzzz, g_0_y_yzzzzz_yzzzz, g_0_y_yzzzzz_yzzzzz, g_0_y_yzzzzz_zzzzz, g_0_y_yzzzzz_zzzzzz, g_0_y_yzzzzzz_xxxxx, g_0_y_yzzzzzz_xxxxy, g_0_y_yzzzzzz_xxxxz, g_0_y_yzzzzzz_xxxyy, g_0_y_yzzzzzz_xxxyz, g_0_y_yzzzzzz_xxxzz, g_0_y_yzzzzzz_xxyyy, g_0_y_yzzzzzz_xxyyz, g_0_y_yzzzzzz_xxyzz, g_0_y_yzzzzzz_xxzzz, g_0_y_yzzzzzz_xyyyy, g_0_y_yzzzzzz_xyyyz, g_0_y_yzzzzzz_xyyzz, g_0_y_yzzzzzz_xyzzz, g_0_y_yzzzzzz_xzzzz, g_0_y_yzzzzzz_yyyyy, g_0_y_yzzzzzz_yyyyz, g_0_y_yzzzzzz_yyyzz, g_0_y_yzzzzzz_yyzzz, g_0_y_yzzzzzz_yzzzz, g_0_y_yzzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_yzzzzzz_xxxxx[k] = -g_0_y_yzzzzz_xxxxx[k] * ab_z + g_0_y_yzzzzz_xxxxxz[k];

                g_0_y_yzzzzzz_xxxxy[k] = -g_0_y_yzzzzz_xxxxy[k] * ab_z + g_0_y_yzzzzz_xxxxyz[k];

                g_0_y_yzzzzzz_xxxxz[k] = -g_0_y_yzzzzz_xxxxz[k] * ab_z + g_0_y_yzzzzz_xxxxzz[k];

                g_0_y_yzzzzzz_xxxyy[k] = -g_0_y_yzzzzz_xxxyy[k] * ab_z + g_0_y_yzzzzz_xxxyyz[k];

                g_0_y_yzzzzzz_xxxyz[k] = -g_0_y_yzzzzz_xxxyz[k] * ab_z + g_0_y_yzzzzz_xxxyzz[k];

                g_0_y_yzzzzzz_xxxzz[k] = -g_0_y_yzzzzz_xxxzz[k] * ab_z + g_0_y_yzzzzz_xxxzzz[k];

                g_0_y_yzzzzzz_xxyyy[k] = -g_0_y_yzzzzz_xxyyy[k] * ab_z + g_0_y_yzzzzz_xxyyyz[k];

                g_0_y_yzzzzzz_xxyyz[k] = -g_0_y_yzzzzz_xxyyz[k] * ab_z + g_0_y_yzzzzz_xxyyzz[k];

                g_0_y_yzzzzzz_xxyzz[k] = -g_0_y_yzzzzz_xxyzz[k] * ab_z + g_0_y_yzzzzz_xxyzzz[k];

                g_0_y_yzzzzzz_xxzzz[k] = -g_0_y_yzzzzz_xxzzz[k] * ab_z + g_0_y_yzzzzz_xxzzzz[k];

                g_0_y_yzzzzzz_xyyyy[k] = -g_0_y_yzzzzz_xyyyy[k] * ab_z + g_0_y_yzzzzz_xyyyyz[k];

                g_0_y_yzzzzzz_xyyyz[k] = -g_0_y_yzzzzz_xyyyz[k] * ab_z + g_0_y_yzzzzz_xyyyzz[k];

                g_0_y_yzzzzzz_xyyzz[k] = -g_0_y_yzzzzz_xyyzz[k] * ab_z + g_0_y_yzzzzz_xyyzzz[k];

                g_0_y_yzzzzzz_xyzzz[k] = -g_0_y_yzzzzz_xyzzz[k] * ab_z + g_0_y_yzzzzz_xyzzzz[k];

                g_0_y_yzzzzzz_xzzzz[k] = -g_0_y_yzzzzz_xzzzz[k] * ab_z + g_0_y_yzzzzz_xzzzzz[k];

                g_0_y_yzzzzzz_yyyyy[k] = -g_0_y_yzzzzz_yyyyy[k] * ab_z + g_0_y_yzzzzz_yyyyyz[k];

                g_0_y_yzzzzzz_yyyyz[k] = -g_0_y_yzzzzz_yyyyz[k] * ab_z + g_0_y_yzzzzz_yyyyzz[k];

                g_0_y_yzzzzzz_yyyzz[k] = -g_0_y_yzzzzz_yyyzz[k] * ab_z + g_0_y_yzzzzz_yyyzzz[k];

                g_0_y_yzzzzzz_yyzzz[k] = -g_0_y_yzzzzz_yyzzz[k] * ab_z + g_0_y_yzzzzz_yyzzzz[k];

                g_0_y_yzzzzzz_yzzzz[k] = -g_0_y_yzzzzz_yzzzz[k] * ab_z + g_0_y_yzzzzz_yzzzzz[k];

                g_0_y_yzzzzzz_zzzzz[k] = -g_0_y_yzzzzz_zzzzz[k] * ab_z + g_0_y_yzzzzz_zzzzzz[k];
            }

            /// Set up 1491-1512 components of targeted buffer : cbuffer.data(

            auto g_0_y_zzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1491 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1492 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1493 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1494 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1495 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1496 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1497 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1498 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1499 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1500 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1501 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1502 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1503 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1504 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1505 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1506 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1507 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1508 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1509 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1510 * ccomps * dcomps);

            auto g_0_y_zzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1511 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_y_zzzzzz_xxxxx, g_0_y_zzzzzz_xxxxxz, g_0_y_zzzzzz_xxxxy, g_0_y_zzzzzz_xxxxyz, g_0_y_zzzzzz_xxxxz, g_0_y_zzzzzz_xxxxzz, g_0_y_zzzzzz_xxxyy, g_0_y_zzzzzz_xxxyyz, g_0_y_zzzzzz_xxxyz, g_0_y_zzzzzz_xxxyzz, g_0_y_zzzzzz_xxxzz, g_0_y_zzzzzz_xxxzzz, g_0_y_zzzzzz_xxyyy, g_0_y_zzzzzz_xxyyyz, g_0_y_zzzzzz_xxyyz, g_0_y_zzzzzz_xxyyzz, g_0_y_zzzzzz_xxyzz, g_0_y_zzzzzz_xxyzzz, g_0_y_zzzzzz_xxzzz, g_0_y_zzzzzz_xxzzzz, g_0_y_zzzzzz_xyyyy, g_0_y_zzzzzz_xyyyyz, g_0_y_zzzzzz_xyyyz, g_0_y_zzzzzz_xyyyzz, g_0_y_zzzzzz_xyyzz, g_0_y_zzzzzz_xyyzzz, g_0_y_zzzzzz_xyzzz, g_0_y_zzzzzz_xyzzzz, g_0_y_zzzzzz_xzzzz, g_0_y_zzzzzz_xzzzzz, g_0_y_zzzzzz_yyyyy, g_0_y_zzzzzz_yyyyyz, g_0_y_zzzzzz_yyyyz, g_0_y_zzzzzz_yyyyzz, g_0_y_zzzzzz_yyyzz, g_0_y_zzzzzz_yyyzzz, g_0_y_zzzzzz_yyzzz, g_0_y_zzzzzz_yyzzzz, g_0_y_zzzzzz_yzzzz, g_0_y_zzzzzz_yzzzzz, g_0_y_zzzzzz_zzzzz, g_0_y_zzzzzz_zzzzzz, g_0_y_zzzzzzz_xxxxx, g_0_y_zzzzzzz_xxxxy, g_0_y_zzzzzzz_xxxxz, g_0_y_zzzzzzz_xxxyy, g_0_y_zzzzzzz_xxxyz, g_0_y_zzzzzzz_xxxzz, g_0_y_zzzzzzz_xxyyy, g_0_y_zzzzzzz_xxyyz, g_0_y_zzzzzzz_xxyzz, g_0_y_zzzzzzz_xxzzz, g_0_y_zzzzzzz_xyyyy, g_0_y_zzzzzzz_xyyyz, g_0_y_zzzzzzz_xyyzz, g_0_y_zzzzzzz_xyzzz, g_0_y_zzzzzzz_xzzzz, g_0_y_zzzzzzz_yyyyy, g_0_y_zzzzzzz_yyyyz, g_0_y_zzzzzzz_yyyzz, g_0_y_zzzzzzz_yyzzz, g_0_y_zzzzzzz_yzzzz, g_0_y_zzzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_y_zzzzzzz_xxxxx[k] = -g_0_y_zzzzzz_xxxxx[k] * ab_z + g_0_y_zzzzzz_xxxxxz[k];

                g_0_y_zzzzzzz_xxxxy[k] = -g_0_y_zzzzzz_xxxxy[k] * ab_z + g_0_y_zzzzzz_xxxxyz[k];

                g_0_y_zzzzzzz_xxxxz[k] = -g_0_y_zzzzzz_xxxxz[k] * ab_z + g_0_y_zzzzzz_xxxxzz[k];

                g_0_y_zzzzzzz_xxxyy[k] = -g_0_y_zzzzzz_xxxyy[k] * ab_z + g_0_y_zzzzzz_xxxyyz[k];

                g_0_y_zzzzzzz_xxxyz[k] = -g_0_y_zzzzzz_xxxyz[k] * ab_z + g_0_y_zzzzzz_xxxyzz[k];

                g_0_y_zzzzzzz_xxxzz[k] = -g_0_y_zzzzzz_xxxzz[k] * ab_z + g_0_y_zzzzzz_xxxzzz[k];

                g_0_y_zzzzzzz_xxyyy[k] = -g_0_y_zzzzzz_xxyyy[k] * ab_z + g_0_y_zzzzzz_xxyyyz[k];

                g_0_y_zzzzzzz_xxyyz[k] = -g_0_y_zzzzzz_xxyyz[k] * ab_z + g_0_y_zzzzzz_xxyyzz[k];

                g_0_y_zzzzzzz_xxyzz[k] = -g_0_y_zzzzzz_xxyzz[k] * ab_z + g_0_y_zzzzzz_xxyzzz[k];

                g_0_y_zzzzzzz_xxzzz[k] = -g_0_y_zzzzzz_xxzzz[k] * ab_z + g_0_y_zzzzzz_xxzzzz[k];

                g_0_y_zzzzzzz_xyyyy[k] = -g_0_y_zzzzzz_xyyyy[k] * ab_z + g_0_y_zzzzzz_xyyyyz[k];

                g_0_y_zzzzzzz_xyyyz[k] = -g_0_y_zzzzzz_xyyyz[k] * ab_z + g_0_y_zzzzzz_xyyyzz[k];

                g_0_y_zzzzzzz_xyyzz[k] = -g_0_y_zzzzzz_xyyzz[k] * ab_z + g_0_y_zzzzzz_xyyzzz[k];

                g_0_y_zzzzzzz_xyzzz[k] = -g_0_y_zzzzzz_xyzzz[k] * ab_z + g_0_y_zzzzzz_xyzzzz[k];

                g_0_y_zzzzzzz_xzzzz[k] = -g_0_y_zzzzzz_xzzzz[k] * ab_z + g_0_y_zzzzzz_xzzzzz[k];

                g_0_y_zzzzzzz_yyyyy[k] = -g_0_y_zzzzzz_yyyyy[k] * ab_z + g_0_y_zzzzzz_yyyyyz[k];

                g_0_y_zzzzzzz_yyyyz[k] = -g_0_y_zzzzzz_yyyyz[k] * ab_z + g_0_y_zzzzzz_yyyyzz[k];

                g_0_y_zzzzzzz_yyyzz[k] = -g_0_y_zzzzzz_yyyzz[k] * ab_z + g_0_y_zzzzzz_yyyzzz[k];

                g_0_y_zzzzzzz_yyzzz[k] = -g_0_y_zzzzzz_yyzzz[k] * ab_z + g_0_y_zzzzzz_yyzzzz[k];

                g_0_y_zzzzzzz_yzzzz[k] = -g_0_y_zzzzzz_yzzzz[k] * ab_z + g_0_y_zzzzzz_yzzzzz[k];

                g_0_y_zzzzzzz_zzzzz[k] = -g_0_y_zzzzzz_zzzzz[k] * ab_z + g_0_y_zzzzzz_zzzzzz[k];
            }

            /// Set up 1512-1533 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxxx_xxxxx = cbuffer.data(kh_geom_01_off + 1512 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxxxy = cbuffer.data(kh_geom_01_off + 1513 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxxxz = cbuffer.data(kh_geom_01_off + 1514 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxxyy = cbuffer.data(kh_geom_01_off + 1515 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxxyz = cbuffer.data(kh_geom_01_off + 1516 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxxzz = cbuffer.data(kh_geom_01_off + 1517 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxyyy = cbuffer.data(kh_geom_01_off + 1518 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxyyz = cbuffer.data(kh_geom_01_off + 1519 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxyzz = cbuffer.data(kh_geom_01_off + 1520 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xxzzz = cbuffer.data(kh_geom_01_off + 1521 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xyyyy = cbuffer.data(kh_geom_01_off + 1522 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xyyyz = cbuffer.data(kh_geom_01_off + 1523 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xyyzz = cbuffer.data(kh_geom_01_off + 1524 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xyzzz = cbuffer.data(kh_geom_01_off + 1525 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_xzzzz = cbuffer.data(kh_geom_01_off + 1526 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_yyyyy = cbuffer.data(kh_geom_01_off + 1527 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_yyyyz = cbuffer.data(kh_geom_01_off + 1528 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_yyyzz = cbuffer.data(kh_geom_01_off + 1529 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_yyzzz = cbuffer.data(kh_geom_01_off + 1530 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_yzzzz = cbuffer.data(kh_geom_01_off + 1531 * ccomps * dcomps);

            auto g_0_z_xxxxxxx_zzzzz = cbuffer.data(kh_geom_01_off + 1532 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxx_xxxxx, g_0_z_xxxxxx_xxxxxx, g_0_z_xxxxxx_xxxxxy, g_0_z_xxxxxx_xxxxxz, g_0_z_xxxxxx_xxxxy, g_0_z_xxxxxx_xxxxyy, g_0_z_xxxxxx_xxxxyz, g_0_z_xxxxxx_xxxxz, g_0_z_xxxxxx_xxxxzz, g_0_z_xxxxxx_xxxyy, g_0_z_xxxxxx_xxxyyy, g_0_z_xxxxxx_xxxyyz, g_0_z_xxxxxx_xxxyz, g_0_z_xxxxxx_xxxyzz, g_0_z_xxxxxx_xxxzz, g_0_z_xxxxxx_xxxzzz, g_0_z_xxxxxx_xxyyy, g_0_z_xxxxxx_xxyyyy, g_0_z_xxxxxx_xxyyyz, g_0_z_xxxxxx_xxyyz, g_0_z_xxxxxx_xxyyzz, g_0_z_xxxxxx_xxyzz, g_0_z_xxxxxx_xxyzzz, g_0_z_xxxxxx_xxzzz, g_0_z_xxxxxx_xxzzzz, g_0_z_xxxxxx_xyyyy, g_0_z_xxxxxx_xyyyyy, g_0_z_xxxxxx_xyyyyz, g_0_z_xxxxxx_xyyyz, g_0_z_xxxxxx_xyyyzz, g_0_z_xxxxxx_xyyzz, g_0_z_xxxxxx_xyyzzz, g_0_z_xxxxxx_xyzzz, g_0_z_xxxxxx_xyzzzz, g_0_z_xxxxxx_xzzzz, g_0_z_xxxxxx_xzzzzz, g_0_z_xxxxxx_yyyyy, g_0_z_xxxxxx_yyyyz, g_0_z_xxxxxx_yyyzz, g_0_z_xxxxxx_yyzzz, g_0_z_xxxxxx_yzzzz, g_0_z_xxxxxx_zzzzz, g_0_z_xxxxxxx_xxxxx, g_0_z_xxxxxxx_xxxxy, g_0_z_xxxxxxx_xxxxz, g_0_z_xxxxxxx_xxxyy, g_0_z_xxxxxxx_xxxyz, g_0_z_xxxxxxx_xxxzz, g_0_z_xxxxxxx_xxyyy, g_0_z_xxxxxxx_xxyyz, g_0_z_xxxxxxx_xxyzz, g_0_z_xxxxxxx_xxzzz, g_0_z_xxxxxxx_xyyyy, g_0_z_xxxxxxx_xyyyz, g_0_z_xxxxxxx_xyyzz, g_0_z_xxxxxxx_xyzzz, g_0_z_xxxxxxx_xzzzz, g_0_z_xxxxxxx_yyyyy, g_0_z_xxxxxxx_yyyyz, g_0_z_xxxxxxx_yyyzz, g_0_z_xxxxxxx_yyzzz, g_0_z_xxxxxxx_yzzzz, g_0_z_xxxxxxx_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxxx_xxxxx[k] = -g_0_z_xxxxxx_xxxxx[k] * ab_x + g_0_z_xxxxxx_xxxxxx[k];

                g_0_z_xxxxxxx_xxxxy[k] = -g_0_z_xxxxxx_xxxxy[k] * ab_x + g_0_z_xxxxxx_xxxxxy[k];

                g_0_z_xxxxxxx_xxxxz[k] = -g_0_z_xxxxxx_xxxxz[k] * ab_x + g_0_z_xxxxxx_xxxxxz[k];

                g_0_z_xxxxxxx_xxxyy[k] = -g_0_z_xxxxxx_xxxyy[k] * ab_x + g_0_z_xxxxxx_xxxxyy[k];

                g_0_z_xxxxxxx_xxxyz[k] = -g_0_z_xxxxxx_xxxyz[k] * ab_x + g_0_z_xxxxxx_xxxxyz[k];

                g_0_z_xxxxxxx_xxxzz[k] = -g_0_z_xxxxxx_xxxzz[k] * ab_x + g_0_z_xxxxxx_xxxxzz[k];

                g_0_z_xxxxxxx_xxyyy[k] = -g_0_z_xxxxxx_xxyyy[k] * ab_x + g_0_z_xxxxxx_xxxyyy[k];

                g_0_z_xxxxxxx_xxyyz[k] = -g_0_z_xxxxxx_xxyyz[k] * ab_x + g_0_z_xxxxxx_xxxyyz[k];

                g_0_z_xxxxxxx_xxyzz[k] = -g_0_z_xxxxxx_xxyzz[k] * ab_x + g_0_z_xxxxxx_xxxyzz[k];

                g_0_z_xxxxxxx_xxzzz[k] = -g_0_z_xxxxxx_xxzzz[k] * ab_x + g_0_z_xxxxxx_xxxzzz[k];

                g_0_z_xxxxxxx_xyyyy[k] = -g_0_z_xxxxxx_xyyyy[k] * ab_x + g_0_z_xxxxxx_xxyyyy[k];

                g_0_z_xxxxxxx_xyyyz[k] = -g_0_z_xxxxxx_xyyyz[k] * ab_x + g_0_z_xxxxxx_xxyyyz[k];

                g_0_z_xxxxxxx_xyyzz[k] = -g_0_z_xxxxxx_xyyzz[k] * ab_x + g_0_z_xxxxxx_xxyyzz[k];

                g_0_z_xxxxxxx_xyzzz[k] = -g_0_z_xxxxxx_xyzzz[k] * ab_x + g_0_z_xxxxxx_xxyzzz[k];

                g_0_z_xxxxxxx_xzzzz[k] = -g_0_z_xxxxxx_xzzzz[k] * ab_x + g_0_z_xxxxxx_xxzzzz[k];

                g_0_z_xxxxxxx_yyyyy[k] = -g_0_z_xxxxxx_yyyyy[k] * ab_x + g_0_z_xxxxxx_xyyyyy[k];

                g_0_z_xxxxxxx_yyyyz[k] = -g_0_z_xxxxxx_yyyyz[k] * ab_x + g_0_z_xxxxxx_xyyyyz[k];

                g_0_z_xxxxxxx_yyyzz[k] = -g_0_z_xxxxxx_yyyzz[k] * ab_x + g_0_z_xxxxxx_xyyyzz[k];

                g_0_z_xxxxxxx_yyzzz[k] = -g_0_z_xxxxxx_yyzzz[k] * ab_x + g_0_z_xxxxxx_xyyzzz[k];

                g_0_z_xxxxxxx_yzzzz[k] = -g_0_z_xxxxxx_yzzzz[k] * ab_x + g_0_z_xxxxxx_xyzzzz[k];

                g_0_z_xxxxxxx_zzzzz[k] = -g_0_z_xxxxxx_zzzzz[k] * ab_x + g_0_z_xxxxxx_xzzzzz[k];
            }

            /// Set up 1533-1554 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxxy_xxxxx = cbuffer.data(kh_geom_01_off + 1533 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxxxy = cbuffer.data(kh_geom_01_off + 1534 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxxxz = cbuffer.data(kh_geom_01_off + 1535 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxxyy = cbuffer.data(kh_geom_01_off + 1536 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxxyz = cbuffer.data(kh_geom_01_off + 1537 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxxzz = cbuffer.data(kh_geom_01_off + 1538 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxyyy = cbuffer.data(kh_geom_01_off + 1539 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxyyz = cbuffer.data(kh_geom_01_off + 1540 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxyzz = cbuffer.data(kh_geom_01_off + 1541 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xxzzz = cbuffer.data(kh_geom_01_off + 1542 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xyyyy = cbuffer.data(kh_geom_01_off + 1543 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xyyyz = cbuffer.data(kh_geom_01_off + 1544 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xyyzz = cbuffer.data(kh_geom_01_off + 1545 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xyzzz = cbuffer.data(kh_geom_01_off + 1546 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_xzzzz = cbuffer.data(kh_geom_01_off + 1547 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_yyyyy = cbuffer.data(kh_geom_01_off + 1548 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_yyyyz = cbuffer.data(kh_geom_01_off + 1549 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_yyyzz = cbuffer.data(kh_geom_01_off + 1550 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_yyzzz = cbuffer.data(kh_geom_01_off + 1551 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_yzzzz = cbuffer.data(kh_geom_01_off + 1552 * ccomps * dcomps);

            auto g_0_z_xxxxxxy_zzzzz = cbuffer.data(kh_geom_01_off + 1553 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxxy_xxxxx, g_0_z_xxxxxxy_xxxxy, g_0_z_xxxxxxy_xxxxz, g_0_z_xxxxxxy_xxxyy, g_0_z_xxxxxxy_xxxyz, g_0_z_xxxxxxy_xxxzz, g_0_z_xxxxxxy_xxyyy, g_0_z_xxxxxxy_xxyyz, g_0_z_xxxxxxy_xxyzz, g_0_z_xxxxxxy_xxzzz, g_0_z_xxxxxxy_xyyyy, g_0_z_xxxxxxy_xyyyz, g_0_z_xxxxxxy_xyyzz, g_0_z_xxxxxxy_xyzzz, g_0_z_xxxxxxy_xzzzz, g_0_z_xxxxxxy_yyyyy, g_0_z_xxxxxxy_yyyyz, g_0_z_xxxxxxy_yyyzz, g_0_z_xxxxxxy_yyzzz, g_0_z_xxxxxxy_yzzzz, g_0_z_xxxxxxy_zzzzz, g_0_z_xxxxxy_xxxxx, g_0_z_xxxxxy_xxxxxx, g_0_z_xxxxxy_xxxxxy, g_0_z_xxxxxy_xxxxxz, g_0_z_xxxxxy_xxxxy, g_0_z_xxxxxy_xxxxyy, g_0_z_xxxxxy_xxxxyz, g_0_z_xxxxxy_xxxxz, g_0_z_xxxxxy_xxxxzz, g_0_z_xxxxxy_xxxyy, g_0_z_xxxxxy_xxxyyy, g_0_z_xxxxxy_xxxyyz, g_0_z_xxxxxy_xxxyz, g_0_z_xxxxxy_xxxyzz, g_0_z_xxxxxy_xxxzz, g_0_z_xxxxxy_xxxzzz, g_0_z_xxxxxy_xxyyy, g_0_z_xxxxxy_xxyyyy, g_0_z_xxxxxy_xxyyyz, g_0_z_xxxxxy_xxyyz, g_0_z_xxxxxy_xxyyzz, g_0_z_xxxxxy_xxyzz, g_0_z_xxxxxy_xxyzzz, g_0_z_xxxxxy_xxzzz, g_0_z_xxxxxy_xxzzzz, g_0_z_xxxxxy_xyyyy, g_0_z_xxxxxy_xyyyyy, g_0_z_xxxxxy_xyyyyz, g_0_z_xxxxxy_xyyyz, g_0_z_xxxxxy_xyyyzz, g_0_z_xxxxxy_xyyzz, g_0_z_xxxxxy_xyyzzz, g_0_z_xxxxxy_xyzzz, g_0_z_xxxxxy_xyzzzz, g_0_z_xxxxxy_xzzzz, g_0_z_xxxxxy_xzzzzz, g_0_z_xxxxxy_yyyyy, g_0_z_xxxxxy_yyyyz, g_0_z_xxxxxy_yyyzz, g_0_z_xxxxxy_yyzzz, g_0_z_xxxxxy_yzzzz, g_0_z_xxxxxy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxxy_xxxxx[k] = -g_0_z_xxxxxy_xxxxx[k] * ab_x + g_0_z_xxxxxy_xxxxxx[k];

                g_0_z_xxxxxxy_xxxxy[k] = -g_0_z_xxxxxy_xxxxy[k] * ab_x + g_0_z_xxxxxy_xxxxxy[k];

                g_0_z_xxxxxxy_xxxxz[k] = -g_0_z_xxxxxy_xxxxz[k] * ab_x + g_0_z_xxxxxy_xxxxxz[k];

                g_0_z_xxxxxxy_xxxyy[k] = -g_0_z_xxxxxy_xxxyy[k] * ab_x + g_0_z_xxxxxy_xxxxyy[k];

                g_0_z_xxxxxxy_xxxyz[k] = -g_0_z_xxxxxy_xxxyz[k] * ab_x + g_0_z_xxxxxy_xxxxyz[k];

                g_0_z_xxxxxxy_xxxzz[k] = -g_0_z_xxxxxy_xxxzz[k] * ab_x + g_0_z_xxxxxy_xxxxzz[k];

                g_0_z_xxxxxxy_xxyyy[k] = -g_0_z_xxxxxy_xxyyy[k] * ab_x + g_0_z_xxxxxy_xxxyyy[k];

                g_0_z_xxxxxxy_xxyyz[k] = -g_0_z_xxxxxy_xxyyz[k] * ab_x + g_0_z_xxxxxy_xxxyyz[k];

                g_0_z_xxxxxxy_xxyzz[k] = -g_0_z_xxxxxy_xxyzz[k] * ab_x + g_0_z_xxxxxy_xxxyzz[k];

                g_0_z_xxxxxxy_xxzzz[k] = -g_0_z_xxxxxy_xxzzz[k] * ab_x + g_0_z_xxxxxy_xxxzzz[k];

                g_0_z_xxxxxxy_xyyyy[k] = -g_0_z_xxxxxy_xyyyy[k] * ab_x + g_0_z_xxxxxy_xxyyyy[k];

                g_0_z_xxxxxxy_xyyyz[k] = -g_0_z_xxxxxy_xyyyz[k] * ab_x + g_0_z_xxxxxy_xxyyyz[k];

                g_0_z_xxxxxxy_xyyzz[k] = -g_0_z_xxxxxy_xyyzz[k] * ab_x + g_0_z_xxxxxy_xxyyzz[k];

                g_0_z_xxxxxxy_xyzzz[k] = -g_0_z_xxxxxy_xyzzz[k] * ab_x + g_0_z_xxxxxy_xxyzzz[k];

                g_0_z_xxxxxxy_xzzzz[k] = -g_0_z_xxxxxy_xzzzz[k] * ab_x + g_0_z_xxxxxy_xxzzzz[k];

                g_0_z_xxxxxxy_yyyyy[k] = -g_0_z_xxxxxy_yyyyy[k] * ab_x + g_0_z_xxxxxy_xyyyyy[k];

                g_0_z_xxxxxxy_yyyyz[k] = -g_0_z_xxxxxy_yyyyz[k] * ab_x + g_0_z_xxxxxy_xyyyyz[k];

                g_0_z_xxxxxxy_yyyzz[k] = -g_0_z_xxxxxy_yyyzz[k] * ab_x + g_0_z_xxxxxy_xyyyzz[k];

                g_0_z_xxxxxxy_yyzzz[k] = -g_0_z_xxxxxy_yyzzz[k] * ab_x + g_0_z_xxxxxy_xyyzzz[k];

                g_0_z_xxxxxxy_yzzzz[k] = -g_0_z_xxxxxy_yzzzz[k] * ab_x + g_0_z_xxxxxy_xyzzzz[k];

                g_0_z_xxxxxxy_zzzzz[k] = -g_0_z_xxxxxy_zzzzz[k] * ab_x + g_0_z_xxxxxy_xzzzzz[k];
            }

            /// Set up 1554-1575 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxxz_xxxxx = cbuffer.data(kh_geom_01_off + 1554 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxxxy = cbuffer.data(kh_geom_01_off + 1555 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxxxz = cbuffer.data(kh_geom_01_off + 1556 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxxyy = cbuffer.data(kh_geom_01_off + 1557 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxxyz = cbuffer.data(kh_geom_01_off + 1558 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxxzz = cbuffer.data(kh_geom_01_off + 1559 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxyyy = cbuffer.data(kh_geom_01_off + 1560 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxyyz = cbuffer.data(kh_geom_01_off + 1561 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxyzz = cbuffer.data(kh_geom_01_off + 1562 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xxzzz = cbuffer.data(kh_geom_01_off + 1563 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xyyyy = cbuffer.data(kh_geom_01_off + 1564 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xyyyz = cbuffer.data(kh_geom_01_off + 1565 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xyyzz = cbuffer.data(kh_geom_01_off + 1566 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xyzzz = cbuffer.data(kh_geom_01_off + 1567 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_xzzzz = cbuffer.data(kh_geom_01_off + 1568 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_yyyyy = cbuffer.data(kh_geom_01_off + 1569 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_yyyyz = cbuffer.data(kh_geom_01_off + 1570 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_yyyzz = cbuffer.data(kh_geom_01_off + 1571 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_yyzzz = cbuffer.data(kh_geom_01_off + 1572 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_yzzzz = cbuffer.data(kh_geom_01_off + 1573 * ccomps * dcomps);

            auto g_0_z_xxxxxxz_zzzzz = cbuffer.data(kh_geom_01_off + 1574 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxxz_xxxxx, g_0_z_xxxxxxz_xxxxy, g_0_z_xxxxxxz_xxxxz, g_0_z_xxxxxxz_xxxyy, g_0_z_xxxxxxz_xxxyz, g_0_z_xxxxxxz_xxxzz, g_0_z_xxxxxxz_xxyyy, g_0_z_xxxxxxz_xxyyz, g_0_z_xxxxxxz_xxyzz, g_0_z_xxxxxxz_xxzzz, g_0_z_xxxxxxz_xyyyy, g_0_z_xxxxxxz_xyyyz, g_0_z_xxxxxxz_xyyzz, g_0_z_xxxxxxz_xyzzz, g_0_z_xxxxxxz_xzzzz, g_0_z_xxxxxxz_yyyyy, g_0_z_xxxxxxz_yyyyz, g_0_z_xxxxxxz_yyyzz, g_0_z_xxxxxxz_yyzzz, g_0_z_xxxxxxz_yzzzz, g_0_z_xxxxxxz_zzzzz, g_0_z_xxxxxz_xxxxx, g_0_z_xxxxxz_xxxxxx, g_0_z_xxxxxz_xxxxxy, g_0_z_xxxxxz_xxxxxz, g_0_z_xxxxxz_xxxxy, g_0_z_xxxxxz_xxxxyy, g_0_z_xxxxxz_xxxxyz, g_0_z_xxxxxz_xxxxz, g_0_z_xxxxxz_xxxxzz, g_0_z_xxxxxz_xxxyy, g_0_z_xxxxxz_xxxyyy, g_0_z_xxxxxz_xxxyyz, g_0_z_xxxxxz_xxxyz, g_0_z_xxxxxz_xxxyzz, g_0_z_xxxxxz_xxxzz, g_0_z_xxxxxz_xxxzzz, g_0_z_xxxxxz_xxyyy, g_0_z_xxxxxz_xxyyyy, g_0_z_xxxxxz_xxyyyz, g_0_z_xxxxxz_xxyyz, g_0_z_xxxxxz_xxyyzz, g_0_z_xxxxxz_xxyzz, g_0_z_xxxxxz_xxyzzz, g_0_z_xxxxxz_xxzzz, g_0_z_xxxxxz_xxzzzz, g_0_z_xxxxxz_xyyyy, g_0_z_xxxxxz_xyyyyy, g_0_z_xxxxxz_xyyyyz, g_0_z_xxxxxz_xyyyz, g_0_z_xxxxxz_xyyyzz, g_0_z_xxxxxz_xyyzz, g_0_z_xxxxxz_xyyzzz, g_0_z_xxxxxz_xyzzz, g_0_z_xxxxxz_xyzzzz, g_0_z_xxxxxz_xzzzz, g_0_z_xxxxxz_xzzzzz, g_0_z_xxxxxz_yyyyy, g_0_z_xxxxxz_yyyyz, g_0_z_xxxxxz_yyyzz, g_0_z_xxxxxz_yyzzz, g_0_z_xxxxxz_yzzzz, g_0_z_xxxxxz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxxz_xxxxx[k] = -g_0_z_xxxxxz_xxxxx[k] * ab_x + g_0_z_xxxxxz_xxxxxx[k];

                g_0_z_xxxxxxz_xxxxy[k] = -g_0_z_xxxxxz_xxxxy[k] * ab_x + g_0_z_xxxxxz_xxxxxy[k];

                g_0_z_xxxxxxz_xxxxz[k] = -g_0_z_xxxxxz_xxxxz[k] * ab_x + g_0_z_xxxxxz_xxxxxz[k];

                g_0_z_xxxxxxz_xxxyy[k] = -g_0_z_xxxxxz_xxxyy[k] * ab_x + g_0_z_xxxxxz_xxxxyy[k];

                g_0_z_xxxxxxz_xxxyz[k] = -g_0_z_xxxxxz_xxxyz[k] * ab_x + g_0_z_xxxxxz_xxxxyz[k];

                g_0_z_xxxxxxz_xxxzz[k] = -g_0_z_xxxxxz_xxxzz[k] * ab_x + g_0_z_xxxxxz_xxxxzz[k];

                g_0_z_xxxxxxz_xxyyy[k] = -g_0_z_xxxxxz_xxyyy[k] * ab_x + g_0_z_xxxxxz_xxxyyy[k];

                g_0_z_xxxxxxz_xxyyz[k] = -g_0_z_xxxxxz_xxyyz[k] * ab_x + g_0_z_xxxxxz_xxxyyz[k];

                g_0_z_xxxxxxz_xxyzz[k] = -g_0_z_xxxxxz_xxyzz[k] * ab_x + g_0_z_xxxxxz_xxxyzz[k];

                g_0_z_xxxxxxz_xxzzz[k] = -g_0_z_xxxxxz_xxzzz[k] * ab_x + g_0_z_xxxxxz_xxxzzz[k];

                g_0_z_xxxxxxz_xyyyy[k] = -g_0_z_xxxxxz_xyyyy[k] * ab_x + g_0_z_xxxxxz_xxyyyy[k];

                g_0_z_xxxxxxz_xyyyz[k] = -g_0_z_xxxxxz_xyyyz[k] * ab_x + g_0_z_xxxxxz_xxyyyz[k];

                g_0_z_xxxxxxz_xyyzz[k] = -g_0_z_xxxxxz_xyyzz[k] * ab_x + g_0_z_xxxxxz_xxyyzz[k];

                g_0_z_xxxxxxz_xyzzz[k] = -g_0_z_xxxxxz_xyzzz[k] * ab_x + g_0_z_xxxxxz_xxyzzz[k];

                g_0_z_xxxxxxz_xzzzz[k] = -g_0_z_xxxxxz_xzzzz[k] * ab_x + g_0_z_xxxxxz_xxzzzz[k];

                g_0_z_xxxxxxz_yyyyy[k] = -g_0_z_xxxxxz_yyyyy[k] * ab_x + g_0_z_xxxxxz_xyyyyy[k];

                g_0_z_xxxxxxz_yyyyz[k] = -g_0_z_xxxxxz_yyyyz[k] * ab_x + g_0_z_xxxxxz_xyyyyz[k];

                g_0_z_xxxxxxz_yyyzz[k] = -g_0_z_xxxxxz_yyyzz[k] * ab_x + g_0_z_xxxxxz_xyyyzz[k];

                g_0_z_xxxxxxz_yyzzz[k] = -g_0_z_xxxxxz_yyzzz[k] * ab_x + g_0_z_xxxxxz_xyyzzz[k];

                g_0_z_xxxxxxz_yzzzz[k] = -g_0_z_xxxxxz_yzzzz[k] * ab_x + g_0_z_xxxxxz_xyzzzz[k];

                g_0_z_xxxxxxz_zzzzz[k] = -g_0_z_xxxxxz_zzzzz[k] * ab_x + g_0_z_xxxxxz_xzzzzz[k];
            }

            /// Set up 1575-1596 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxyy_xxxxx = cbuffer.data(kh_geom_01_off + 1575 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxxxy = cbuffer.data(kh_geom_01_off + 1576 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxxxz = cbuffer.data(kh_geom_01_off + 1577 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxxyy = cbuffer.data(kh_geom_01_off + 1578 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxxyz = cbuffer.data(kh_geom_01_off + 1579 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxxzz = cbuffer.data(kh_geom_01_off + 1580 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxyyy = cbuffer.data(kh_geom_01_off + 1581 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxyyz = cbuffer.data(kh_geom_01_off + 1582 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxyzz = cbuffer.data(kh_geom_01_off + 1583 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xxzzz = cbuffer.data(kh_geom_01_off + 1584 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xyyyy = cbuffer.data(kh_geom_01_off + 1585 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xyyyz = cbuffer.data(kh_geom_01_off + 1586 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xyyzz = cbuffer.data(kh_geom_01_off + 1587 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xyzzz = cbuffer.data(kh_geom_01_off + 1588 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_xzzzz = cbuffer.data(kh_geom_01_off + 1589 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_yyyyy = cbuffer.data(kh_geom_01_off + 1590 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_yyyyz = cbuffer.data(kh_geom_01_off + 1591 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_yyyzz = cbuffer.data(kh_geom_01_off + 1592 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_yyzzz = cbuffer.data(kh_geom_01_off + 1593 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_yzzzz = cbuffer.data(kh_geom_01_off + 1594 * ccomps * dcomps);

            auto g_0_z_xxxxxyy_zzzzz = cbuffer.data(kh_geom_01_off + 1595 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxyy_xxxxx, g_0_z_xxxxxyy_xxxxy, g_0_z_xxxxxyy_xxxxz, g_0_z_xxxxxyy_xxxyy, g_0_z_xxxxxyy_xxxyz, g_0_z_xxxxxyy_xxxzz, g_0_z_xxxxxyy_xxyyy, g_0_z_xxxxxyy_xxyyz, g_0_z_xxxxxyy_xxyzz, g_0_z_xxxxxyy_xxzzz, g_0_z_xxxxxyy_xyyyy, g_0_z_xxxxxyy_xyyyz, g_0_z_xxxxxyy_xyyzz, g_0_z_xxxxxyy_xyzzz, g_0_z_xxxxxyy_xzzzz, g_0_z_xxxxxyy_yyyyy, g_0_z_xxxxxyy_yyyyz, g_0_z_xxxxxyy_yyyzz, g_0_z_xxxxxyy_yyzzz, g_0_z_xxxxxyy_yzzzz, g_0_z_xxxxxyy_zzzzz, g_0_z_xxxxyy_xxxxx, g_0_z_xxxxyy_xxxxxx, g_0_z_xxxxyy_xxxxxy, g_0_z_xxxxyy_xxxxxz, g_0_z_xxxxyy_xxxxy, g_0_z_xxxxyy_xxxxyy, g_0_z_xxxxyy_xxxxyz, g_0_z_xxxxyy_xxxxz, g_0_z_xxxxyy_xxxxzz, g_0_z_xxxxyy_xxxyy, g_0_z_xxxxyy_xxxyyy, g_0_z_xxxxyy_xxxyyz, g_0_z_xxxxyy_xxxyz, g_0_z_xxxxyy_xxxyzz, g_0_z_xxxxyy_xxxzz, g_0_z_xxxxyy_xxxzzz, g_0_z_xxxxyy_xxyyy, g_0_z_xxxxyy_xxyyyy, g_0_z_xxxxyy_xxyyyz, g_0_z_xxxxyy_xxyyz, g_0_z_xxxxyy_xxyyzz, g_0_z_xxxxyy_xxyzz, g_0_z_xxxxyy_xxyzzz, g_0_z_xxxxyy_xxzzz, g_0_z_xxxxyy_xxzzzz, g_0_z_xxxxyy_xyyyy, g_0_z_xxxxyy_xyyyyy, g_0_z_xxxxyy_xyyyyz, g_0_z_xxxxyy_xyyyz, g_0_z_xxxxyy_xyyyzz, g_0_z_xxxxyy_xyyzz, g_0_z_xxxxyy_xyyzzz, g_0_z_xxxxyy_xyzzz, g_0_z_xxxxyy_xyzzzz, g_0_z_xxxxyy_xzzzz, g_0_z_xxxxyy_xzzzzz, g_0_z_xxxxyy_yyyyy, g_0_z_xxxxyy_yyyyz, g_0_z_xxxxyy_yyyzz, g_0_z_xxxxyy_yyzzz, g_0_z_xxxxyy_yzzzz, g_0_z_xxxxyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxyy_xxxxx[k] = -g_0_z_xxxxyy_xxxxx[k] * ab_x + g_0_z_xxxxyy_xxxxxx[k];

                g_0_z_xxxxxyy_xxxxy[k] = -g_0_z_xxxxyy_xxxxy[k] * ab_x + g_0_z_xxxxyy_xxxxxy[k];

                g_0_z_xxxxxyy_xxxxz[k] = -g_0_z_xxxxyy_xxxxz[k] * ab_x + g_0_z_xxxxyy_xxxxxz[k];

                g_0_z_xxxxxyy_xxxyy[k] = -g_0_z_xxxxyy_xxxyy[k] * ab_x + g_0_z_xxxxyy_xxxxyy[k];

                g_0_z_xxxxxyy_xxxyz[k] = -g_0_z_xxxxyy_xxxyz[k] * ab_x + g_0_z_xxxxyy_xxxxyz[k];

                g_0_z_xxxxxyy_xxxzz[k] = -g_0_z_xxxxyy_xxxzz[k] * ab_x + g_0_z_xxxxyy_xxxxzz[k];

                g_0_z_xxxxxyy_xxyyy[k] = -g_0_z_xxxxyy_xxyyy[k] * ab_x + g_0_z_xxxxyy_xxxyyy[k];

                g_0_z_xxxxxyy_xxyyz[k] = -g_0_z_xxxxyy_xxyyz[k] * ab_x + g_0_z_xxxxyy_xxxyyz[k];

                g_0_z_xxxxxyy_xxyzz[k] = -g_0_z_xxxxyy_xxyzz[k] * ab_x + g_0_z_xxxxyy_xxxyzz[k];

                g_0_z_xxxxxyy_xxzzz[k] = -g_0_z_xxxxyy_xxzzz[k] * ab_x + g_0_z_xxxxyy_xxxzzz[k];

                g_0_z_xxxxxyy_xyyyy[k] = -g_0_z_xxxxyy_xyyyy[k] * ab_x + g_0_z_xxxxyy_xxyyyy[k];

                g_0_z_xxxxxyy_xyyyz[k] = -g_0_z_xxxxyy_xyyyz[k] * ab_x + g_0_z_xxxxyy_xxyyyz[k];

                g_0_z_xxxxxyy_xyyzz[k] = -g_0_z_xxxxyy_xyyzz[k] * ab_x + g_0_z_xxxxyy_xxyyzz[k];

                g_0_z_xxxxxyy_xyzzz[k] = -g_0_z_xxxxyy_xyzzz[k] * ab_x + g_0_z_xxxxyy_xxyzzz[k];

                g_0_z_xxxxxyy_xzzzz[k] = -g_0_z_xxxxyy_xzzzz[k] * ab_x + g_0_z_xxxxyy_xxzzzz[k];

                g_0_z_xxxxxyy_yyyyy[k] = -g_0_z_xxxxyy_yyyyy[k] * ab_x + g_0_z_xxxxyy_xyyyyy[k];

                g_0_z_xxxxxyy_yyyyz[k] = -g_0_z_xxxxyy_yyyyz[k] * ab_x + g_0_z_xxxxyy_xyyyyz[k];

                g_0_z_xxxxxyy_yyyzz[k] = -g_0_z_xxxxyy_yyyzz[k] * ab_x + g_0_z_xxxxyy_xyyyzz[k];

                g_0_z_xxxxxyy_yyzzz[k] = -g_0_z_xxxxyy_yyzzz[k] * ab_x + g_0_z_xxxxyy_xyyzzz[k];

                g_0_z_xxxxxyy_yzzzz[k] = -g_0_z_xxxxyy_yzzzz[k] * ab_x + g_0_z_xxxxyy_xyzzzz[k];

                g_0_z_xxxxxyy_zzzzz[k] = -g_0_z_xxxxyy_zzzzz[k] * ab_x + g_0_z_xxxxyy_xzzzzz[k];
            }

            /// Set up 1596-1617 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxyz_xxxxx = cbuffer.data(kh_geom_01_off + 1596 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxxxy = cbuffer.data(kh_geom_01_off + 1597 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxxxz = cbuffer.data(kh_geom_01_off + 1598 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxxyy = cbuffer.data(kh_geom_01_off + 1599 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxxyz = cbuffer.data(kh_geom_01_off + 1600 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxxzz = cbuffer.data(kh_geom_01_off + 1601 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxyyy = cbuffer.data(kh_geom_01_off + 1602 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxyyz = cbuffer.data(kh_geom_01_off + 1603 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxyzz = cbuffer.data(kh_geom_01_off + 1604 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xxzzz = cbuffer.data(kh_geom_01_off + 1605 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xyyyy = cbuffer.data(kh_geom_01_off + 1606 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xyyyz = cbuffer.data(kh_geom_01_off + 1607 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xyyzz = cbuffer.data(kh_geom_01_off + 1608 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xyzzz = cbuffer.data(kh_geom_01_off + 1609 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_xzzzz = cbuffer.data(kh_geom_01_off + 1610 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_yyyyy = cbuffer.data(kh_geom_01_off + 1611 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_yyyyz = cbuffer.data(kh_geom_01_off + 1612 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_yyyzz = cbuffer.data(kh_geom_01_off + 1613 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_yyzzz = cbuffer.data(kh_geom_01_off + 1614 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_yzzzz = cbuffer.data(kh_geom_01_off + 1615 * ccomps * dcomps);

            auto g_0_z_xxxxxyz_zzzzz = cbuffer.data(kh_geom_01_off + 1616 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxyz_xxxxx, g_0_z_xxxxxyz_xxxxy, g_0_z_xxxxxyz_xxxxz, g_0_z_xxxxxyz_xxxyy, g_0_z_xxxxxyz_xxxyz, g_0_z_xxxxxyz_xxxzz, g_0_z_xxxxxyz_xxyyy, g_0_z_xxxxxyz_xxyyz, g_0_z_xxxxxyz_xxyzz, g_0_z_xxxxxyz_xxzzz, g_0_z_xxxxxyz_xyyyy, g_0_z_xxxxxyz_xyyyz, g_0_z_xxxxxyz_xyyzz, g_0_z_xxxxxyz_xyzzz, g_0_z_xxxxxyz_xzzzz, g_0_z_xxxxxyz_yyyyy, g_0_z_xxxxxyz_yyyyz, g_0_z_xxxxxyz_yyyzz, g_0_z_xxxxxyz_yyzzz, g_0_z_xxxxxyz_yzzzz, g_0_z_xxxxxyz_zzzzz, g_0_z_xxxxyz_xxxxx, g_0_z_xxxxyz_xxxxxx, g_0_z_xxxxyz_xxxxxy, g_0_z_xxxxyz_xxxxxz, g_0_z_xxxxyz_xxxxy, g_0_z_xxxxyz_xxxxyy, g_0_z_xxxxyz_xxxxyz, g_0_z_xxxxyz_xxxxz, g_0_z_xxxxyz_xxxxzz, g_0_z_xxxxyz_xxxyy, g_0_z_xxxxyz_xxxyyy, g_0_z_xxxxyz_xxxyyz, g_0_z_xxxxyz_xxxyz, g_0_z_xxxxyz_xxxyzz, g_0_z_xxxxyz_xxxzz, g_0_z_xxxxyz_xxxzzz, g_0_z_xxxxyz_xxyyy, g_0_z_xxxxyz_xxyyyy, g_0_z_xxxxyz_xxyyyz, g_0_z_xxxxyz_xxyyz, g_0_z_xxxxyz_xxyyzz, g_0_z_xxxxyz_xxyzz, g_0_z_xxxxyz_xxyzzz, g_0_z_xxxxyz_xxzzz, g_0_z_xxxxyz_xxzzzz, g_0_z_xxxxyz_xyyyy, g_0_z_xxxxyz_xyyyyy, g_0_z_xxxxyz_xyyyyz, g_0_z_xxxxyz_xyyyz, g_0_z_xxxxyz_xyyyzz, g_0_z_xxxxyz_xyyzz, g_0_z_xxxxyz_xyyzzz, g_0_z_xxxxyz_xyzzz, g_0_z_xxxxyz_xyzzzz, g_0_z_xxxxyz_xzzzz, g_0_z_xxxxyz_xzzzzz, g_0_z_xxxxyz_yyyyy, g_0_z_xxxxyz_yyyyz, g_0_z_xxxxyz_yyyzz, g_0_z_xxxxyz_yyzzz, g_0_z_xxxxyz_yzzzz, g_0_z_xxxxyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxyz_xxxxx[k] = -g_0_z_xxxxyz_xxxxx[k] * ab_x + g_0_z_xxxxyz_xxxxxx[k];

                g_0_z_xxxxxyz_xxxxy[k] = -g_0_z_xxxxyz_xxxxy[k] * ab_x + g_0_z_xxxxyz_xxxxxy[k];

                g_0_z_xxxxxyz_xxxxz[k] = -g_0_z_xxxxyz_xxxxz[k] * ab_x + g_0_z_xxxxyz_xxxxxz[k];

                g_0_z_xxxxxyz_xxxyy[k] = -g_0_z_xxxxyz_xxxyy[k] * ab_x + g_0_z_xxxxyz_xxxxyy[k];

                g_0_z_xxxxxyz_xxxyz[k] = -g_0_z_xxxxyz_xxxyz[k] * ab_x + g_0_z_xxxxyz_xxxxyz[k];

                g_0_z_xxxxxyz_xxxzz[k] = -g_0_z_xxxxyz_xxxzz[k] * ab_x + g_0_z_xxxxyz_xxxxzz[k];

                g_0_z_xxxxxyz_xxyyy[k] = -g_0_z_xxxxyz_xxyyy[k] * ab_x + g_0_z_xxxxyz_xxxyyy[k];

                g_0_z_xxxxxyz_xxyyz[k] = -g_0_z_xxxxyz_xxyyz[k] * ab_x + g_0_z_xxxxyz_xxxyyz[k];

                g_0_z_xxxxxyz_xxyzz[k] = -g_0_z_xxxxyz_xxyzz[k] * ab_x + g_0_z_xxxxyz_xxxyzz[k];

                g_0_z_xxxxxyz_xxzzz[k] = -g_0_z_xxxxyz_xxzzz[k] * ab_x + g_0_z_xxxxyz_xxxzzz[k];

                g_0_z_xxxxxyz_xyyyy[k] = -g_0_z_xxxxyz_xyyyy[k] * ab_x + g_0_z_xxxxyz_xxyyyy[k];

                g_0_z_xxxxxyz_xyyyz[k] = -g_0_z_xxxxyz_xyyyz[k] * ab_x + g_0_z_xxxxyz_xxyyyz[k];

                g_0_z_xxxxxyz_xyyzz[k] = -g_0_z_xxxxyz_xyyzz[k] * ab_x + g_0_z_xxxxyz_xxyyzz[k];

                g_0_z_xxxxxyz_xyzzz[k] = -g_0_z_xxxxyz_xyzzz[k] * ab_x + g_0_z_xxxxyz_xxyzzz[k];

                g_0_z_xxxxxyz_xzzzz[k] = -g_0_z_xxxxyz_xzzzz[k] * ab_x + g_0_z_xxxxyz_xxzzzz[k];

                g_0_z_xxxxxyz_yyyyy[k] = -g_0_z_xxxxyz_yyyyy[k] * ab_x + g_0_z_xxxxyz_xyyyyy[k];

                g_0_z_xxxxxyz_yyyyz[k] = -g_0_z_xxxxyz_yyyyz[k] * ab_x + g_0_z_xxxxyz_xyyyyz[k];

                g_0_z_xxxxxyz_yyyzz[k] = -g_0_z_xxxxyz_yyyzz[k] * ab_x + g_0_z_xxxxyz_xyyyzz[k];

                g_0_z_xxxxxyz_yyzzz[k] = -g_0_z_xxxxyz_yyzzz[k] * ab_x + g_0_z_xxxxyz_xyyzzz[k];

                g_0_z_xxxxxyz_yzzzz[k] = -g_0_z_xxxxyz_yzzzz[k] * ab_x + g_0_z_xxxxyz_xyzzzz[k];

                g_0_z_xxxxxyz_zzzzz[k] = -g_0_z_xxxxyz_zzzzz[k] * ab_x + g_0_z_xxxxyz_xzzzzz[k];
            }

            /// Set up 1617-1638 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxxzz_xxxxx = cbuffer.data(kh_geom_01_off + 1617 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxxxy = cbuffer.data(kh_geom_01_off + 1618 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxxxz = cbuffer.data(kh_geom_01_off + 1619 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxxyy = cbuffer.data(kh_geom_01_off + 1620 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxxyz = cbuffer.data(kh_geom_01_off + 1621 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxxzz = cbuffer.data(kh_geom_01_off + 1622 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxyyy = cbuffer.data(kh_geom_01_off + 1623 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxyyz = cbuffer.data(kh_geom_01_off + 1624 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxyzz = cbuffer.data(kh_geom_01_off + 1625 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xxzzz = cbuffer.data(kh_geom_01_off + 1626 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xyyyy = cbuffer.data(kh_geom_01_off + 1627 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xyyyz = cbuffer.data(kh_geom_01_off + 1628 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xyyzz = cbuffer.data(kh_geom_01_off + 1629 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xyzzz = cbuffer.data(kh_geom_01_off + 1630 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_xzzzz = cbuffer.data(kh_geom_01_off + 1631 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_yyyyy = cbuffer.data(kh_geom_01_off + 1632 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_yyyyz = cbuffer.data(kh_geom_01_off + 1633 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_yyyzz = cbuffer.data(kh_geom_01_off + 1634 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_yyzzz = cbuffer.data(kh_geom_01_off + 1635 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_yzzzz = cbuffer.data(kh_geom_01_off + 1636 * ccomps * dcomps);

            auto g_0_z_xxxxxzz_zzzzz = cbuffer.data(kh_geom_01_off + 1637 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxxzz_xxxxx, g_0_z_xxxxxzz_xxxxy, g_0_z_xxxxxzz_xxxxz, g_0_z_xxxxxzz_xxxyy, g_0_z_xxxxxzz_xxxyz, g_0_z_xxxxxzz_xxxzz, g_0_z_xxxxxzz_xxyyy, g_0_z_xxxxxzz_xxyyz, g_0_z_xxxxxzz_xxyzz, g_0_z_xxxxxzz_xxzzz, g_0_z_xxxxxzz_xyyyy, g_0_z_xxxxxzz_xyyyz, g_0_z_xxxxxzz_xyyzz, g_0_z_xxxxxzz_xyzzz, g_0_z_xxxxxzz_xzzzz, g_0_z_xxxxxzz_yyyyy, g_0_z_xxxxxzz_yyyyz, g_0_z_xxxxxzz_yyyzz, g_0_z_xxxxxzz_yyzzz, g_0_z_xxxxxzz_yzzzz, g_0_z_xxxxxzz_zzzzz, g_0_z_xxxxzz_xxxxx, g_0_z_xxxxzz_xxxxxx, g_0_z_xxxxzz_xxxxxy, g_0_z_xxxxzz_xxxxxz, g_0_z_xxxxzz_xxxxy, g_0_z_xxxxzz_xxxxyy, g_0_z_xxxxzz_xxxxyz, g_0_z_xxxxzz_xxxxz, g_0_z_xxxxzz_xxxxzz, g_0_z_xxxxzz_xxxyy, g_0_z_xxxxzz_xxxyyy, g_0_z_xxxxzz_xxxyyz, g_0_z_xxxxzz_xxxyz, g_0_z_xxxxzz_xxxyzz, g_0_z_xxxxzz_xxxzz, g_0_z_xxxxzz_xxxzzz, g_0_z_xxxxzz_xxyyy, g_0_z_xxxxzz_xxyyyy, g_0_z_xxxxzz_xxyyyz, g_0_z_xxxxzz_xxyyz, g_0_z_xxxxzz_xxyyzz, g_0_z_xxxxzz_xxyzz, g_0_z_xxxxzz_xxyzzz, g_0_z_xxxxzz_xxzzz, g_0_z_xxxxzz_xxzzzz, g_0_z_xxxxzz_xyyyy, g_0_z_xxxxzz_xyyyyy, g_0_z_xxxxzz_xyyyyz, g_0_z_xxxxzz_xyyyz, g_0_z_xxxxzz_xyyyzz, g_0_z_xxxxzz_xyyzz, g_0_z_xxxxzz_xyyzzz, g_0_z_xxxxzz_xyzzz, g_0_z_xxxxzz_xyzzzz, g_0_z_xxxxzz_xzzzz, g_0_z_xxxxzz_xzzzzz, g_0_z_xxxxzz_yyyyy, g_0_z_xxxxzz_yyyyz, g_0_z_xxxxzz_yyyzz, g_0_z_xxxxzz_yyzzz, g_0_z_xxxxzz_yzzzz, g_0_z_xxxxzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxxzz_xxxxx[k] = -g_0_z_xxxxzz_xxxxx[k] * ab_x + g_0_z_xxxxzz_xxxxxx[k];

                g_0_z_xxxxxzz_xxxxy[k] = -g_0_z_xxxxzz_xxxxy[k] * ab_x + g_0_z_xxxxzz_xxxxxy[k];

                g_0_z_xxxxxzz_xxxxz[k] = -g_0_z_xxxxzz_xxxxz[k] * ab_x + g_0_z_xxxxzz_xxxxxz[k];

                g_0_z_xxxxxzz_xxxyy[k] = -g_0_z_xxxxzz_xxxyy[k] * ab_x + g_0_z_xxxxzz_xxxxyy[k];

                g_0_z_xxxxxzz_xxxyz[k] = -g_0_z_xxxxzz_xxxyz[k] * ab_x + g_0_z_xxxxzz_xxxxyz[k];

                g_0_z_xxxxxzz_xxxzz[k] = -g_0_z_xxxxzz_xxxzz[k] * ab_x + g_0_z_xxxxzz_xxxxzz[k];

                g_0_z_xxxxxzz_xxyyy[k] = -g_0_z_xxxxzz_xxyyy[k] * ab_x + g_0_z_xxxxzz_xxxyyy[k];

                g_0_z_xxxxxzz_xxyyz[k] = -g_0_z_xxxxzz_xxyyz[k] * ab_x + g_0_z_xxxxzz_xxxyyz[k];

                g_0_z_xxxxxzz_xxyzz[k] = -g_0_z_xxxxzz_xxyzz[k] * ab_x + g_0_z_xxxxzz_xxxyzz[k];

                g_0_z_xxxxxzz_xxzzz[k] = -g_0_z_xxxxzz_xxzzz[k] * ab_x + g_0_z_xxxxzz_xxxzzz[k];

                g_0_z_xxxxxzz_xyyyy[k] = -g_0_z_xxxxzz_xyyyy[k] * ab_x + g_0_z_xxxxzz_xxyyyy[k];

                g_0_z_xxxxxzz_xyyyz[k] = -g_0_z_xxxxzz_xyyyz[k] * ab_x + g_0_z_xxxxzz_xxyyyz[k];

                g_0_z_xxxxxzz_xyyzz[k] = -g_0_z_xxxxzz_xyyzz[k] * ab_x + g_0_z_xxxxzz_xxyyzz[k];

                g_0_z_xxxxxzz_xyzzz[k] = -g_0_z_xxxxzz_xyzzz[k] * ab_x + g_0_z_xxxxzz_xxyzzz[k];

                g_0_z_xxxxxzz_xzzzz[k] = -g_0_z_xxxxzz_xzzzz[k] * ab_x + g_0_z_xxxxzz_xxzzzz[k];

                g_0_z_xxxxxzz_yyyyy[k] = -g_0_z_xxxxzz_yyyyy[k] * ab_x + g_0_z_xxxxzz_xyyyyy[k];

                g_0_z_xxxxxzz_yyyyz[k] = -g_0_z_xxxxzz_yyyyz[k] * ab_x + g_0_z_xxxxzz_xyyyyz[k];

                g_0_z_xxxxxzz_yyyzz[k] = -g_0_z_xxxxzz_yyyzz[k] * ab_x + g_0_z_xxxxzz_xyyyzz[k];

                g_0_z_xxxxxzz_yyzzz[k] = -g_0_z_xxxxzz_yyzzz[k] * ab_x + g_0_z_xxxxzz_xyyzzz[k];

                g_0_z_xxxxxzz_yzzzz[k] = -g_0_z_xxxxzz_yzzzz[k] * ab_x + g_0_z_xxxxzz_xyzzzz[k];

                g_0_z_xxxxxzz_zzzzz[k] = -g_0_z_xxxxzz_zzzzz[k] * ab_x + g_0_z_xxxxzz_xzzzzz[k];
            }

            /// Set up 1638-1659 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1638 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1639 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1640 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1641 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1642 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1643 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1644 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1645 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1646 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1647 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1648 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1649 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1650 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1651 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1652 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1653 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1654 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1655 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1656 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1657 * ccomps * dcomps);

            auto g_0_z_xxxxyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1658 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxyyy_xxxxx, g_0_z_xxxxyyy_xxxxy, g_0_z_xxxxyyy_xxxxz, g_0_z_xxxxyyy_xxxyy, g_0_z_xxxxyyy_xxxyz, g_0_z_xxxxyyy_xxxzz, g_0_z_xxxxyyy_xxyyy, g_0_z_xxxxyyy_xxyyz, g_0_z_xxxxyyy_xxyzz, g_0_z_xxxxyyy_xxzzz, g_0_z_xxxxyyy_xyyyy, g_0_z_xxxxyyy_xyyyz, g_0_z_xxxxyyy_xyyzz, g_0_z_xxxxyyy_xyzzz, g_0_z_xxxxyyy_xzzzz, g_0_z_xxxxyyy_yyyyy, g_0_z_xxxxyyy_yyyyz, g_0_z_xxxxyyy_yyyzz, g_0_z_xxxxyyy_yyzzz, g_0_z_xxxxyyy_yzzzz, g_0_z_xxxxyyy_zzzzz, g_0_z_xxxyyy_xxxxx, g_0_z_xxxyyy_xxxxxx, g_0_z_xxxyyy_xxxxxy, g_0_z_xxxyyy_xxxxxz, g_0_z_xxxyyy_xxxxy, g_0_z_xxxyyy_xxxxyy, g_0_z_xxxyyy_xxxxyz, g_0_z_xxxyyy_xxxxz, g_0_z_xxxyyy_xxxxzz, g_0_z_xxxyyy_xxxyy, g_0_z_xxxyyy_xxxyyy, g_0_z_xxxyyy_xxxyyz, g_0_z_xxxyyy_xxxyz, g_0_z_xxxyyy_xxxyzz, g_0_z_xxxyyy_xxxzz, g_0_z_xxxyyy_xxxzzz, g_0_z_xxxyyy_xxyyy, g_0_z_xxxyyy_xxyyyy, g_0_z_xxxyyy_xxyyyz, g_0_z_xxxyyy_xxyyz, g_0_z_xxxyyy_xxyyzz, g_0_z_xxxyyy_xxyzz, g_0_z_xxxyyy_xxyzzz, g_0_z_xxxyyy_xxzzz, g_0_z_xxxyyy_xxzzzz, g_0_z_xxxyyy_xyyyy, g_0_z_xxxyyy_xyyyyy, g_0_z_xxxyyy_xyyyyz, g_0_z_xxxyyy_xyyyz, g_0_z_xxxyyy_xyyyzz, g_0_z_xxxyyy_xyyzz, g_0_z_xxxyyy_xyyzzz, g_0_z_xxxyyy_xyzzz, g_0_z_xxxyyy_xyzzzz, g_0_z_xxxyyy_xzzzz, g_0_z_xxxyyy_xzzzzz, g_0_z_xxxyyy_yyyyy, g_0_z_xxxyyy_yyyyz, g_0_z_xxxyyy_yyyzz, g_0_z_xxxyyy_yyzzz, g_0_z_xxxyyy_yzzzz, g_0_z_xxxyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxyyy_xxxxx[k] = -g_0_z_xxxyyy_xxxxx[k] * ab_x + g_0_z_xxxyyy_xxxxxx[k];

                g_0_z_xxxxyyy_xxxxy[k] = -g_0_z_xxxyyy_xxxxy[k] * ab_x + g_0_z_xxxyyy_xxxxxy[k];

                g_0_z_xxxxyyy_xxxxz[k] = -g_0_z_xxxyyy_xxxxz[k] * ab_x + g_0_z_xxxyyy_xxxxxz[k];

                g_0_z_xxxxyyy_xxxyy[k] = -g_0_z_xxxyyy_xxxyy[k] * ab_x + g_0_z_xxxyyy_xxxxyy[k];

                g_0_z_xxxxyyy_xxxyz[k] = -g_0_z_xxxyyy_xxxyz[k] * ab_x + g_0_z_xxxyyy_xxxxyz[k];

                g_0_z_xxxxyyy_xxxzz[k] = -g_0_z_xxxyyy_xxxzz[k] * ab_x + g_0_z_xxxyyy_xxxxzz[k];

                g_0_z_xxxxyyy_xxyyy[k] = -g_0_z_xxxyyy_xxyyy[k] * ab_x + g_0_z_xxxyyy_xxxyyy[k];

                g_0_z_xxxxyyy_xxyyz[k] = -g_0_z_xxxyyy_xxyyz[k] * ab_x + g_0_z_xxxyyy_xxxyyz[k];

                g_0_z_xxxxyyy_xxyzz[k] = -g_0_z_xxxyyy_xxyzz[k] * ab_x + g_0_z_xxxyyy_xxxyzz[k];

                g_0_z_xxxxyyy_xxzzz[k] = -g_0_z_xxxyyy_xxzzz[k] * ab_x + g_0_z_xxxyyy_xxxzzz[k];

                g_0_z_xxxxyyy_xyyyy[k] = -g_0_z_xxxyyy_xyyyy[k] * ab_x + g_0_z_xxxyyy_xxyyyy[k];

                g_0_z_xxxxyyy_xyyyz[k] = -g_0_z_xxxyyy_xyyyz[k] * ab_x + g_0_z_xxxyyy_xxyyyz[k];

                g_0_z_xxxxyyy_xyyzz[k] = -g_0_z_xxxyyy_xyyzz[k] * ab_x + g_0_z_xxxyyy_xxyyzz[k];

                g_0_z_xxxxyyy_xyzzz[k] = -g_0_z_xxxyyy_xyzzz[k] * ab_x + g_0_z_xxxyyy_xxyzzz[k];

                g_0_z_xxxxyyy_xzzzz[k] = -g_0_z_xxxyyy_xzzzz[k] * ab_x + g_0_z_xxxyyy_xxzzzz[k];

                g_0_z_xxxxyyy_yyyyy[k] = -g_0_z_xxxyyy_yyyyy[k] * ab_x + g_0_z_xxxyyy_xyyyyy[k];

                g_0_z_xxxxyyy_yyyyz[k] = -g_0_z_xxxyyy_yyyyz[k] * ab_x + g_0_z_xxxyyy_xyyyyz[k];

                g_0_z_xxxxyyy_yyyzz[k] = -g_0_z_xxxyyy_yyyzz[k] * ab_x + g_0_z_xxxyyy_xyyyzz[k];

                g_0_z_xxxxyyy_yyzzz[k] = -g_0_z_xxxyyy_yyzzz[k] * ab_x + g_0_z_xxxyyy_xyyzzz[k];

                g_0_z_xxxxyyy_yzzzz[k] = -g_0_z_xxxyyy_yzzzz[k] * ab_x + g_0_z_xxxyyy_xyzzzz[k];

                g_0_z_xxxxyyy_zzzzz[k] = -g_0_z_xxxyyy_zzzzz[k] * ab_x + g_0_z_xxxyyy_xzzzzz[k];
            }

            /// Set up 1659-1680 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1659 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1660 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1661 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1662 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1663 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1664 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1665 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1666 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1667 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1668 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1669 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1670 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1671 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1672 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1673 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1674 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1675 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1676 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1677 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1678 * ccomps * dcomps);

            auto g_0_z_xxxxyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1679 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxyyz_xxxxx, g_0_z_xxxxyyz_xxxxy, g_0_z_xxxxyyz_xxxxz, g_0_z_xxxxyyz_xxxyy, g_0_z_xxxxyyz_xxxyz, g_0_z_xxxxyyz_xxxzz, g_0_z_xxxxyyz_xxyyy, g_0_z_xxxxyyz_xxyyz, g_0_z_xxxxyyz_xxyzz, g_0_z_xxxxyyz_xxzzz, g_0_z_xxxxyyz_xyyyy, g_0_z_xxxxyyz_xyyyz, g_0_z_xxxxyyz_xyyzz, g_0_z_xxxxyyz_xyzzz, g_0_z_xxxxyyz_xzzzz, g_0_z_xxxxyyz_yyyyy, g_0_z_xxxxyyz_yyyyz, g_0_z_xxxxyyz_yyyzz, g_0_z_xxxxyyz_yyzzz, g_0_z_xxxxyyz_yzzzz, g_0_z_xxxxyyz_zzzzz, g_0_z_xxxyyz_xxxxx, g_0_z_xxxyyz_xxxxxx, g_0_z_xxxyyz_xxxxxy, g_0_z_xxxyyz_xxxxxz, g_0_z_xxxyyz_xxxxy, g_0_z_xxxyyz_xxxxyy, g_0_z_xxxyyz_xxxxyz, g_0_z_xxxyyz_xxxxz, g_0_z_xxxyyz_xxxxzz, g_0_z_xxxyyz_xxxyy, g_0_z_xxxyyz_xxxyyy, g_0_z_xxxyyz_xxxyyz, g_0_z_xxxyyz_xxxyz, g_0_z_xxxyyz_xxxyzz, g_0_z_xxxyyz_xxxzz, g_0_z_xxxyyz_xxxzzz, g_0_z_xxxyyz_xxyyy, g_0_z_xxxyyz_xxyyyy, g_0_z_xxxyyz_xxyyyz, g_0_z_xxxyyz_xxyyz, g_0_z_xxxyyz_xxyyzz, g_0_z_xxxyyz_xxyzz, g_0_z_xxxyyz_xxyzzz, g_0_z_xxxyyz_xxzzz, g_0_z_xxxyyz_xxzzzz, g_0_z_xxxyyz_xyyyy, g_0_z_xxxyyz_xyyyyy, g_0_z_xxxyyz_xyyyyz, g_0_z_xxxyyz_xyyyz, g_0_z_xxxyyz_xyyyzz, g_0_z_xxxyyz_xyyzz, g_0_z_xxxyyz_xyyzzz, g_0_z_xxxyyz_xyzzz, g_0_z_xxxyyz_xyzzzz, g_0_z_xxxyyz_xzzzz, g_0_z_xxxyyz_xzzzzz, g_0_z_xxxyyz_yyyyy, g_0_z_xxxyyz_yyyyz, g_0_z_xxxyyz_yyyzz, g_0_z_xxxyyz_yyzzz, g_0_z_xxxyyz_yzzzz, g_0_z_xxxyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxyyz_xxxxx[k] = -g_0_z_xxxyyz_xxxxx[k] * ab_x + g_0_z_xxxyyz_xxxxxx[k];

                g_0_z_xxxxyyz_xxxxy[k] = -g_0_z_xxxyyz_xxxxy[k] * ab_x + g_0_z_xxxyyz_xxxxxy[k];

                g_0_z_xxxxyyz_xxxxz[k] = -g_0_z_xxxyyz_xxxxz[k] * ab_x + g_0_z_xxxyyz_xxxxxz[k];

                g_0_z_xxxxyyz_xxxyy[k] = -g_0_z_xxxyyz_xxxyy[k] * ab_x + g_0_z_xxxyyz_xxxxyy[k];

                g_0_z_xxxxyyz_xxxyz[k] = -g_0_z_xxxyyz_xxxyz[k] * ab_x + g_0_z_xxxyyz_xxxxyz[k];

                g_0_z_xxxxyyz_xxxzz[k] = -g_0_z_xxxyyz_xxxzz[k] * ab_x + g_0_z_xxxyyz_xxxxzz[k];

                g_0_z_xxxxyyz_xxyyy[k] = -g_0_z_xxxyyz_xxyyy[k] * ab_x + g_0_z_xxxyyz_xxxyyy[k];

                g_0_z_xxxxyyz_xxyyz[k] = -g_0_z_xxxyyz_xxyyz[k] * ab_x + g_0_z_xxxyyz_xxxyyz[k];

                g_0_z_xxxxyyz_xxyzz[k] = -g_0_z_xxxyyz_xxyzz[k] * ab_x + g_0_z_xxxyyz_xxxyzz[k];

                g_0_z_xxxxyyz_xxzzz[k] = -g_0_z_xxxyyz_xxzzz[k] * ab_x + g_0_z_xxxyyz_xxxzzz[k];

                g_0_z_xxxxyyz_xyyyy[k] = -g_0_z_xxxyyz_xyyyy[k] * ab_x + g_0_z_xxxyyz_xxyyyy[k];

                g_0_z_xxxxyyz_xyyyz[k] = -g_0_z_xxxyyz_xyyyz[k] * ab_x + g_0_z_xxxyyz_xxyyyz[k];

                g_0_z_xxxxyyz_xyyzz[k] = -g_0_z_xxxyyz_xyyzz[k] * ab_x + g_0_z_xxxyyz_xxyyzz[k];

                g_0_z_xxxxyyz_xyzzz[k] = -g_0_z_xxxyyz_xyzzz[k] * ab_x + g_0_z_xxxyyz_xxyzzz[k];

                g_0_z_xxxxyyz_xzzzz[k] = -g_0_z_xxxyyz_xzzzz[k] * ab_x + g_0_z_xxxyyz_xxzzzz[k];

                g_0_z_xxxxyyz_yyyyy[k] = -g_0_z_xxxyyz_yyyyy[k] * ab_x + g_0_z_xxxyyz_xyyyyy[k];

                g_0_z_xxxxyyz_yyyyz[k] = -g_0_z_xxxyyz_yyyyz[k] * ab_x + g_0_z_xxxyyz_xyyyyz[k];

                g_0_z_xxxxyyz_yyyzz[k] = -g_0_z_xxxyyz_yyyzz[k] * ab_x + g_0_z_xxxyyz_xyyyzz[k];

                g_0_z_xxxxyyz_yyzzz[k] = -g_0_z_xxxyyz_yyzzz[k] * ab_x + g_0_z_xxxyyz_xyyzzz[k];

                g_0_z_xxxxyyz_yzzzz[k] = -g_0_z_xxxyyz_yzzzz[k] * ab_x + g_0_z_xxxyyz_xyzzzz[k];

                g_0_z_xxxxyyz_zzzzz[k] = -g_0_z_xxxyyz_zzzzz[k] * ab_x + g_0_z_xxxyyz_xzzzzz[k];
            }

            /// Set up 1680-1701 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1680 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1681 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1682 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1683 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1684 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1685 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1686 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1687 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1688 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1689 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1690 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1691 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1692 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1693 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1694 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1695 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1696 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1697 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1698 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1699 * ccomps * dcomps);

            auto g_0_z_xxxxyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1700 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxyzz_xxxxx, g_0_z_xxxxyzz_xxxxy, g_0_z_xxxxyzz_xxxxz, g_0_z_xxxxyzz_xxxyy, g_0_z_xxxxyzz_xxxyz, g_0_z_xxxxyzz_xxxzz, g_0_z_xxxxyzz_xxyyy, g_0_z_xxxxyzz_xxyyz, g_0_z_xxxxyzz_xxyzz, g_0_z_xxxxyzz_xxzzz, g_0_z_xxxxyzz_xyyyy, g_0_z_xxxxyzz_xyyyz, g_0_z_xxxxyzz_xyyzz, g_0_z_xxxxyzz_xyzzz, g_0_z_xxxxyzz_xzzzz, g_0_z_xxxxyzz_yyyyy, g_0_z_xxxxyzz_yyyyz, g_0_z_xxxxyzz_yyyzz, g_0_z_xxxxyzz_yyzzz, g_0_z_xxxxyzz_yzzzz, g_0_z_xxxxyzz_zzzzz, g_0_z_xxxyzz_xxxxx, g_0_z_xxxyzz_xxxxxx, g_0_z_xxxyzz_xxxxxy, g_0_z_xxxyzz_xxxxxz, g_0_z_xxxyzz_xxxxy, g_0_z_xxxyzz_xxxxyy, g_0_z_xxxyzz_xxxxyz, g_0_z_xxxyzz_xxxxz, g_0_z_xxxyzz_xxxxzz, g_0_z_xxxyzz_xxxyy, g_0_z_xxxyzz_xxxyyy, g_0_z_xxxyzz_xxxyyz, g_0_z_xxxyzz_xxxyz, g_0_z_xxxyzz_xxxyzz, g_0_z_xxxyzz_xxxzz, g_0_z_xxxyzz_xxxzzz, g_0_z_xxxyzz_xxyyy, g_0_z_xxxyzz_xxyyyy, g_0_z_xxxyzz_xxyyyz, g_0_z_xxxyzz_xxyyz, g_0_z_xxxyzz_xxyyzz, g_0_z_xxxyzz_xxyzz, g_0_z_xxxyzz_xxyzzz, g_0_z_xxxyzz_xxzzz, g_0_z_xxxyzz_xxzzzz, g_0_z_xxxyzz_xyyyy, g_0_z_xxxyzz_xyyyyy, g_0_z_xxxyzz_xyyyyz, g_0_z_xxxyzz_xyyyz, g_0_z_xxxyzz_xyyyzz, g_0_z_xxxyzz_xyyzz, g_0_z_xxxyzz_xyyzzz, g_0_z_xxxyzz_xyzzz, g_0_z_xxxyzz_xyzzzz, g_0_z_xxxyzz_xzzzz, g_0_z_xxxyzz_xzzzzz, g_0_z_xxxyzz_yyyyy, g_0_z_xxxyzz_yyyyz, g_0_z_xxxyzz_yyyzz, g_0_z_xxxyzz_yyzzz, g_0_z_xxxyzz_yzzzz, g_0_z_xxxyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxyzz_xxxxx[k] = -g_0_z_xxxyzz_xxxxx[k] * ab_x + g_0_z_xxxyzz_xxxxxx[k];

                g_0_z_xxxxyzz_xxxxy[k] = -g_0_z_xxxyzz_xxxxy[k] * ab_x + g_0_z_xxxyzz_xxxxxy[k];

                g_0_z_xxxxyzz_xxxxz[k] = -g_0_z_xxxyzz_xxxxz[k] * ab_x + g_0_z_xxxyzz_xxxxxz[k];

                g_0_z_xxxxyzz_xxxyy[k] = -g_0_z_xxxyzz_xxxyy[k] * ab_x + g_0_z_xxxyzz_xxxxyy[k];

                g_0_z_xxxxyzz_xxxyz[k] = -g_0_z_xxxyzz_xxxyz[k] * ab_x + g_0_z_xxxyzz_xxxxyz[k];

                g_0_z_xxxxyzz_xxxzz[k] = -g_0_z_xxxyzz_xxxzz[k] * ab_x + g_0_z_xxxyzz_xxxxzz[k];

                g_0_z_xxxxyzz_xxyyy[k] = -g_0_z_xxxyzz_xxyyy[k] * ab_x + g_0_z_xxxyzz_xxxyyy[k];

                g_0_z_xxxxyzz_xxyyz[k] = -g_0_z_xxxyzz_xxyyz[k] * ab_x + g_0_z_xxxyzz_xxxyyz[k];

                g_0_z_xxxxyzz_xxyzz[k] = -g_0_z_xxxyzz_xxyzz[k] * ab_x + g_0_z_xxxyzz_xxxyzz[k];

                g_0_z_xxxxyzz_xxzzz[k] = -g_0_z_xxxyzz_xxzzz[k] * ab_x + g_0_z_xxxyzz_xxxzzz[k];

                g_0_z_xxxxyzz_xyyyy[k] = -g_0_z_xxxyzz_xyyyy[k] * ab_x + g_0_z_xxxyzz_xxyyyy[k];

                g_0_z_xxxxyzz_xyyyz[k] = -g_0_z_xxxyzz_xyyyz[k] * ab_x + g_0_z_xxxyzz_xxyyyz[k];

                g_0_z_xxxxyzz_xyyzz[k] = -g_0_z_xxxyzz_xyyzz[k] * ab_x + g_0_z_xxxyzz_xxyyzz[k];

                g_0_z_xxxxyzz_xyzzz[k] = -g_0_z_xxxyzz_xyzzz[k] * ab_x + g_0_z_xxxyzz_xxyzzz[k];

                g_0_z_xxxxyzz_xzzzz[k] = -g_0_z_xxxyzz_xzzzz[k] * ab_x + g_0_z_xxxyzz_xxzzzz[k];

                g_0_z_xxxxyzz_yyyyy[k] = -g_0_z_xxxyzz_yyyyy[k] * ab_x + g_0_z_xxxyzz_xyyyyy[k];

                g_0_z_xxxxyzz_yyyyz[k] = -g_0_z_xxxyzz_yyyyz[k] * ab_x + g_0_z_xxxyzz_xyyyyz[k];

                g_0_z_xxxxyzz_yyyzz[k] = -g_0_z_xxxyzz_yyyzz[k] * ab_x + g_0_z_xxxyzz_xyyyzz[k];

                g_0_z_xxxxyzz_yyzzz[k] = -g_0_z_xxxyzz_yyzzz[k] * ab_x + g_0_z_xxxyzz_xyyzzz[k];

                g_0_z_xxxxyzz_yzzzz[k] = -g_0_z_xxxyzz_yzzzz[k] * ab_x + g_0_z_xxxyzz_xyzzzz[k];

                g_0_z_xxxxyzz_zzzzz[k] = -g_0_z_xxxyzz_zzzzz[k] * ab_x + g_0_z_xxxyzz_xzzzzz[k];
            }

            /// Set up 1701-1722 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxxzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1701 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1702 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1703 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1704 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1705 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1706 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1707 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1708 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1709 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1710 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1711 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1712 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1713 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1714 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1715 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1716 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1717 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1718 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1719 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1720 * ccomps * dcomps);

            auto g_0_z_xxxxzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1721 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxxzzz_xxxxx, g_0_z_xxxxzzz_xxxxy, g_0_z_xxxxzzz_xxxxz, g_0_z_xxxxzzz_xxxyy, g_0_z_xxxxzzz_xxxyz, g_0_z_xxxxzzz_xxxzz, g_0_z_xxxxzzz_xxyyy, g_0_z_xxxxzzz_xxyyz, g_0_z_xxxxzzz_xxyzz, g_0_z_xxxxzzz_xxzzz, g_0_z_xxxxzzz_xyyyy, g_0_z_xxxxzzz_xyyyz, g_0_z_xxxxzzz_xyyzz, g_0_z_xxxxzzz_xyzzz, g_0_z_xxxxzzz_xzzzz, g_0_z_xxxxzzz_yyyyy, g_0_z_xxxxzzz_yyyyz, g_0_z_xxxxzzz_yyyzz, g_0_z_xxxxzzz_yyzzz, g_0_z_xxxxzzz_yzzzz, g_0_z_xxxxzzz_zzzzz, g_0_z_xxxzzz_xxxxx, g_0_z_xxxzzz_xxxxxx, g_0_z_xxxzzz_xxxxxy, g_0_z_xxxzzz_xxxxxz, g_0_z_xxxzzz_xxxxy, g_0_z_xxxzzz_xxxxyy, g_0_z_xxxzzz_xxxxyz, g_0_z_xxxzzz_xxxxz, g_0_z_xxxzzz_xxxxzz, g_0_z_xxxzzz_xxxyy, g_0_z_xxxzzz_xxxyyy, g_0_z_xxxzzz_xxxyyz, g_0_z_xxxzzz_xxxyz, g_0_z_xxxzzz_xxxyzz, g_0_z_xxxzzz_xxxzz, g_0_z_xxxzzz_xxxzzz, g_0_z_xxxzzz_xxyyy, g_0_z_xxxzzz_xxyyyy, g_0_z_xxxzzz_xxyyyz, g_0_z_xxxzzz_xxyyz, g_0_z_xxxzzz_xxyyzz, g_0_z_xxxzzz_xxyzz, g_0_z_xxxzzz_xxyzzz, g_0_z_xxxzzz_xxzzz, g_0_z_xxxzzz_xxzzzz, g_0_z_xxxzzz_xyyyy, g_0_z_xxxzzz_xyyyyy, g_0_z_xxxzzz_xyyyyz, g_0_z_xxxzzz_xyyyz, g_0_z_xxxzzz_xyyyzz, g_0_z_xxxzzz_xyyzz, g_0_z_xxxzzz_xyyzzz, g_0_z_xxxzzz_xyzzz, g_0_z_xxxzzz_xyzzzz, g_0_z_xxxzzz_xzzzz, g_0_z_xxxzzz_xzzzzz, g_0_z_xxxzzz_yyyyy, g_0_z_xxxzzz_yyyyz, g_0_z_xxxzzz_yyyzz, g_0_z_xxxzzz_yyzzz, g_0_z_xxxzzz_yzzzz, g_0_z_xxxzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxxzzz_xxxxx[k] = -g_0_z_xxxzzz_xxxxx[k] * ab_x + g_0_z_xxxzzz_xxxxxx[k];

                g_0_z_xxxxzzz_xxxxy[k] = -g_0_z_xxxzzz_xxxxy[k] * ab_x + g_0_z_xxxzzz_xxxxxy[k];

                g_0_z_xxxxzzz_xxxxz[k] = -g_0_z_xxxzzz_xxxxz[k] * ab_x + g_0_z_xxxzzz_xxxxxz[k];

                g_0_z_xxxxzzz_xxxyy[k] = -g_0_z_xxxzzz_xxxyy[k] * ab_x + g_0_z_xxxzzz_xxxxyy[k];

                g_0_z_xxxxzzz_xxxyz[k] = -g_0_z_xxxzzz_xxxyz[k] * ab_x + g_0_z_xxxzzz_xxxxyz[k];

                g_0_z_xxxxzzz_xxxzz[k] = -g_0_z_xxxzzz_xxxzz[k] * ab_x + g_0_z_xxxzzz_xxxxzz[k];

                g_0_z_xxxxzzz_xxyyy[k] = -g_0_z_xxxzzz_xxyyy[k] * ab_x + g_0_z_xxxzzz_xxxyyy[k];

                g_0_z_xxxxzzz_xxyyz[k] = -g_0_z_xxxzzz_xxyyz[k] * ab_x + g_0_z_xxxzzz_xxxyyz[k];

                g_0_z_xxxxzzz_xxyzz[k] = -g_0_z_xxxzzz_xxyzz[k] * ab_x + g_0_z_xxxzzz_xxxyzz[k];

                g_0_z_xxxxzzz_xxzzz[k] = -g_0_z_xxxzzz_xxzzz[k] * ab_x + g_0_z_xxxzzz_xxxzzz[k];

                g_0_z_xxxxzzz_xyyyy[k] = -g_0_z_xxxzzz_xyyyy[k] * ab_x + g_0_z_xxxzzz_xxyyyy[k];

                g_0_z_xxxxzzz_xyyyz[k] = -g_0_z_xxxzzz_xyyyz[k] * ab_x + g_0_z_xxxzzz_xxyyyz[k];

                g_0_z_xxxxzzz_xyyzz[k] = -g_0_z_xxxzzz_xyyzz[k] * ab_x + g_0_z_xxxzzz_xxyyzz[k];

                g_0_z_xxxxzzz_xyzzz[k] = -g_0_z_xxxzzz_xyzzz[k] * ab_x + g_0_z_xxxzzz_xxyzzz[k];

                g_0_z_xxxxzzz_xzzzz[k] = -g_0_z_xxxzzz_xzzzz[k] * ab_x + g_0_z_xxxzzz_xxzzzz[k];

                g_0_z_xxxxzzz_yyyyy[k] = -g_0_z_xxxzzz_yyyyy[k] * ab_x + g_0_z_xxxzzz_xyyyyy[k];

                g_0_z_xxxxzzz_yyyyz[k] = -g_0_z_xxxzzz_yyyyz[k] * ab_x + g_0_z_xxxzzz_xyyyyz[k];

                g_0_z_xxxxzzz_yyyzz[k] = -g_0_z_xxxzzz_yyyzz[k] * ab_x + g_0_z_xxxzzz_xyyyzz[k];

                g_0_z_xxxxzzz_yyzzz[k] = -g_0_z_xxxzzz_yyzzz[k] * ab_x + g_0_z_xxxzzz_xyyzzz[k];

                g_0_z_xxxxzzz_yzzzz[k] = -g_0_z_xxxzzz_yzzzz[k] * ab_x + g_0_z_xxxzzz_xyzzzz[k];

                g_0_z_xxxxzzz_zzzzz[k] = -g_0_z_xxxzzz_zzzzz[k] * ab_x + g_0_z_xxxzzz_xzzzzz[k];
            }

            /// Set up 1722-1743 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1722 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1723 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1724 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1725 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1726 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1727 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1728 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1729 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1730 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1731 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1732 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1733 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1734 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1735 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1736 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1737 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1738 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1739 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1740 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1741 * ccomps * dcomps);

            auto g_0_z_xxxyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1742 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxyyyy_xxxxx, g_0_z_xxxyyyy_xxxxy, g_0_z_xxxyyyy_xxxxz, g_0_z_xxxyyyy_xxxyy, g_0_z_xxxyyyy_xxxyz, g_0_z_xxxyyyy_xxxzz, g_0_z_xxxyyyy_xxyyy, g_0_z_xxxyyyy_xxyyz, g_0_z_xxxyyyy_xxyzz, g_0_z_xxxyyyy_xxzzz, g_0_z_xxxyyyy_xyyyy, g_0_z_xxxyyyy_xyyyz, g_0_z_xxxyyyy_xyyzz, g_0_z_xxxyyyy_xyzzz, g_0_z_xxxyyyy_xzzzz, g_0_z_xxxyyyy_yyyyy, g_0_z_xxxyyyy_yyyyz, g_0_z_xxxyyyy_yyyzz, g_0_z_xxxyyyy_yyzzz, g_0_z_xxxyyyy_yzzzz, g_0_z_xxxyyyy_zzzzz, g_0_z_xxyyyy_xxxxx, g_0_z_xxyyyy_xxxxxx, g_0_z_xxyyyy_xxxxxy, g_0_z_xxyyyy_xxxxxz, g_0_z_xxyyyy_xxxxy, g_0_z_xxyyyy_xxxxyy, g_0_z_xxyyyy_xxxxyz, g_0_z_xxyyyy_xxxxz, g_0_z_xxyyyy_xxxxzz, g_0_z_xxyyyy_xxxyy, g_0_z_xxyyyy_xxxyyy, g_0_z_xxyyyy_xxxyyz, g_0_z_xxyyyy_xxxyz, g_0_z_xxyyyy_xxxyzz, g_0_z_xxyyyy_xxxzz, g_0_z_xxyyyy_xxxzzz, g_0_z_xxyyyy_xxyyy, g_0_z_xxyyyy_xxyyyy, g_0_z_xxyyyy_xxyyyz, g_0_z_xxyyyy_xxyyz, g_0_z_xxyyyy_xxyyzz, g_0_z_xxyyyy_xxyzz, g_0_z_xxyyyy_xxyzzz, g_0_z_xxyyyy_xxzzz, g_0_z_xxyyyy_xxzzzz, g_0_z_xxyyyy_xyyyy, g_0_z_xxyyyy_xyyyyy, g_0_z_xxyyyy_xyyyyz, g_0_z_xxyyyy_xyyyz, g_0_z_xxyyyy_xyyyzz, g_0_z_xxyyyy_xyyzz, g_0_z_xxyyyy_xyyzzz, g_0_z_xxyyyy_xyzzz, g_0_z_xxyyyy_xyzzzz, g_0_z_xxyyyy_xzzzz, g_0_z_xxyyyy_xzzzzz, g_0_z_xxyyyy_yyyyy, g_0_z_xxyyyy_yyyyz, g_0_z_xxyyyy_yyyzz, g_0_z_xxyyyy_yyzzz, g_0_z_xxyyyy_yzzzz, g_0_z_xxyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxyyyy_xxxxx[k] = -g_0_z_xxyyyy_xxxxx[k] * ab_x + g_0_z_xxyyyy_xxxxxx[k];

                g_0_z_xxxyyyy_xxxxy[k] = -g_0_z_xxyyyy_xxxxy[k] * ab_x + g_0_z_xxyyyy_xxxxxy[k];

                g_0_z_xxxyyyy_xxxxz[k] = -g_0_z_xxyyyy_xxxxz[k] * ab_x + g_0_z_xxyyyy_xxxxxz[k];

                g_0_z_xxxyyyy_xxxyy[k] = -g_0_z_xxyyyy_xxxyy[k] * ab_x + g_0_z_xxyyyy_xxxxyy[k];

                g_0_z_xxxyyyy_xxxyz[k] = -g_0_z_xxyyyy_xxxyz[k] * ab_x + g_0_z_xxyyyy_xxxxyz[k];

                g_0_z_xxxyyyy_xxxzz[k] = -g_0_z_xxyyyy_xxxzz[k] * ab_x + g_0_z_xxyyyy_xxxxzz[k];

                g_0_z_xxxyyyy_xxyyy[k] = -g_0_z_xxyyyy_xxyyy[k] * ab_x + g_0_z_xxyyyy_xxxyyy[k];

                g_0_z_xxxyyyy_xxyyz[k] = -g_0_z_xxyyyy_xxyyz[k] * ab_x + g_0_z_xxyyyy_xxxyyz[k];

                g_0_z_xxxyyyy_xxyzz[k] = -g_0_z_xxyyyy_xxyzz[k] * ab_x + g_0_z_xxyyyy_xxxyzz[k];

                g_0_z_xxxyyyy_xxzzz[k] = -g_0_z_xxyyyy_xxzzz[k] * ab_x + g_0_z_xxyyyy_xxxzzz[k];

                g_0_z_xxxyyyy_xyyyy[k] = -g_0_z_xxyyyy_xyyyy[k] * ab_x + g_0_z_xxyyyy_xxyyyy[k];

                g_0_z_xxxyyyy_xyyyz[k] = -g_0_z_xxyyyy_xyyyz[k] * ab_x + g_0_z_xxyyyy_xxyyyz[k];

                g_0_z_xxxyyyy_xyyzz[k] = -g_0_z_xxyyyy_xyyzz[k] * ab_x + g_0_z_xxyyyy_xxyyzz[k];

                g_0_z_xxxyyyy_xyzzz[k] = -g_0_z_xxyyyy_xyzzz[k] * ab_x + g_0_z_xxyyyy_xxyzzz[k];

                g_0_z_xxxyyyy_xzzzz[k] = -g_0_z_xxyyyy_xzzzz[k] * ab_x + g_0_z_xxyyyy_xxzzzz[k];

                g_0_z_xxxyyyy_yyyyy[k] = -g_0_z_xxyyyy_yyyyy[k] * ab_x + g_0_z_xxyyyy_xyyyyy[k];

                g_0_z_xxxyyyy_yyyyz[k] = -g_0_z_xxyyyy_yyyyz[k] * ab_x + g_0_z_xxyyyy_xyyyyz[k];

                g_0_z_xxxyyyy_yyyzz[k] = -g_0_z_xxyyyy_yyyzz[k] * ab_x + g_0_z_xxyyyy_xyyyzz[k];

                g_0_z_xxxyyyy_yyzzz[k] = -g_0_z_xxyyyy_yyzzz[k] * ab_x + g_0_z_xxyyyy_xyyzzz[k];

                g_0_z_xxxyyyy_yzzzz[k] = -g_0_z_xxyyyy_yzzzz[k] * ab_x + g_0_z_xxyyyy_xyzzzz[k];

                g_0_z_xxxyyyy_zzzzz[k] = -g_0_z_xxyyyy_zzzzz[k] * ab_x + g_0_z_xxyyyy_xzzzzz[k];
            }

            /// Set up 1743-1764 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1743 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1744 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1745 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1746 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1747 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1748 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1749 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1750 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1751 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1752 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1753 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1754 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1755 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1756 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1757 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1758 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1759 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1760 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1761 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1762 * ccomps * dcomps);

            auto g_0_z_xxxyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1763 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxyyyz_xxxxx, g_0_z_xxxyyyz_xxxxy, g_0_z_xxxyyyz_xxxxz, g_0_z_xxxyyyz_xxxyy, g_0_z_xxxyyyz_xxxyz, g_0_z_xxxyyyz_xxxzz, g_0_z_xxxyyyz_xxyyy, g_0_z_xxxyyyz_xxyyz, g_0_z_xxxyyyz_xxyzz, g_0_z_xxxyyyz_xxzzz, g_0_z_xxxyyyz_xyyyy, g_0_z_xxxyyyz_xyyyz, g_0_z_xxxyyyz_xyyzz, g_0_z_xxxyyyz_xyzzz, g_0_z_xxxyyyz_xzzzz, g_0_z_xxxyyyz_yyyyy, g_0_z_xxxyyyz_yyyyz, g_0_z_xxxyyyz_yyyzz, g_0_z_xxxyyyz_yyzzz, g_0_z_xxxyyyz_yzzzz, g_0_z_xxxyyyz_zzzzz, g_0_z_xxyyyz_xxxxx, g_0_z_xxyyyz_xxxxxx, g_0_z_xxyyyz_xxxxxy, g_0_z_xxyyyz_xxxxxz, g_0_z_xxyyyz_xxxxy, g_0_z_xxyyyz_xxxxyy, g_0_z_xxyyyz_xxxxyz, g_0_z_xxyyyz_xxxxz, g_0_z_xxyyyz_xxxxzz, g_0_z_xxyyyz_xxxyy, g_0_z_xxyyyz_xxxyyy, g_0_z_xxyyyz_xxxyyz, g_0_z_xxyyyz_xxxyz, g_0_z_xxyyyz_xxxyzz, g_0_z_xxyyyz_xxxzz, g_0_z_xxyyyz_xxxzzz, g_0_z_xxyyyz_xxyyy, g_0_z_xxyyyz_xxyyyy, g_0_z_xxyyyz_xxyyyz, g_0_z_xxyyyz_xxyyz, g_0_z_xxyyyz_xxyyzz, g_0_z_xxyyyz_xxyzz, g_0_z_xxyyyz_xxyzzz, g_0_z_xxyyyz_xxzzz, g_0_z_xxyyyz_xxzzzz, g_0_z_xxyyyz_xyyyy, g_0_z_xxyyyz_xyyyyy, g_0_z_xxyyyz_xyyyyz, g_0_z_xxyyyz_xyyyz, g_0_z_xxyyyz_xyyyzz, g_0_z_xxyyyz_xyyzz, g_0_z_xxyyyz_xyyzzz, g_0_z_xxyyyz_xyzzz, g_0_z_xxyyyz_xyzzzz, g_0_z_xxyyyz_xzzzz, g_0_z_xxyyyz_xzzzzz, g_0_z_xxyyyz_yyyyy, g_0_z_xxyyyz_yyyyz, g_0_z_xxyyyz_yyyzz, g_0_z_xxyyyz_yyzzz, g_0_z_xxyyyz_yzzzz, g_0_z_xxyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxyyyz_xxxxx[k] = -g_0_z_xxyyyz_xxxxx[k] * ab_x + g_0_z_xxyyyz_xxxxxx[k];

                g_0_z_xxxyyyz_xxxxy[k] = -g_0_z_xxyyyz_xxxxy[k] * ab_x + g_0_z_xxyyyz_xxxxxy[k];

                g_0_z_xxxyyyz_xxxxz[k] = -g_0_z_xxyyyz_xxxxz[k] * ab_x + g_0_z_xxyyyz_xxxxxz[k];

                g_0_z_xxxyyyz_xxxyy[k] = -g_0_z_xxyyyz_xxxyy[k] * ab_x + g_0_z_xxyyyz_xxxxyy[k];

                g_0_z_xxxyyyz_xxxyz[k] = -g_0_z_xxyyyz_xxxyz[k] * ab_x + g_0_z_xxyyyz_xxxxyz[k];

                g_0_z_xxxyyyz_xxxzz[k] = -g_0_z_xxyyyz_xxxzz[k] * ab_x + g_0_z_xxyyyz_xxxxzz[k];

                g_0_z_xxxyyyz_xxyyy[k] = -g_0_z_xxyyyz_xxyyy[k] * ab_x + g_0_z_xxyyyz_xxxyyy[k];

                g_0_z_xxxyyyz_xxyyz[k] = -g_0_z_xxyyyz_xxyyz[k] * ab_x + g_0_z_xxyyyz_xxxyyz[k];

                g_0_z_xxxyyyz_xxyzz[k] = -g_0_z_xxyyyz_xxyzz[k] * ab_x + g_0_z_xxyyyz_xxxyzz[k];

                g_0_z_xxxyyyz_xxzzz[k] = -g_0_z_xxyyyz_xxzzz[k] * ab_x + g_0_z_xxyyyz_xxxzzz[k];

                g_0_z_xxxyyyz_xyyyy[k] = -g_0_z_xxyyyz_xyyyy[k] * ab_x + g_0_z_xxyyyz_xxyyyy[k];

                g_0_z_xxxyyyz_xyyyz[k] = -g_0_z_xxyyyz_xyyyz[k] * ab_x + g_0_z_xxyyyz_xxyyyz[k];

                g_0_z_xxxyyyz_xyyzz[k] = -g_0_z_xxyyyz_xyyzz[k] * ab_x + g_0_z_xxyyyz_xxyyzz[k];

                g_0_z_xxxyyyz_xyzzz[k] = -g_0_z_xxyyyz_xyzzz[k] * ab_x + g_0_z_xxyyyz_xxyzzz[k];

                g_0_z_xxxyyyz_xzzzz[k] = -g_0_z_xxyyyz_xzzzz[k] * ab_x + g_0_z_xxyyyz_xxzzzz[k];

                g_0_z_xxxyyyz_yyyyy[k] = -g_0_z_xxyyyz_yyyyy[k] * ab_x + g_0_z_xxyyyz_xyyyyy[k];

                g_0_z_xxxyyyz_yyyyz[k] = -g_0_z_xxyyyz_yyyyz[k] * ab_x + g_0_z_xxyyyz_xyyyyz[k];

                g_0_z_xxxyyyz_yyyzz[k] = -g_0_z_xxyyyz_yyyzz[k] * ab_x + g_0_z_xxyyyz_xyyyzz[k];

                g_0_z_xxxyyyz_yyzzz[k] = -g_0_z_xxyyyz_yyzzz[k] * ab_x + g_0_z_xxyyyz_xyyzzz[k];

                g_0_z_xxxyyyz_yzzzz[k] = -g_0_z_xxyyyz_yzzzz[k] * ab_x + g_0_z_xxyyyz_xyzzzz[k];

                g_0_z_xxxyyyz_zzzzz[k] = -g_0_z_xxyyyz_zzzzz[k] * ab_x + g_0_z_xxyyyz_xzzzzz[k];
            }

            /// Set up 1764-1785 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1764 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1765 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1766 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1767 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1768 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1769 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1770 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1771 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1772 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1773 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1774 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1775 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1776 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1777 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1778 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1779 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1780 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1781 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1782 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1783 * ccomps * dcomps);

            auto g_0_z_xxxyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1784 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxyyzz_xxxxx, g_0_z_xxxyyzz_xxxxy, g_0_z_xxxyyzz_xxxxz, g_0_z_xxxyyzz_xxxyy, g_0_z_xxxyyzz_xxxyz, g_0_z_xxxyyzz_xxxzz, g_0_z_xxxyyzz_xxyyy, g_0_z_xxxyyzz_xxyyz, g_0_z_xxxyyzz_xxyzz, g_0_z_xxxyyzz_xxzzz, g_0_z_xxxyyzz_xyyyy, g_0_z_xxxyyzz_xyyyz, g_0_z_xxxyyzz_xyyzz, g_0_z_xxxyyzz_xyzzz, g_0_z_xxxyyzz_xzzzz, g_0_z_xxxyyzz_yyyyy, g_0_z_xxxyyzz_yyyyz, g_0_z_xxxyyzz_yyyzz, g_0_z_xxxyyzz_yyzzz, g_0_z_xxxyyzz_yzzzz, g_0_z_xxxyyzz_zzzzz, g_0_z_xxyyzz_xxxxx, g_0_z_xxyyzz_xxxxxx, g_0_z_xxyyzz_xxxxxy, g_0_z_xxyyzz_xxxxxz, g_0_z_xxyyzz_xxxxy, g_0_z_xxyyzz_xxxxyy, g_0_z_xxyyzz_xxxxyz, g_0_z_xxyyzz_xxxxz, g_0_z_xxyyzz_xxxxzz, g_0_z_xxyyzz_xxxyy, g_0_z_xxyyzz_xxxyyy, g_0_z_xxyyzz_xxxyyz, g_0_z_xxyyzz_xxxyz, g_0_z_xxyyzz_xxxyzz, g_0_z_xxyyzz_xxxzz, g_0_z_xxyyzz_xxxzzz, g_0_z_xxyyzz_xxyyy, g_0_z_xxyyzz_xxyyyy, g_0_z_xxyyzz_xxyyyz, g_0_z_xxyyzz_xxyyz, g_0_z_xxyyzz_xxyyzz, g_0_z_xxyyzz_xxyzz, g_0_z_xxyyzz_xxyzzz, g_0_z_xxyyzz_xxzzz, g_0_z_xxyyzz_xxzzzz, g_0_z_xxyyzz_xyyyy, g_0_z_xxyyzz_xyyyyy, g_0_z_xxyyzz_xyyyyz, g_0_z_xxyyzz_xyyyz, g_0_z_xxyyzz_xyyyzz, g_0_z_xxyyzz_xyyzz, g_0_z_xxyyzz_xyyzzz, g_0_z_xxyyzz_xyzzz, g_0_z_xxyyzz_xyzzzz, g_0_z_xxyyzz_xzzzz, g_0_z_xxyyzz_xzzzzz, g_0_z_xxyyzz_yyyyy, g_0_z_xxyyzz_yyyyz, g_0_z_xxyyzz_yyyzz, g_0_z_xxyyzz_yyzzz, g_0_z_xxyyzz_yzzzz, g_0_z_xxyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxyyzz_xxxxx[k] = -g_0_z_xxyyzz_xxxxx[k] * ab_x + g_0_z_xxyyzz_xxxxxx[k];

                g_0_z_xxxyyzz_xxxxy[k] = -g_0_z_xxyyzz_xxxxy[k] * ab_x + g_0_z_xxyyzz_xxxxxy[k];

                g_0_z_xxxyyzz_xxxxz[k] = -g_0_z_xxyyzz_xxxxz[k] * ab_x + g_0_z_xxyyzz_xxxxxz[k];

                g_0_z_xxxyyzz_xxxyy[k] = -g_0_z_xxyyzz_xxxyy[k] * ab_x + g_0_z_xxyyzz_xxxxyy[k];

                g_0_z_xxxyyzz_xxxyz[k] = -g_0_z_xxyyzz_xxxyz[k] * ab_x + g_0_z_xxyyzz_xxxxyz[k];

                g_0_z_xxxyyzz_xxxzz[k] = -g_0_z_xxyyzz_xxxzz[k] * ab_x + g_0_z_xxyyzz_xxxxzz[k];

                g_0_z_xxxyyzz_xxyyy[k] = -g_0_z_xxyyzz_xxyyy[k] * ab_x + g_0_z_xxyyzz_xxxyyy[k];

                g_0_z_xxxyyzz_xxyyz[k] = -g_0_z_xxyyzz_xxyyz[k] * ab_x + g_0_z_xxyyzz_xxxyyz[k];

                g_0_z_xxxyyzz_xxyzz[k] = -g_0_z_xxyyzz_xxyzz[k] * ab_x + g_0_z_xxyyzz_xxxyzz[k];

                g_0_z_xxxyyzz_xxzzz[k] = -g_0_z_xxyyzz_xxzzz[k] * ab_x + g_0_z_xxyyzz_xxxzzz[k];

                g_0_z_xxxyyzz_xyyyy[k] = -g_0_z_xxyyzz_xyyyy[k] * ab_x + g_0_z_xxyyzz_xxyyyy[k];

                g_0_z_xxxyyzz_xyyyz[k] = -g_0_z_xxyyzz_xyyyz[k] * ab_x + g_0_z_xxyyzz_xxyyyz[k];

                g_0_z_xxxyyzz_xyyzz[k] = -g_0_z_xxyyzz_xyyzz[k] * ab_x + g_0_z_xxyyzz_xxyyzz[k];

                g_0_z_xxxyyzz_xyzzz[k] = -g_0_z_xxyyzz_xyzzz[k] * ab_x + g_0_z_xxyyzz_xxyzzz[k];

                g_0_z_xxxyyzz_xzzzz[k] = -g_0_z_xxyyzz_xzzzz[k] * ab_x + g_0_z_xxyyzz_xxzzzz[k];

                g_0_z_xxxyyzz_yyyyy[k] = -g_0_z_xxyyzz_yyyyy[k] * ab_x + g_0_z_xxyyzz_xyyyyy[k];

                g_0_z_xxxyyzz_yyyyz[k] = -g_0_z_xxyyzz_yyyyz[k] * ab_x + g_0_z_xxyyzz_xyyyyz[k];

                g_0_z_xxxyyzz_yyyzz[k] = -g_0_z_xxyyzz_yyyzz[k] * ab_x + g_0_z_xxyyzz_xyyyzz[k];

                g_0_z_xxxyyzz_yyzzz[k] = -g_0_z_xxyyzz_yyzzz[k] * ab_x + g_0_z_xxyyzz_xyyzzz[k];

                g_0_z_xxxyyzz_yzzzz[k] = -g_0_z_xxyyzz_yzzzz[k] * ab_x + g_0_z_xxyyzz_xyzzzz[k];

                g_0_z_xxxyyzz_zzzzz[k] = -g_0_z_xxyyzz_zzzzz[k] * ab_x + g_0_z_xxyyzz_xzzzzz[k];
            }

            /// Set up 1785-1806 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1785 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1786 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1787 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1788 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1789 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1790 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1791 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1792 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1793 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1794 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1795 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1796 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1797 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1798 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1799 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1800 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1801 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1802 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1803 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1804 * ccomps * dcomps);

            auto g_0_z_xxxyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1805 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxyzzz_xxxxx, g_0_z_xxxyzzz_xxxxy, g_0_z_xxxyzzz_xxxxz, g_0_z_xxxyzzz_xxxyy, g_0_z_xxxyzzz_xxxyz, g_0_z_xxxyzzz_xxxzz, g_0_z_xxxyzzz_xxyyy, g_0_z_xxxyzzz_xxyyz, g_0_z_xxxyzzz_xxyzz, g_0_z_xxxyzzz_xxzzz, g_0_z_xxxyzzz_xyyyy, g_0_z_xxxyzzz_xyyyz, g_0_z_xxxyzzz_xyyzz, g_0_z_xxxyzzz_xyzzz, g_0_z_xxxyzzz_xzzzz, g_0_z_xxxyzzz_yyyyy, g_0_z_xxxyzzz_yyyyz, g_0_z_xxxyzzz_yyyzz, g_0_z_xxxyzzz_yyzzz, g_0_z_xxxyzzz_yzzzz, g_0_z_xxxyzzz_zzzzz, g_0_z_xxyzzz_xxxxx, g_0_z_xxyzzz_xxxxxx, g_0_z_xxyzzz_xxxxxy, g_0_z_xxyzzz_xxxxxz, g_0_z_xxyzzz_xxxxy, g_0_z_xxyzzz_xxxxyy, g_0_z_xxyzzz_xxxxyz, g_0_z_xxyzzz_xxxxz, g_0_z_xxyzzz_xxxxzz, g_0_z_xxyzzz_xxxyy, g_0_z_xxyzzz_xxxyyy, g_0_z_xxyzzz_xxxyyz, g_0_z_xxyzzz_xxxyz, g_0_z_xxyzzz_xxxyzz, g_0_z_xxyzzz_xxxzz, g_0_z_xxyzzz_xxxzzz, g_0_z_xxyzzz_xxyyy, g_0_z_xxyzzz_xxyyyy, g_0_z_xxyzzz_xxyyyz, g_0_z_xxyzzz_xxyyz, g_0_z_xxyzzz_xxyyzz, g_0_z_xxyzzz_xxyzz, g_0_z_xxyzzz_xxyzzz, g_0_z_xxyzzz_xxzzz, g_0_z_xxyzzz_xxzzzz, g_0_z_xxyzzz_xyyyy, g_0_z_xxyzzz_xyyyyy, g_0_z_xxyzzz_xyyyyz, g_0_z_xxyzzz_xyyyz, g_0_z_xxyzzz_xyyyzz, g_0_z_xxyzzz_xyyzz, g_0_z_xxyzzz_xyyzzz, g_0_z_xxyzzz_xyzzz, g_0_z_xxyzzz_xyzzzz, g_0_z_xxyzzz_xzzzz, g_0_z_xxyzzz_xzzzzz, g_0_z_xxyzzz_yyyyy, g_0_z_xxyzzz_yyyyz, g_0_z_xxyzzz_yyyzz, g_0_z_xxyzzz_yyzzz, g_0_z_xxyzzz_yzzzz, g_0_z_xxyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxyzzz_xxxxx[k] = -g_0_z_xxyzzz_xxxxx[k] * ab_x + g_0_z_xxyzzz_xxxxxx[k];

                g_0_z_xxxyzzz_xxxxy[k] = -g_0_z_xxyzzz_xxxxy[k] * ab_x + g_0_z_xxyzzz_xxxxxy[k];

                g_0_z_xxxyzzz_xxxxz[k] = -g_0_z_xxyzzz_xxxxz[k] * ab_x + g_0_z_xxyzzz_xxxxxz[k];

                g_0_z_xxxyzzz_xxxyy[k] = -g_0_z_xxyzzz_xxxyy[k] * ab_x + g_0_z_xxyzzz_xxxxyy[k];

                g_0_z_xxxyzzz_xxxyz[k] = -g_0_z_xxyzzz_xxxyz[k] * ab_x + g_0_z_xxyzzz_xxxxyz[k];

                g_0_z_xxxyzzz_xxxzz[k] = -g_0_z_xxyzzz_xxxzz[k] * ab_x + g_0_z_xxyzzz_xxxxzz[k];

                g_0_z_xxxyzzz_xxyyy[k] = -g_0_z_xxyzzz_xxyyy[k] * ab_x + g_0_z_xxyzzz_xxxyyy[k];

                g_0_z_xxxyzzz_xxyyz[k] = -g_0_z_xxyzzz_xxyyz[k] * ab_x + g_0_z_xxyzzz_xxxyyz[k];

                g_0_z_xxxyzzz_xxyzz[k] = -g_0_z_xxyzzz_xxyzz[k] * ab_x + g_0_z_xxyzzz_xxxyzz[k];

                g_0_z_xxxyzzz_xxzzz[k] = -g_0_z_xxyzzz_xxzzz[k] * ab_x + g_0_z_xxyzzz_xxxzzz[k];

                g_0_z_xxxyzzz_xyyyy[k] = -g_0_z_xxyzzz_xyyyy[k] * ab_x + g_0_z_xxyzzz_xxyyyy[k];

                g_0_z_xxxyzzz_xyyyz[k] = -g_0_z_xxyzzz_xyyyz[k] * ab_x + g_0_z_xxyzzz_xxyyyz[k];

                g_0_z_xxxyzzz_xyyzz[k] = -g_0_z_xxyzzz_xyyzz[k] * ab_x + g_0_z_xxyzzz_xxyyzz[k];

                g_0_z_xxxyzzz_xyzzz[k] = -g_0_z_xxyzzz_xyzzz[k] * ab_x + g_0_z_xxyzzz_xxyzzz[k];

                g_0_z_xxxyzzz_xzzzz[k] = -g_0_z_xxyzzz_xzzzz[k] * ab_x + g_0_z_xxyzzz_xxzzzz[k];

                g_0_z_xxxyzzz_yyyyy[k] = -g_0_z_xxyzzz_yyyyy[k] * ab_x + g_0_z_xxyzzz_xyyyyy[k];

                g_0_z_xxxyzzz_yyyyz[k] = -g_0_z_xxyzzz_yyyyz[k] * ab_x + g_0_z_xxyzzz_xyyyyz[k];

                g_0_z_xxxyzzz_yyyzz[k] = -g_0_z_xxyzzz_yyyzz[k] * ab_x + g_0_z_xxyzzz_xyyyzz[k];

                g_0_z_xxxyzzz_yyzzz[k] = -g_0_z_xxyzzz_yyzzz[k] * ab_x + g_0_z_xxyzzz_xyyzzz[k];

                g_0_z_xxxyzzz_yzzzz[k] = -g_0_z_xxyzzz_yzzzz[k] * ab_x + g_0_z_xxyzzz_xyzzzz[k];

                g_0_z_xxxyzzz_zzzzz[k] = -g_0_z_xxyzzz_zzzzz[k] * ab_x + g_0_z_xxyzzz_xzzzzz[k];
            }

            /// Set up 1806-1827 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxxzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1806 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1807 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1808 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1809 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1810 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1811 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1812 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1813 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1814 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1815 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1816 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1817 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1818 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1819 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1820 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1821 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1822 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1823 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1824 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1825 * ccomps * dcomps);

            auto g_0_z_xxxzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1826 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxxzzzz_xxxxx, g_0_z_xxxzzzz_xxxxy, g_0_z_xxxzzzz_xxxxz, g_0_z_xxxzzzz_xxxyy, g_0_z_xxxzzzz_xxxyz, g_0_z_xxxzzzz_xxxzz, g_0_z_xxxzzzz_xxyyy, g_0_z_xxxzzzz_xxyyz, g_0_z_xxxzzzz_xxyzz, g_0_z_xxxzzzz_xxzzz, g_0_z_xxxzzzz_xyyyy, g_0_z_xxxzzzz_xyyyz, g_0_z_xxxzzzz_xyyzz, g_0_z_xxxzzzz_xyzzz, g_0_z_xxxzzzz_xzzzz, g_0_z_xxxzzzz_yyyyy, g_0_z_xxxzzzz_yyyyz, g_0_z_xxxzzzz_yyyzz, g_0_z_xxxzzzz_yyzzz, g_0_z_xxxzzzz_yzzzz, g_0_z_xxxzzzz_zzzzz, g_0_z_xxzzzz_xxxxx, g_0_z_xxzzzz_xxxxxx, g_0_z_xxzzzz_xxxxxy, g_0_z_xxzzzz_xxxxxz, g_0_z_xxzzzz_xxxxy, g_0_z_xxzzzz_xxxxyy, g_0_z_xxzzzz_xxxxyz, g_0_z_xxzzzz_xxxxz, g_0_z_xxzzzz_xxxxzz, g_0_z_xxzzzz_xxxyy, g_0_z_xxzzzz_xxxyyy, g_0_z_xxzzzz_xxxyyz, g_0_z_xxzzzz_xxxyz, g_0_z_xxzzzz_xxxyzz, g_0_z_xxzzzz_xxxzz, g_0_z_xxzzzz_xxxzzz, g_0_z_xxzzzz_xxyyy, g_0_z_xxzzzz_xxyyyy, g_0_z_xxzzzz_xxyyyz, g_0_z_xxzzzz_xxyyz, g_0_z_xxzzzz_xxyyzz, g_0_z_xxzzzz_xxyzz, g_0_z_xxzzzz_xxyzzz, g_0_z_xxzzzz_xxzzz, g_0_z_xxzzzz_xxzzzz, g_0_z_xxzzzz_xyyyy, g_0_z_xxzzzz_xyyyyy, g_0_z_xxzzzz_xyyyyz, g_0_z_xxzzzz_xyyyz, g_0_z_xxzzzz_xyyyzz, g_0_z_xxzzzz_xyyzz, g_0_z_xxzzzz_xyyzzz, g_0_z_xxzzzz_xyzzz, g_0_z_xxzzzz_xyzzzz, g_0_z_xxzzzz_xzzzz, g_0_z_xxzzzz_xzzzzz, g_0_z_xxzzzz_yyyyy, g_0_z_xxzzzz_yyyyz, g_0_z_xxzzzz_yyyzz, g_0_z_xxzzzz_yyzzz, g_0_z_xxzzzz_yzzzz, g_0_z_xxzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxxzzzz_xxxxx[k] = -g_0_z_xxzzzz_xxxxx[k] * ab_x + g_0_z_xxzzzz_xxxxxx[k];

                g_0_z_xxxzzzz_xxxxy[k] = -g_0_z_xxzzzz_xxxxy[k] * ab_x + g_0_z_xxzzzz_xxxxxy[k];

                g_0_z_xxxzzzz_xxxxz[k] = -g_0_z_xxzzzz_xxxxz[k] * ab_x + g_0_z_xxzzzz_xxxxxz[k];

                g_0_z_xxxzzzz_xxxyy[k] = -g_0_z_xxzzzz_xxxyy[k] * ab_x + g_0_z_xxzzzz_xxxxyy[k];

                g_0_z_xxxzzzz_xxxyz[k] = -g_0_z_xxzzzz_xxxyz[k] * ab_x + g_0_z_xxzzzz_xxxxyz[k];

                g_0_z_xxxzzzz_xxxzz[k] = -g_0_z_xxzzzz_xxxzz[k] * ab_x + g_0_z_xxzzzz_xxxxzz[k];

                g_0_z_xxxzzzz_xxyyy[k] = -g_0_z_xxzzzz_xxyyy[k] * ab_x + g_0_z_xxzzzz_xxxyyy[k];

                g_0_z_xxxzzzz_xxyyz[k] = -g_0_z_xxzzzz_xxyyz[k] * ab_x + g_0_z_xxzzzz_xxxyyz[k];

                g_0_z_xxxzzzz_xxyzz[k] = -g_0_z_xxzzzz_xxyzz[k] * ab_x + g_0_z_xxzzzz_xxxyzz[k];

                g_0_z_xxxzzzz_xxzzz[k] = -g_0_z_xxzzzz_xxzzz[k] * ab_x + g_0_z_xxzzzz_xxxzzz[k];

                g_0_z_xxxzzzz_xyyyy[k] = -g_0_z_xxzzzz_xyyyy[k] * ab_x + g_0_z_xxzzzz_xxyyyy[k];

                g_0_z_xxxzzzz_xyyyz[k] = -g_0_z_xxzzzz_xyyyz[k] * ab_x + g_0_z_xxzzzz_xxyyyz[k];

                g_0_z_xxxzzzz_xyyzz[k] = -g_0_z_xxzzzz_xyyzz[k] * ab_x + g_0_z_xxzzzz_xxyyzz[k];

                g_0_z_xxxzzzz_xyzzz[k] = -g_0_z_xxzzzz_xyzzz[k] * ab_x + g_0_z_xxzzzz_xxyzzz[k];

                g_0_z_xxxzzzz_xzzzz[k] = -g_0_z_xxzzzz_xzzzz[k] * ab_x + g_0_z_xxzzzz_xxzzzz[k];

                g_0_z_xxxzzzz_yyyyy[k] = -g_0_z_xxzzzz_yyyyy[k] * ab_x + g_0_z_xxzzzz_xyyyyy[k];

                g_0_z_xxxzzzz_yyyyz[k] = -g_0_z_xxzzzz_yyyyz[k] * ab_x + g_0_z_xxzzzz_xyyyyz[k];

                g_0_z_xxxzzzz_yyyzz[k] = -g_0_z_xxzzzz_yyyzz[k] * ab_x + g_0_z_xxzzzz_xyyyzz[k];

                g_0_z_xxxzzzz_yyzzz[k] = -g_0_z_xxzzzz_yyzzz[k] * ab_x + g_0_z_xxzzzz_xyyzzz[k];

                g_0_z_xxxzzzz_yzzzz[k] = -g_0_z_xxzzzz_yzzzz[k] * ab_x + g_0_z_xxzzzz_xyzzzz[k];

                g_0_z_xxxzzzz_zzzzz[k] = -g_0_z_xxzzzz_zzzzz[k] * ab_x + g_0_z_xxzzzz_xzzzzz[k];
            }

            /// Set up 1827-1848 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1827 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1828 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1829 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1830 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1831 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1832 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1833 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1834 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1835 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1836 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1837 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1838 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1839 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1840 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1841 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1842 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1843 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1844 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1845 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1846 * ccomps * dcomps);

            auto g_0_z_xxyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1847 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxyyyyy_xxxxx, g_0_z_xxyyyyy_xxxxy, g_0_z_xxyyyyy_xxxxz, g_0_z_xxyyyyy_xxxyy, g_0_z_xxyyyyy_xxxyz, g_0_z_xxyyyyy_xxxzz, g_0_z_xxyyyyy_xxyyy, g_0_z_xxyyyyy_xxyyz, g_0_z_xxyyyyy_xxyzz, g_0_z_xxyyyyy_xxzzz, g_0_z_xxyyyyy_xyyyy, g_0_z_xxyyyyy_xyyyz, g_0_z_xxyyyyy_xyyzz, g_0_z_xxyyyyy_xyzzz, g_0_z_xxyyyyy_xzzzz, g_0_z_xxyyyyy_yyyyy, g_0_z_xxyyyyy_yyyyz, g_0_z_xxyyyyy_yyyzz, g_0_z_xxyyyyy_yyzzz, g_0_z_xxyyyyy_yzzzz, g_0_z_xxyyyyy_zzzzz, g_0_z_xyyyyy_xxxxx, g_0_z_xyyyyy_xxxxxx, g_0_z_xyyyyy_xxxxxy, g_0_z_xyyyyy_xxxxxz, g_0_z_xyyyyy_xxxxy, g_0_z_xyyyyy_xxxxyy, g_0_z_xyyyyy_xxxxyz, g_0_z_xyyyyy_xxxxz, g_0_z_xyyyyy_xxxxzz, g_0_z_xyyyyy_xxxyy, g_0_z_xyyyyy_xxxyyy, g_0_z_xyyyyy_xxxyyz, g_0_z_xyyyyy_xxxyz, g_0_z_xyyyyy_xxxyzz, g_0_z_xyyyyy_xxxzz, g_0_z_xyyyyy_xxxzzz, g_0_z_xyyyyy_xxyyy, g_0_z_xyyyyy_xxyyyy, g_0_z_xyyyyy_xxyyyz, g_0_z_xyyyyy_xxyyz, g_0_z_xyyyyy_xxyyzz, g_0_z_xyyyyy_xxyzz, g_0_z_xyyyyy_xxyzzz, g_0_z_xyyyyy_xxzzz, g_0_z_xyyyyy_xxzzzz, g_0_z_xyyyyy_xyyyy, g_0_z_xyyyyy_xyyyyy, g_0_z_xyyyyy_xyyyyz, g_0_z_xyyyyy_xyyyz, g_0_z_xyyyyy_xyyyzz, g_0_z_xyyyyy_xyyzz, g_0_z_xyyyyy_xyyzzz, g_0_z_xyyyyy_xyzzz, g_0_z_xyyyyy_xyzzzz, g_0_z_xyyyyy_xzzzz, g_0_z_xyyyyy_xzzzzz, g_0_z_xyyyyy_yyyyy, g_0_z_xyyyyy_yyyyz, g_0_z_xyyyyy_yyyzz, g_0_z_xyyyyy_yyzzz, g_0_z_xyyyyy_yzzzz, g_0_z_xyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxyyyyy_xxxxx[k] = -g_0_z_xyyyyy_xxxxx[k] * ab_x + g_0_z_xyyyyy_xxxxxx[k];

                g_0_z_xxyyyyy_xxxxy[k] = -g_0_z_xyyyyy_xxxxy[k] * ab_x + g_0_z_xyyyyy_xxxxxy[k];

                g_0_z_xxyyyyy_xxxxz[k] = -g_0_z_xyyyyy_xxxxz[k] * ab_x + g_0_z_xyyyyy_xxxxxz[k];

                g_0_z_xxyyyyy_xxxyy[k] = -g_0_z_xyyyyy_xxxyy[k] * ab_x + g_0_z_xyyyyy_xxxxyy[k];

                g_0_z_xxyyyyy_xxxyz[k] = -g_0_z_xyyyyy_xxxyz[k] * ab_x + g_0_z_xyyyyy_xxxxyz[k];

                g_0_z_xxyyyyy_xxxzz[k] = -g_0_z_xyyyyy_xxxzz[k] * ab_x + g_0_z_xyyyyy_xxxxzz[k];

                g_0_z_xxyyyyy_xxyyy[k] = -g_0_z_xyyyyy_xxyyy[k] * ab_x + g_0_z_xyyyyy_xxxyyy[k];

                g_0_z_xxyyyyy_xxyyz[k] = -g_0_z_xyyyyy_xxyyz[k] * ab_x + g_0_z_xyyyyy_xxxyyz[k];

                g_0_z_xxyyyyy_xxyzz[k] = -g_0_z_xyyyyy_xxyzz[k] * ab_x + g_0_z_xyyyyy_xxxyzz[k];

                g_0_z_xxyyyyy_xxzzz[k] = -g_0_z_xyyyyy_xxzzz[k] * ab_x + g_0_z_xyyyyy_xxxzzz[k];

                g_0_z_xxyyyyy_xyyyy[k] = -g_0_z_xyyyyy_xyyyy[k] * ab_x + g_0_z_xyyyyy_xxyyyy[k];

                g_0_z_xxyyyyy_xyyyz[k] = -g_0_z_xyyyyy_xyyyz[k] * ab_x + g_0_z_xyyyyy_xxyyyz[k];

                g_0_z_xxyyyyy_xyyzz[k] = -g_0_z_xyyyyy_xyyzz[k] * ab_x + g_0_z_xyyyyy_xxyyzz[k];

                g_0_z_xxyyyyy_xyzzz[k] = -g_0_z_xyyyyy_xyzzz[k] * ab_x + g_0_z_xyyyyy_xxyzzz[k];

                g_0_z_xxyyyyy_xzzzz[k] = -g_0_z_xyyyyy_xzzzz[k] * ab_x + g_0_z_xyyyyy_xxzzzz[k];

                g_0_z_xxyyyyy_yyyyy[k] = -g_0_z_xyyyyy_yyyyy[k] * ab_x + g_0_z_xyyyyy_xyyyyy[k];

                g_0_z_xxyyyyy_yyyyz[k] = -g_0_z_xyyyyy_yyyyz[k] * ab_x + g_0_z_xyyyyy_xyyyyz[k];

                g_0_z_xxyyyyy_yyyzz[k] = -g_0_z_xyyyyy_yyyzz[k] * ab_x + g_0_z_xyyyyy_xyyyzz[k];

                g_0_z_xxyyyyy_yyzzz[k] = -g_0_z_xyyyyy_yyzzz[k] * ab_x + g_0_z_xyyyyy_xyyzzz[k];

                g_0_z_xxyyyyy_yzzzz[k] = -g_0_z_xyyyyy_yzzzz[k] * ab_x + g_0_z_xyyyyy_xyzzzz[k];

                g_0_z_xxyyyyy_zzzzz[k] = -g_0_z_xyyyyy_zzzzz[k] * ab_x + g_0_z_xyyyyy_xzzzzz[k];
            }

            /// Set up 1848-1869 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1848 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1849 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1850 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1851 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1852 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1853 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1854 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1855 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1856 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1857 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1858 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1859 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1860 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1861 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1862 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1863 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1864 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1865 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1866 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1867 * ccomps * dcomps);

            auto g_0_z_xxyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1868 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxyyyyz_xxxxx, g_0_z_xxyyyyz_xxxxy, g_0_z_xxyyyyz_xxxxz, g_0_z_xxyyyyz_xxxyy, g_0_z_xxyyyyz_xxxyz, g_0_z_xxyyyyz_xxxzz, g_0_z_xxyyyyz_xxyyy, g_0_z_xxyyyyz_xxyyz, g_0_z_xxyyyyz_xxyzz, g_0_z_xxyyyyz_xxzzz, g_0_z_xxyyyyz_xyyyy, g_0_z_xxyyyyz_xyyyz, g_0_z_xxyyyyz_xyyzz, g_0_z_xxyyyyz_xyzzz, g_0_z_xxyyyyz_xzzzz, g_0_z_xxyyyyz_yyyyy, g_0_z_xxyyyyz_yyyyz, g_0_z_xxyyyyz_yyyzz, g_0_z_xxyyyyz_yyzzz, g_0_z_xxyyyyz_yzzzz, g_0_z_xxyyyyz_zzzzz, g_0_z_xyyyyz_xxxxx, g_0_z_xyyyyz_xxxxxx, g_0_z_xyyyyz_xxxxxy, g_0_z_xyyyyz_xxxxxz, g_0_z_xyyyyz_xxxxy, g_0_z_xyyyyz_xxxxyy, g_0_z_xyyyyz_xxxxyz, g_0_z_xyyyyz_xxxxz, g_0_z_xyyyyz_xxxxzz, g_0_z_xyyyyz_xxxyy, g_0_z_xyyyyz_xxxyyy, g_0_z_xyyyyz_xxxyyz, g_0_z_xyyyyz_xxxyz, g_0_z_xyyyyz_xxxyzz, g_0_z_xyyyyz_xxxzz, g_0_z_xyyyyz_xxxzzz, g_0_z_xyyyyz_xxyyy, g_0_z_xyyyyz_xxyyyy, g_0_z_xyyyyz_xxyyyz, g_0_z_xyyyyz_xxyyz, g_0_z_xyyyyz_xxyyzz, g_0_z_xyyyyz_xxyzz, g_0_z_xyyyyz_xxyzzz, g_0_z_xyyyyz_xxzzz, g_0_z_xyyyyz_xxzzzz, g_0_z_xyyyyz_xyyyy, g_0_z_xyyyyz_xyyyyy, g_0_z_xyyyyz_xyyyyz, g_0_z_xyyyyz_xyyyz, g_0_z_xyyyyz_xyyyzz, g_0_z_xyyyyz_xyyzz, g_0_z_xyyyyz_xyyzzz, g_0_z_xyyyyz_xyzzz, g_0_z_xyyyyz_xyzzzz, g_0_z_xyyyyz_xzzzz, g_0_z_xyyyyz_xzzzzz, g_0_z_xyyyyz_yyyyy, g_0_z_xyyyyz_yyyyz, g_0_z_xyyyyz_yyyzz, g_0_z_xyyyyz_yyzzz, g_0_z_xyyyyz_yzzzz, g_0_z_xyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxyyyyz_xxxxx[k] = -g_0_z_xyyyyz_xxxxx[k] * ab_x + g_0_z_xyyyyz_xxxxxx[k];

                g_0_z_xxyyyyz_xxxxy[k] = -g_0_z_xyyyyz_xxxxy[k] * ab_x + g_0_z_xyyyyz_xxxxxy[k];

                g_0_z_xxyyyyz_xxxxz[k] = -g_0_z_xyyyyz_xxxxz[k] * ab_x + g_0_z_xyyyyz_xxxxxz[k];

                g_0_z_xxyyyyz_xxxyy[k] = -g_0_z_xyyyyz_xxxyy[k] * ab_x + g_0_z_xyyyyz_xxxxyy[k];

                g_0_z_xxyyyyz_xxxyz[k] = -g_0_z_xyyyyz_xxxyz[k] * ab_x + g_0_z_xyyyyz_xxxxyz[k];

                g_0_z_xxyyyyz_xxxzz[k] = -g_0_z_xyyyyz_xxxzz[k] * ab_x + g_0_z_xyyyyz_xxxxzz[k];

                g_0_z_xxyyyyz_xxyyy[k] = -g_0_z_xyyyyz_xxyyy[k] * ab_x + g_0_z_xyyyyz_xxxyyy[k];

                g_0_z_xxyyyyz_xxyyz[k] = -g_0_z_xyyyyz_xxyyz[k] * ab_x + g_0_z_xyyyyz_xxxyyz[k];

                g_0_z_xxyyyyz_xxyzz[k] = -g_0_z_xyyyyz_xxyzz[k] * ab_x + g_0_z_xyyyyz_xxxyzz[k];

                g_0_z_xxyyyyz_xxzzz[k] = -g_0_z_xyyyyz_xxzzz[k] * ab_x + g_0_z_xyyyyz_xxxzzz[k];

                g_0_z_xxyyyyz_xyyyy[k] = -g_0_z_xyyyyz_xyyyy[k] * ab_x + g_0_z_xyyyyz_xxyyyy[k];

                g_0_z_xxyyyyz_xyyyz[k] = -g_0_z_xyyyyz_xyyyz[k] * ab_x + g_0_z_xyyyyz_xxyyyz[k];

                g_0_z_xxyyyyz_xyyzz[k] = -g_0_z_xyyyyz_xyyzz[k] * ab_x + g_0_z_xyyyyz_xxyyzz[k];

                g_0_z_xxyyyyz_xyzzz[k] = -g_0_z_xyyyyz_xyzzz[k] * ab_x + g_0_z_xyyyyz_xxyzzz[k];

                g_0_z_xxyyyyz_xzzzz[k] = -g_0_z_xyyyyz_xzzzz[k] * ab_x + g_0_z_xyyyyz_xxzzzz[k];

                g_0_z_xxyyyyz_yyyyy[k] = -g_0_z_xyyyyz_yyyyy[k] * ab_x + g_0_z_xyyyyz_xyyyyy[k];

                g_0_z_xxyyyyz_yyyyz[k] = -g_0_z_xyyyyz_yyyyz[k] * ab_x + g_0_z_xyyyyz_xyyyyz[k];

                g_0_z_xxyyyyz_yyyzz[k] = -g_0_z_xyyyyz_yyyzz[k] * ab_x + g_0_z_xyyyyz_xyyyzz[k];

                g_0_z_xxyyyyz_yyzzz[k] = -g_0_z_xyyyyz_yyzzz[k] * ab_x + g_0_z_xyyyyz_xyyzzz[k];

                g_0_z_xxyyyyz_yzzzz[k] = -g_0_z_xyyyyz_yzzzz[k] * ab_x + g_0_z_xyyyyz_xyzzzz[k];

                g_0_z_xxyyyyz_zzzzz[k] = -g_0_z_xyyyyz_zzzzz[k] * ab_x + g_0_z_xyyyyz_xzzzzz[k];
            }

            /// Set up 1869-1890 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1869 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1870 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1871 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1872 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1873 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 1874 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 1875 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 1876 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 1877 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 1878 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 1879 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 1880 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 1881 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 1882 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 1883 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 1884 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 1885 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 1886 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 1887 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 1888 * ccomps * dcomps);

            auto g_0_z_xxyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 1889 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxyyyzz_xxxxx, g_0_z_xxyyyzz_xxxxy, g_0_z_xxyyyzz_xxxxz, g_0_z_xxyyyzz_xxxyy, g_0_z_xxyyyzz_xxxyz, g_0_z_xxyyyzz_xxxzz, g_0_z_xxyyyzz_xxyyy, g_0_z_xxyyyzz_xxyyz, g_0_z_xxyyyzz_xxyzz, g_0_z_xxyyyzz_xxzzz, g_0_z_xxyyyzz_xyyyy, g_0_z_xxyyyzz_xyyyz, g_0_z_xxyyyzz_xyyzz, g_0_z_xxyyyzz_xyzzz, g_0_z_xxyyyzz_xzzzz, g_0_z_xxyyyzz_yyyyy, g_0_z_xxyyyzz_yyyyz, g_0_z_xxyyyzz_yyyzz, g_0_z_xxyyyzz_yyzzz, g_0_z_xxyyyzz_yzzzz, g_0_z_xxyyyzz_zzzzz, g_0_z_xyyyzz_xxxxx, g_0_z_xyyyzz_xxxxxx, g_0_z_xyyyzz_xxxxxy, g_0_z_xyyyzz_xxxxxz, g_0_z_xyyyzz_xxxxy, g_0_z_xyyyzz_xxxxyy, g_0_z_xyyyzz_xxxxyz, g_0_z_xyyyzz_xxxxz, g_0_z_xyyyzz_xxxxzz, g_0_z_xyyyzz_xxxyy, g_0_z_xyyyzz_xxxyyy, g_0_z_xyyyzz_xxxyyz, g_0_z_xyyyzz_xxxyz, g_0_z_xyyyzz_xxxyzz, g_0_z_xyyyzz_xxxzz, g_0_z_xyyyzz_xxxzzz, g_0_z_xyyyzz_xxyyy, g_0_z_xyyyzz_xxyyyy, g_0_z_xyyyzz_xxyyyz, g_0_z_xyyyzz_xxyyz, g_0_z_xyyyzz_xxyyzz, g_0_z_xyyyzz_xxyzz, g_0_z_xyyyzz_xxyzzz, g_0_z_xyyyzz_xxzzz, g_0_z_xyyyzz_xxzzzz, g_0_z_xyyyzz_xyyyy, g_0_z_xyyyzz_xyyyyy, g_0_z_xyyyzz_xyyyyz, g_0_z_xyyyzz_xyyyz, g_0_z_xyyyzz_xyyyzz, g_0_z_xyyyzz_xyyzz, g_0_z_xyyyzz_xyyzzz, g_0_z_xyyyzz_xyzzz, g_0_z_xyyyzz_xyzzzz, g_0_z_xyyyzz_xzzzz, g_0_z_xyyyzz_xzzzzz, g_0_z_xyyyzz_yyyyy, g_0_z_xyyyzz_yyyyz, g_0_z_xyyyzz_yyyzz, g_0_z_xyyyzz_yyzzz, g_0_z_xyyyzz_yzzzz, g_0_z_xyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxyyyzz_xxxxx[k] = -g_0_z_xyyyzz_xxxxx[k] * ab_x + g_0_z_xyyyzz_xxxxxx[k];

                g_0_z_xxyyyzz_xxxxy[k] = -g_0_z_xyyyzz_xxxxy[k] * ab_x + g_0_z_xyyyzz_xxxxxy[k];

                g_0_z_xxyyyzz_xxxxz[k] = -g_0_z_xyyyzz_xxxxz[k] * ab_x + g_0_z_xyyyzz_xxxxxz[k];

                g_0_z_xxyyyzz_xxxyy[k] = -g_0_z_xyyyzz_xxxyy[k] * ab_x + g_0_z_xyyyzz_xxxxyy[k];

                g_0_z_xxyyyzz_xxxyz[k] = -g_0_z_xyyyzz_xxxyz[k] * ab_x + g_0_z_xyyyzz_xxxxyz[k];

                g_0_z_xxyyyzz_xxxzz[k] = -g_0_z_xyyyzz_xxxzz[k] * ab_x + g_0_z_xyyyzz_xxxxzz[k];

                g_0_z_xxyyyzz_xxyyy[k] = -g_0_z_xyyyzz_xxyyy[k] * ab_x + g_0_z_xyyyzz_xxxyyy[k];

                g_0_z_xxyyyzz_xxyyz[k] = -g_0_z_xyyyzz_xxyyz[k] * ab_x + g_0_z_xyyyzz_xxxyyz[k];

                g_0_z_xxyyyzz_xxyzz[k] = -g_0_z_xyyyzz_xxyzz[k] * ab_x + g_0_z_xyyyzz_xxxyzz[k];

                g_0_z_xxyyyzz_xxzzz[k] = -g_0_z_xyyyzz_xxzzz[k] * ab_x + g_0_z_xyyyzz_xxxzzz[k];

                g_0_z_xxyyyzz_xyyyy[k] = -g_0_z_xyyyzz_xyyyy[k] * ab_x + g_0_z_xyyyzz_xxyyyy[k];

                g_0_z_xxyyyzz_xyyyz[k] = -g_0_z_xyyyzz_xyyyz[k] * ab_x + g_0_z_xyyyzz_xxyyyz[k];

                g_0_z_xxyyyzz_xyyzz[k] = -g_0_z_xyyyzz_xyyzz[k] * ab_x + g_0_z_xyyyzz_xxyyzz[k];

                g_0_z_xxyyyzz_xyzzz[k] = -g_0_z_xyyyzz_xyzzz[k] * ab_x + g_0_z_xyyyzz_xxyzzz[k];

                g_0_z_xxyyyzz_xzzzz[k] = -g_0_z_xyyyzz_xzzzz[k] * ab_x + g_0_z_xyyyzz_xxzzzz[k];

                g_0_z_xxyyyzz_yyyyy[k] = -g_0_z_xyyyzz_yyyyy[k] * ab_x + g_0_z_xyyyzz_xyyyyy[k];

                g_0_z_xxyyyzz_yyyyz[k] = -g_0_z_xyyyzz_yyyyz[k] * ab_x + g_0_z_xyyyzz_xyyyyz[k];

                g_0_z_xxyyyzz_yyyzz[k] = -g_0_z_xyyyzz_yyyzz[k] * ab_x + g_0_z_xyyyzz_xyyyzz[k];

                g_0_z_xxyyyzz_yyzzz[k] = -g_0_z_xyyyzz_yyzzz[k] * ab_x + g_0_z_xyyyzz_xyyzzz[k];

                g_0_z_xxyyyzz_yzzzz[k] = -g_0_z_xyyyzz_yzzzz[k] * ab_x + g_0_z_xyyyzz_xyzzzz[k];

                g_0_z_xxyyyzz_zzzzz[k] = -g_0_z_xyyyzz_zzzzz[k] * ab_x + g_0_z_xyyyzz_xzzzzz[k];
            }

            /// Set up 1890-1911 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1890 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1891 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1892 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1893 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1894 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1895 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1896 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1897 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1898 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1899 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1900 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1901 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1902 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1903 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1904 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1905 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1906 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1907 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1908 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1909 * ccomps * dcomps);

            auto g_0_z_xxyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1910 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxyyzzz_xxxxx, g_0_z_xxyyzzz_xxxxy, g_0_z_xxyyzzz_xxxxz, g_0_z_xxyyzzz_xxxyy, g_0_z_xxyyzzz_xxxyz, g_0_z_xxyyzzz_xxxzz, g_0_z_xxyyzzz_xxyyy, g_0_z_xxyyzzz_xxyyz, g_0_z_xxyyzzz_xxyzz, g_0_z_xxyyzzz_xxzzz, g_0_z_xxyyzzz_xyyyy, g_0_z_xxyyzzz_xyyyz, g_0_z_xxyyzzz_xyyzz, g_0_z_xxyyzzz_xyzzz, g_0_z_xxyyzzz_xzzzz, g_0_z_xxyyzzz_yyyyy, g_0_z_xxyyzzz_yyyyz, g_0_z_xxyyzzz_yyyzz, g_0_z_xxyyzzz_yyzzz, g_0_z_xxyyzzz_yzzzz, g_0_z_xxyyzzz_zzzzz, g_0_z_xyyzzz_xxxxx, g_0_z_xyyzzz_xxxxxx, g_0_z_xyyzzz_xxxxxy, g_0_z_xyyzzz_xxxxxz, g_0_z_xyyzzz_xxxxy, g_0_z_xyyzzz_xxxxyy, g_0_z_xyyzzz_xxxxyz, g_0_z_xyyzzz_xxxxz, g_0_z_xyyzzz_xxxxzz, g_0_z_xyyzzz_xxxyy, g_0_z_xyyzzz_xxxyyy, g_0_z_xyyzzz_xxxyyz, g_0_z_xyyzzz_xxxyz, g_0_z_xyyzzz_xxxyzz, g_0_z_xyyzzz_xxxzz, g_0_z_xyyzzz_xxxzzz, g_0_z_xyyzzz_xxyyy, g_0_z_xyyzzz_xxyyyy, g_0_z_xyyzzz_xxyyyz, g_0_z_xyyzzz_xxyyz, g_0_z_xyyzzz_xxyyzz, g_0_z_xyyzzz_xxyzz, g_0_z_xyyzzz_xxyzzz, g_0_z_xyyzzz_xxzzz, g_0_z_xyyzzz_xxzzzz, g_0_z_xyyzzz_xyyyy, g_0_z_xyyzzz_xyyyyy, g_0_z_xyyzzz_xyyyyz, g_0_z_xyyzzz_xyyyz, g_0_z_xyyzzz_xyyyzz, g_0_z_xyyzzz_xyyzz, g_0_z_xyyzzz_xyyzzz, g_0_z_xyyzzz_xyzzz, g_0_z_xyyzzz_xyzzzz, g_0_z_xyyzzz_xzzzz, g_0_z_xyyzzz_xzzzzz, g_0_z_xyyzzz_yyyyy, g_0_z_xyyzzz_yyyyz, g_0_z_xyyzzz_yyyzz, g_0_z_xyyzzz_yyzzz, g_0_z_xyyzzz_yzzzz, g_0_z_xyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxyyzzz_xxxxx[k] = -g_0_z_xyyzzz_xxxxx[k] * ab_x + g_0_z_xyyzzz_xxxxxx[k];

                g_0_z_xxyyzzz_xxxxy[k] = -g_0_z_xyyzzz_xxxxy[k] * ab_x + g_0_z_xyyzzz_xxxxxy[k];

                g_0_z_xxyyzzz_xxxxz[k] = -g_0_z_xyyzzz_xxxxz[k] * ab_x + g_0_z_xyyzzz_xxxxxz[k];

                g_0_z_xxyyzzz_xxxyy[k] = -g_0_z_xyyzzz_xxxyy[k] * ab_x + g_0_z_xyyzzz_xxxxyy[k];

                g_0_z_xxyyzzz_xxxyz[k] = -g_0_z_xyyzzz_xxxyz[k] * ab_x + g_0_z_xyyzzz_xxxxyz[k];

                g_0_z_xxyyzzz_xxxzz[k] = -g_0_z_xyyzzz_xxxzz[k] * ab_x + g_0_z_xyyzzz_xxxxzz[k];

                g_0_z_xxyyzzz_xxyyy[k] = -g_0_z_xyyzzz_xxyyy[k] * ab_x + g_0_z_xyyzzz_xxxyyy[k];

                g_0_z_xxyyzzz_xxyyz[k] = -g_0_z_xyyzzz_xxyyz[k] * ab_x + g_0_z_xyyzzz_xxxyyz[k];

                g_0_z_xxyyzzz_xxyzz[k] = -g_0_z_xyyzzz_xxyzz[k] * ab_x + g_0_z_xyyzzz_xxxyzz[k];

                g_0_z_xxyyzzz_xxzzz[k] = -g_0_z_xyyzzz_xxzzz[k] * ab_x + g_0_z_xyyzzz_xxxzzz[k];

                g_0_z_xxyyzzz_xyyyy[k] = -g_0_z_xyyzzz_xyyyy[k] * ab_x + g_0_z_xyyzzz_xxyyyy[k];

                g_0_z_xxyyzzz_xyyyz[k] = -g_0_z_xyyzzz_xyyyz[k] * ab_x + g_0_z_xyyzzz_xxyyyz[k];

                g_0_z_xxyyzzz_xyyzz[k] = -g_0_z_xyyzzz_xyyzz[k] * ab_x + g_0_z_xyyzzz_xxyyzz[k];

                g_0_z_xxyyzzz_xyzzz[k] = -g_0_z_xyyzzz_xyzzz[k] * ab_x + g_0_z_xyyzzz_xxyzzz[k];

                g_0_z_xxyyzzz_xzzzz[k] = -g_0_z_xyyzzz_xzzzz[k] * ab_x + g_0_z_xyyzzz_xxzzzz[k];

                g_0_z_xxyyzzz_yyyyy[k] = -g_0_z_xyyzzz_yyyyy[k] * ab_x + g_0_z_xyyzzz_xyyyyy[k];

                g_0_z_xxyyzzz_yyyyz[k] = -g_0_z_xyyzzz_yyyyz[k] * ab_x + g_0_z_xyyzzz_xyyyyz[k];

                g_0_z_xxyyzzz_yyyzz[k] = -g_0_z_xyyzzz_yyyzz[k] * ab_x + g_0_z_xyyzzz_xyyyzz[k];

                g_0_z_xxyyzzz_yyzzz[k] = -g_0_z_xyyzzz_yyzzz[k] * ab_x + g_0_z_xyyzzz_xyyzzz[k];

                g_0_z_xxyyzzz_yzzzz[k] = -g_0_z_xyyzzz_yzzzz[k] * ab_x + g_0_z_xyyzzz_xyzzzz[k];

                g_0_z_xxyyzzz_zzzzz[k] = -g_0_z_xyyzzz_zzzzz[k] * ab_x + g_0_z_xyyzzz_xzzzzz[k];
            }

            /// Set up 1911-1932 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1911 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1912 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1913 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1914 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1915 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1916 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1917 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1918 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1919 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1920 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1921 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1922 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1923 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1924 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1925 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1926 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1927 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1928 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1929 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1930 * ccomps * dcomps);

            auto g_0_z_xxyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1931 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxyzzzz_xxxxx, g_0_z_xxyzzzz_xxxxy, g_0_z_xxyzzzz_xxxxz, g_0_z_xxyzzzz_xxxyy, g_0_z_xxyzzzz_xxxyz, g_0_z_xxyzzzz_xxxzz, g_0_z_xxyzzzz_xxyyy, g_0_z_xxyzzzz_xxyyz, g_0_z_xxyzzzz_xxyzz, g_0_z_xxyzzzz_xxzzz, g_0_z_xxyzzzz_xyyyy, g_0_z_xxyzzzz_xyyyz, g_0_z_xxyzzzz_xyyzz, g_0_z_xxyzzzz_xyzzz, g_0_z_xxyzzzz_xzzzz, g_0_z_xxyzzzz_yyyyy, g_0_z_xxyzzzz_yyyyz, g_0_z_xxyzzzz_yyyzz, g_0_z_xxyzzzz_yyzzz, g_0_z_xxyzzzz_yzzzz, g_0_z_xxyzzzz_zzzzz, g_0_z_xyzzzz_xxxxx, g_0_z_xyzzzz_xxxxxx, g_0_z_xyzzzz_xxxxxy, g_0_z_xyzzzz_xxxxxz, g_0_z_xyzzzz_xxxxy, g_0_z_xyzzzz_xxxxyy, g_0_z_xyzzzz_xxxxyz, g_0_z_xyzzzz_xxxxz, g_0_z_xyzzzz_xxxxzz, g_0_z_xyzzzz_xxxyy, g_0_z_xyzzzz_xxxyyy, g_0_z_xyzzzz_xxxyyz, g_0_z_xyzzzz_xxxyz, g_0_z_xyzzzz_xxxyzz, g_0_z_xyzzzz_xxxzz, g_0_z_xyzzzz_xxxzzz, g_0_z_xyzzzz_xxyyy, g_0_z_xyzzzz_xxyyyy, g_0_z_xyzzzz_xxyyyz, g_0_z_xyzzzz_xxyyz, g_0_z_xyzzzz_xxyyzz, g_0_z_xyzzzz_xxyzz, g_0_z_xyzzzz_xxyzzz, g_0_z_xyzzzz_xxzzz, g_0_z_xyzzzz_xxzzzz, g_0_z_xyzzzz_xyyyy, g_0_z_xyzzzz_xyyyyy, g_0_z_xyzzzz_xyyyyz, g_0_z_xyzzzz_xyyyz, g_0_z_xyzzzz_xyyyzz, g_0_z_xyzzzz_xyyzz, g_0_z_xyzzzz_xyyzzz, g_0_z_xyzzzz_xyzzz, g_0_z_xyzzzz_xyzzzz, g_0_z_xyzzzz_xzzzz, g_0_z_xyzzzz_xzzzzz, g_0_z_xyzzzz_yyyyy, g_0_z_xyzzzz_yyyyz, g_0_z_xyzzzz_yyyzz, g_0_z_xyzzzz_yyzzz, g_0_z_xyzzzz_yzzzz, g_0_z_xyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxyzzzz_xxxxx[k] = -g_0_z_xyzzzz_xxxxx[k] * ab_x + g_0_z_xyzzzz_xxxxxx[k];

                g_0_z_xxyzzzz_xxxxy[k] = -g_0_z_xyzzzz_xxxxy[k] * ab_x + g_0_z_xyzzzz_xxxxxy[k];

                g_0_z_xxyzzzz_xxxxz[k] = -g_0_z_xyzzzz_xxxxz[k] * ab_x + g_0_z_xyzzzz_xxxxxz[k];

                g_0_z_xxyzzzz_xxxyy[k] = -g_0_z_xyzzzz_xxxyy[k] * ab_x + g_0_z_xyzzzz_xxxxyy[k];

                g_0_z_xxyzzzz_xxxyz[k] = -g_0_z_xyzzzz_xxxyz[k] * ab_x + g_0_z_xyzzzz_xxxxyz[k];

                g_0_z_xxyzzzz_xxxzz[k] = -g_0_z_xyzzzz_xxxzz[k] * ab_x + g_0_z_xyzzzz_xxxxzz[k];

                g_0_z_xxyzzzz_xxyyy[k] = -g_0_z_xyzzzz_xxyyy[k] * ab_x + g_0_z_xyzzzz_xxxyyy[k];

                g_0_z_xxyzzzz_xxyyz[k] = -g_0_z_xyzzzz_xxyyz[k] * ab_x + g_0_z_xyzzzz_xxxyyz[k];

                g_0_z_xxyzzzz_xxyzz[k] = -g_0_z_xyzzzz_xxyzz[k] * ab_x + g_0_z_xyzzzz_xxxyzz[k];

                g_0_z_xxyzzzz_xxzzz[k] = -g_0_z_xyzzzz_xxzzz[k] * ab_x + g_0_z_xyzzzz_xxxzzz[k];

                g_0_z_xxyzzzz_xyyyy[k] = -g_0_z_xyzzzz_xyyyy[k] * ab_x + g_0_z_xyzzzz_xxyyyy[k];

                g_0_z_xxyzzzz_xyyyz[k] = -g_0_z_xyzzzz_xyyyz[k] * ab_x + g_0_z_xyzzzz_xxyyyz[k];

                g_0_z_xxyzzzz_xyyzz[k] = -g_0_z_xyzzzz_xyyzz[k] * ab_x + g_0_z_xyzzzz_xxyyzz[k];

                g_0_z_xxyzzzz_xyzzz[k] = -g_0_z_xyzzzz_xyzzz[k] * ab_x + g_0_z_xyzzzz_xxyzzz[k];

                g_0_z_xxyzzzz_xzzzz[k] = -g_0_z_xyzzzz_xzzzz[k] * ab_x + g_0_z_xyzzzz_xxzzzz[k];

                g_0_z_xxyzzzz_yyyyy[k] = -g_0_z_xyzzzz_yyyyy[k] * ab_x + g_0_z_xyzzzz_xyyyyy[k];

                g_0_z_xxyzzzz_yyyyz[k] = -g_0_z_xyzzzz_yyyyz[k] * ab_x + g_0_z_xyzzzz_xyyyyz[k];

                g_0_z_xxyzzzz_yyyzz[k] = -g_0_z_xyzzzz_yyyzz[k] * ab_x + g_0_z_xyzzzz_xyyyzz[k];

                g_0_z_xxyzzzz_yyzzz[k] = -g_0_z_xyzzzz_yyzzz[k] * ab_x + g_0_z_xyzzzz_xyyzzz[k];

                g_0_z_xxyzzzz_yzzzz[k] = -g_0_z_xyzzzz_yzzzz[k] * ab_x + g_0_z_xyzzzz_xyzzzz[k];

                g_0_z_xxyzzzz_zzzzz[k] = -g_0_z_xyzzzz_zzzzz[k] * ab_x + g_0_z_xyzzzz_xzzzzz[k];
            }

            /// Set up 1932-1953 components of targeted buffer : cbuffer.data(

            auto g_0_z_xxzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 1932 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 1933 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 1934 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 1935 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 1936 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 1937 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 1938 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 1939 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 1940 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 1941 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 1942 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 1943 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 1944 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 1945 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 1946 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 1947 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 1948 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 1949 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 1950 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 1951 * ccomps * dcomps);

            auto g_0_z_xxzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 1952 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xxzzzzz_xxxxx, g_0_z_xxzzzzz_xxxxy, g_0_z_xxzzzzz_xxxxz, g_0_z_xxzzzzz_xxxyy, g_0_z_xxzzzzz_xxxyz, g_0_z_xxzzzzz_xxxzz, g_0_z_xxzzzzz_xxyyy, g_0_z_xxzzzzz_xxyyz, g_0_z_xxzzzzz_xxyzz, g_0_z_xxzzzzz_xxzzz, g_0_z_xxzzzzz_xyyyy, g_0_z_xxzzzzz_xyyyz, g_0_z_xxzzzzz_xyyzz, g_0_z_xxzzzzz_xyzzz, g_0_z_xxzzzzz_xzzzz, g_0_z_xxzzzzz_yyyyy, g_0_z_xxzzzzz_yyyyz, g_0_z_xxzzzzz_yyyzz, g_0_z_xxzzzzz_yyzzz, g_0_z_xxzzzzz_yzzzz, g_0_z_xxzzzzz_zzzzz, g_0_z_xzzzzz_xxxxx, g_0_z_xzzzzz_xxxxxx, g_0_z_xzzzzz_xxxxxy, g_0_z_xzzzzz_xxxxxz, g_0_z_xzzzzz_xxxxy, g_0_z_xzzzzz_xxxxyy, g_0_z_xzzzzz_xxxxyz, g_0_z_xzzzzz_xxxxz, g_0_z_xzzzzz_xxxxzz, g_0_z_xzzzzz_xxxyy, g_0_z_xzzzzz_xxxyyy, g_0_z_xzzzzz_xxxyyz, g_0_z_xzzzzz_xxxyz, g_0_z_xzzzzz_xxxyzz, g_0_z_xzzzzz_xxxzz, g_0_z_xzzzzz_xxxzzz, g_0_z_xzzzzz_xxyyy, g_0_z_xzzzzz_xxyyyy, g_0_z_xzzzzz_xxyyyz, g_0_z_xzzzzz_xxyyz, g_0_z_xzzzzz_xxyyzz, g_0_z_xzzzzz_xxyzz, g_0_z_xzzzzz_xxyzzz, g_0_z_xzzzzz_xxzzz, g_0_z_xzzzzz_xxzzzz, g_0_z_xzzzzz_xyyyy, g_0_z_xzzzzz_xyyyyy, g_0_z_xzzzzz_xyyyyz, g_0_z_xzzzzz_xyyyz, g_0_z_xzzzzz_xyyyzz, g_0_z_xzzzzz_xyyzz, g_0_z_xzzzzz_xyyzzz, g_0_z_xzzzzz_xyzzz, g_0_z_xzzzzz_xyzzzz, g_0_z_xzzzzz_xzzzz, g_0_z_xzzzzz_xzzzzz, g_0_z_xzzzzz_yyyyy, g_0_z_xzzzzz_yyyyz, g_0_z_xzzzzz_yyyzz, g_0_z_xzzzzz_yyzzz, g_0_z_xzzzzz_yzzzz, g_0_z_xzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xxzzzzz_xxxxx[k] = -g_0_z_xzzzzz_xxxxx[k] * ab_x + g_0_z_xzzzzz_xxxxxx[k];

                g_0_z_xxzzzzz_xxxxy[k] = -g_0_z_xzzzzz_xxxxy[k] * ab_x + g_0_z_xzzzzz_xxxxxy[k];

                g_0_z_xxzzzzz_xxxxz[k] = -g_0_z_xzzzzz_xxxxz[k] * ab_x + g_0_z_xzzzzz_xxxxxz[k];

                g_0_z_xxzzzzz_xxxyy[k] = -g_0_z_xzzzzz_xxxyy[k] * ab_x + g_0_z_xzzzzz_xxxxyy[k];

                g_0_z_xxzzzzz_xxxyz[k] = -g_0_z_xzzzzz_xxxyz[k] * ab_x + g_0_z_xzzzzz_xxxxyz[k];

                g_0_z_xxzzzzz_xxxzz[k] = -g_0_z_xzzzzz_xxxzz[k] * ab_x + g_0_z_xzzzzz_xxxxzz[k];

                g_0_z_xxzzzzz_xxyyy[k] = -g_0_z_xzzzzz_xxyyy[k] * ab_x + g_0_z_xzzzzz_xxxyyy[k];

                g_0_z_xxzzzzz_xxyyz[k] = -g_0_z_xzzzzz_xxyyz[k] * ab_x + g_0_z_xzzzzz_xxxyyz[k];

                g_0_z_xxzzzzz_xxyzz[k] = -g_0_z_xzzzzz_xxyzz[k] * ab_x + g_0_z_xzzzzz_xxxyzz[k];

                g_0_z_xxzzzzz_xxzzz[k] = -g_0_z_xzzzzz_xxzzz[k] * ab_x + g_0_z_xzzzzz_xxxzzz[k];

                g_0_z_xxzzzzz_xyyyy[k] = -g_0_z_xzzzzz_xyyyy[k] * ab_x + g_0_z_xzzzzz_xxyyyy[k];

                g_0_z_xxzzzzz_xyyyz[k] = -g_0_z_xzzzzz_xyyyz[k] * ab_x + g_0_z_xzzzzz_xxyyyz[k];

                g_0_z_xxzzzzz_xyyzz[k] = -g_0_z_xzzzzz_xyyzz[k] * ab_x + g_0_z_xzzzzz_xxyyzz[k];

                g_0_z_xxzzzzz_xyzzz[k] = -g_0_z_xzzzzz_xyzzz[k] * ab_x + g_0_z_xzzzzz_xxyzzz[k];

                g_0_z_xxzzzzz_xzzzz[k] = -g_0_z_xzzzzz_xzzzz[k] * ab_x + g_0_z_xzzzzz_xxzzzz[k];

                g_0_z_xxzzzzz_yyyyy[k] = -g_0_z_xzzzzz_yyyyy[k] * ab_x + g_0_z_xzzzzz_xyyyyy[k];

                g_0_z_xxzzzzz_yyyyz[k] = -g_0_z_xzzzzz_yyyyz[k] * ab_x + g_0_z_xzzzzz_xyyyyz[k];

                g_0_z_xxzzzzz_yyyzz[k] = -g_0_z_xzzzzz_yyyzz[k] * ab_x + g_0_z_xzzzzz_xyyyzz[k];

                g_0_z_xxzzzzz_yyzzz[k] = -g_0_z_xzzzzz_yyzzz[k] * ab_x + g_0_z_xzzzzz_xyyzzz[k];

                g_0_z_xxzzzzz_yzzzz[k] = -g_0_z_xzzzzz_yzzzz[k] * ab_x + g_0_z_xzzzzz_xyzzzz[k];

                g_0_z_xxzzzzz_zzzzz[k] = -g_0_z_xzzzzz_zzzzz[k] * ab_x + g_0_z_xzzzzz_xzzzzz[k];
            }

            /// Set up 1953-1974 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 1953 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 1954 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 1955 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 1956 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 1957 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 1958 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 1959 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 1960 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 1961 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 1962 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 1963 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 1964 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 1965 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 1966 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 1967 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 1968 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 1969 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 1970 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 1971 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 1972 * ccomps * dcomps);

            auto g_0_z_xyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 1973 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyyyyyy_xxxxx, g_0_z_xyyyyyy_xxxxy, g_0_z_xyyyyyy_xxxxz, g_0_z_xyyyyyy_xxxyy, g_0_z_xyyyyyy_xxxyz, g_0_z_xyyyyyy_xxxzz, g_0_z_xyyyyyy_xxyyy, g_0_z_xyyyyyy_xxyyz, g_0_z_xyyyyyy_xxyzz, g_0_z_xyyyyyy_xxzzz, g_0_z_xyyyyyy_xyyyy, g_0_z_xyyyyyy_xyyyz, g_0_z_xyyyyyy_xyyzz, g_0_z_xyyyyyy_xyzzz, g_0_z_xyyyyyy_xzzzz, g_0_z_xyyyyyy_yyyyy, g_0_z_xyyyyyy_yyyyz, g_0_z_xyyyyyy_yyyzz, g_0_z_xyyyyyy_yyzzz, g_0_z_xyyyyyy_yzzzz, g_0_z_xyyyyyy_zzzzz, g_0_z_yyyyyy_xxxxx, g_0_z_yyyyyy_xxxxxx, g_0_z_yyyyyy_xxxxxy, g_0_z_yyyyyy_xxxxxz, g_0_z_yyyyyy_xxxxy, g_0_z_yyyyyy_xxxxyy, g_0_z_yyyyyy_xxxxyz, g_0_z_yyyyyy_xxxxz, g_0_z_yyyyyy_xxxxzz, g_0_z_yyyyyy_xxxyy, g_0_z_yyyyyy_xxxyyy, g_0_z_yyyyyy_xxxyyz, g_0_z_yyyyyy_xxxyz, g_0_z_yyyyyy_xxxyzz, g_0_z_yyyyyy_xxxzz, g_0_z_yyyyyy_xxxzzz, g_0_z_yyyyyy_xxyyy, g_0_z_yyyyyy_xxyyyy, g_0_z_yyyyyy_xxyyyz, g_0_z_yyyyyy_xxyyz, g_0_z_yyyyyy_xxyyzz, g_0_z_yyyyyy_xxyzz, g_0_z_yyyyyy_xxyzzz, g_0_z_yyyyyy_xxzzz, g_0_z_yyyyyy_xxzzzz, g_0_z_yyyyyy_xyyyy, g_0_z_yyyyyy_xyyyyy, g_0_z_yyyyyy_xyyyyz, g_0_z_yyyyyy_xyyyz, g_0_z_yyyyyy_xyyyzz, g_0_z_yyyyyy_xyyzz, g_0_z_yyyyyy_xyyzzz, g_0_z_yyyyyy_xyzzz, g_0_z_yyyyyy_xyzzzz, g_0_z_yyyyyy_xzzzz, g_0_z_yyyyyy_xzzzzz, g_0_z_yyyyyy_yyyyy, g_0_z_yyyyyy_yyyyz, g_0_z_yyyyyy_yyyzz, g_0_z_yyyyyy_yyzzz, g_0_z_yyyyyy_yzzzz, g_0_z_yyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyyyyyy_xxxxx[k] = -g_0_z_yyyyyy_xxxxx[k] * ab_x + g_0_z_yyyyyy_xxxxxx[k];

                g_0_z_xyyyyyy_xxxxy[k] = -g_0_z_yyyyyy_xxxxy[k] * ab_x + g_0_z_yyyyyy_xxxxxy[k];

                g_0_z_xyyyyyy_xxxxz[k] = -g_0_z_yyyyyy_xxxxz[k] * ab_x + g_0_z_yyyyyy_xxxxxz[k];

                g_0_z_xyyyyyy_xxxyy[k] = -g_0_z_yyyyyy_xxxyy[k] * ab_x + g_0_z_yyyyyy_xxxxyy[k];

                g_0_z_xyyyyyy_xxxyz[k] = -g_0_z_yyyyyy_xxxyz[k] * ab_x + g_0_z_yyyyyy_xxxxyz[k];

                g_0_z_xyyyyyy_xxxzz[k] = -g_0_z_yyyyyy_xxxzz[k] * ab_x + g_0_z_yyyyyy_xxxxzz[k];

                g_0_z_xyyyyyy_xxyyy[k] = -g_0_z_yyyyyy_xxyyy[k] * ab_x + g_0_z_yyyyyy_xxxyyy[k];

                g_0_z_xyyyyyy_xxyyz[k] = -g_0_z_yyyyyy_xxyyz[k] * ab_x + g_0_z_yyyyyy_xxxyyz[k];

                g_0_z_xyyyyyy_xxyzz[k] = -g_0_z_yyyyyy_xxyzz[k] * ab_x + g_0_z_yyyyyy_xxxyzz[k];

                g_0_z_xyyyyyy_xxzzz[k] = -g_0_z_yyyyyy_xxzzz[k] * ab_x + g_0_z_yyyyyy_xxxzzz[k];

                g_0_z_xyyyyyy_xyyyy[k] = -g_0_z_yyyyyy_xyyyy[k] * ab_x + g_0_z_yyyyyy_xxyyyy[k];

                g_0_z_xyyyyyy_xyyyz[k] = -g_0_z_yyyyyy_xyyyz[k] * ab_x + g_0_z_yyyyyy_xxyyyz[k];

                g_0_z_xyyyyyy_xyyzz[k] = -g_0_z_yyyyyy_xyyzz[k] * ab_x + g_0_z_yyyyyy_xxyyzz[k];

                g_0_z_xyyyyyy_xyzzz[k] = -g_0_z_yyyyyy_xyzzz[k] * ab_x + g_0_z_yyyyyy_xxyzzz[k];

                g_0_z_xyyyyyy_xzzzz[k] = -g_0_z_yyyyyy_xzzzz[k] * ab_x + g_0_z_yyyyyy_xxzzzz[k];

                g_0_z_xyyyyyy_yyyyy[k] = -g_0_z_yyyyyy_yyyyy[k] * ab_x + g_0_z_yyyyyy_xyyyyy[k];

                g_0_z_xyyyyyy_yyyyz[k] = -g_0_z_yyyyyy_yyyyz[k] * ab_x + g_0_z_yyyyyy_xyyyyz[k];

                g_0_z_xyyyyyy_yyyzz[k] = -g_0_z_yyyyyy_yyyzz[k] * ab_x + g_0_z_yyyyyy_xyyyzz[k];

                g_0_z_xyyyyyy_yyzzz[k] = -g_0_z_yyyyyy_yyzzz[k] * ab_x + g_0_z_yyyyyy_xyyzzz[k];

                g_0_z_xyyyyyy_yzzzz[k] = -g_0_z_yyyyyy_yzzzz[k] * ab_x + g_0_z_yyyyyy_xyzzzz[k];

                g_0_z_xyyyyyy_zzzzz[k] = -g_0_z_yyyyyy_zzzzz[k] * ab_x + g_0_z_yyyyyy_xzzzzz[k];
            }

            /// Set up 1974-1995 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 1974 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 1975 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 1976 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 1977 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 1978 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 1979 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 1980 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 1981 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 1982 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 1983 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 1984 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 1985 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 1986 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 1987 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 1988 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 1989 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 1990 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 1991 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 1992 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 1993 * ccomps * dcomps);

            auto g_0_z_xyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 1994 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyyyyyz_xxxxx, g_0_z_xyyyyyz_xxxxy, g_0_z_xyyyyyz_xxxxz, g_0_z_xyyyyyz_xxxyy, g_0_z_xyyyyyz_xxxyz, g_0_z_xyyyyyz_xxxzz, g_0_z_xyyyyyz_xxyyy, g_0_z_xyyyyyz_xxyyz, g_0_z_xyyyyyz_xxyzz, g_0_z_xyyyyyz_xxzzz, g_0_z_xyyyyyz_xyyyy, g_0_z_xyyyyyz_xyyyz, g_0_z_xyyyyyz_xyyzz, g_0_z_xyyyyyz_xyzzz, g_0_z_xyyyyyz_xzzzz, g_0_z_xyyyyyz_yyyyy, g_0_z_xyyyyyz_yyyyz, g_0_z_xyyyyyz_yyyzz, g_0_z_xyyyyyz_yyzzz, g_0_z_xyyyyyz_yzzzz, g_0_z_xyyyyyz_zzzzz, g_0_z_yyyyyz_xxxxx, g_0_z_yyyyyz_xxxxxx, g_0_z_yyyyyz_xxxxxy, g_0_z_yyyyyz_xxxxxz, g_0_z_yyyyyz_xxxxy, g_0_z_yyyyyz_xxxxyy, g_0_z_yyyyyz_xxxxyz, g_0_z_yyyyyz_xxxxz, g_0_z_yyyyyz_xxxxzz, g_0_z_yyyyyz_xxxyy, g_0_z_yyyyyz_xxxyyy, g_0_z_yyyyyz_xxxyyz, g_0_z_yyyyyz_xxxyz, g_0_z_yyyyyz_xxxyzz, g_0_z_yyyyyz_xxxzz, g_0_z_yyyyyz_xxxzzz, g_0_z_yyyyyz_xxyyy, g_0_z_yyyyyz_xxyyyy, g_0_z_yyyyyz_xxyyyz, g_0_z_yyyyyz_xxyyz, g_0_z_yyyyyz_xxyyzz, g_0_z_yyyyyz_xxyzz, g_0_z_yyyyyz_xxyzzz, g_0_z_yyyyyz_xxzzz, g_0_z_yyyyyz_xxzzzz, g_0_z_yyyyyz_xyyyy, g_0_z_yyyyyz_xyyyyy, g_0_z_yyyyyz_xyyyyz, g_0_z_yyyyyz_xyyyz, g_0_z_yyyyyz_xyyyzz, g_0_z_yyyyyz_xyyzz, g_0_z_yyyyyz_xyyzzz, g_0_z_yyyyyz_xyzzz, g_0_z_yyyyyz_xyzzzz, g_0_z_yyyyyz_xzzzz, g_0_z_yyyyyz_xzzzzz, g_0_z_yyyyyz_yyyyy, g_0_z_yyyyyz_yyyyz, g_0_z_yyyyyz_yyyzz, g_0_z_yyyyyz_yyzzz, g_0_z_yyyyyz_yzzzz, g_0_z_yyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyyyyyz_xxxxx[k] = -g_0_z_yyyyyz_xxxxx[k] * ab_x + g_0_z_yyyyyz_xxxxxx[k];

                g_0_z_xyyyyyz_xxxxy[k] = -g_0_z_yyyyyz_xxxxy[k] * ab_x + g_0_z_yyyyyz_xxxxxy[k];

                g_0_z_xyyyyyz_xxxxz[k] = -g_0_z_yyyyyz_xxxxz[k] * ab_x + g_0_z_yyyyyz_xxxxxz[k];

                g_0_z_xyyyyyz_xxxyy[k] = -g_0_z_yyyyyz_xxxyy[k] * ab_x + g_0_z_yyyyyz_xxxxyy[k];

                g_0_z_xyyyyyz_xxxyz[k] = -g_0_z_yyyyyz_xxxyz[k] * ab_x + g_0_z_yyyyyz_xxxxyz[k];

                g_0_z_xyyyyyz_xxxzz[k] = -g_0_z_yyyyyz_xxxzz[k] * ab_x + g_0_z_yyyyyz_xxxxzz[k];

                g_0_z_xyyyyyz_xxyyy[k] = -g_0_z_yyyyyz_xxyyy[k] * ab_x + g_0_z_yyyyyz_xxxyyy[k];

                g_0_z_xyyyyyz_xxyyz[k] = -g_0_z_yyyyyz_xxyyz[k] * ab_x + g_0_z_yyyyyz_xxxyyz[k];

                g_0_z_xyyyyyz_xxyzz[k] = -g_0_z_yyyyyz_xxyzz[k] * ab_x + g_0_z_yyyyyz_xxxyzz[k];

                g_0_z_xyyyyyz_xxzzz[k] = -g_0_z_yyyyyz_xxzzz[k] * ab_x + g_0_z_yyyyyz_xxxzzz[k];

                g_0_z_xyyyyyz_xyyyy[k] = -g_0_z_yyyyyz_xyyyy[k] * ab_x + g_0_z_yyyyyz_xxyyyy[k];

                g_0_z_xyyyyyz_xyyyz[k] = -g_0_z_yyyyyz_xyyyz[k] * ab_x + g_0_z_yyyyyz_xxyyyz[k];

                g_0_z_xyyyyyz_xyyzz[k] = -g_0_z_yyyyyz_xyyzz[k] * ab_x + g_0_z_yyyyyz_xxyyzz[k];

                g_0_z_xyyyyyz_xyzzz[k] = -g_0_z_yyyyyz_xyzzz[k] * ab_x + g_0_z_yyyyyz_xxyzzz[k];

                g_0_z_xyyyyyz_xzzzz[k] = -g_0_z_yyyyyz_xzzzz[k] * ab_x + g_0_z_yyyyyz_xxzzzz[k];

                g_0_z_xyyyyyz_yyyyy[k] = -g_0_z_yyyyyz_yyyyy[k] * ab_x + g_0_z_yyyyyz_xyyyyy[k];

                g_0_z_xyyyyyz_yyyyz[k] = -g_0_z_yyyyyz_yyyyz[k] * ab_x + g_0_z_yyyyyz_xyyyyz[k];

                g_0_z_xyyyyyz_yyyzz[k] = -g_0_z_yyyyyz_yyyzz[k] * ab_x + g_0_z_yyyyyz_xyyyzz[k];

                g_0_z_xyyyyyz_yyzzz[k] = -g_0_z_yyyyyz_yyzzz[k] * ab_x + g_0_z_yyyyyz_xyyzzz[k];

                g_0_z_xyyyyyz_yzzzz[k] = -g_0_z_yyyyyz_yzzzz[k] * ab_x + g_0_z_yyyyyz_xyzzzz[k];

                g_0_z_xyyyyyz_zzzzz[k] = -g_0_z_yyyyyz_zzzzz[k] * ab_x + g_0_z_yyyyyz_xzzzzz[k];
            }

            /// Set up 1995-2016 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 1995 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 1996 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 1997 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 1998 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 1999 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 2000 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 2001 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 2002 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 2003 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 2004 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 2005 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 2006 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 2007 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 2008 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 2009 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 2010 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 2011 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 2012 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 2013 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 2014 * ccomps * dcomps);

            auto g_0_z_xyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 2015 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyyyyzz_xxxxx, g_0_z_xyyyyzz_xxxxy, g_0_z_xyyyyzz_xxxxz, g_0_z_xyyyyzz_xxxyy, g_0_z_xyyyyzz_xxxyz, g_0_z_xyyyyzz_xxxzz, g_0_z_xyyyyzz_xxyyy, g_0_z_xyyyyzz_xxyyz, g_0_z_xyyyyzz_xxyzz, g_0_z_xyyyyzz_xxzzz, g_0_z_xyyyyzz_xyyyy, g_0_z_xyyyyzz_xyyyz, g_0_z_xyyyyzz_xyyzz, g_0_z_xyyyyzz_xyzzz, g_0_z_xyyyyzz_xzzzz, g_0_z_xyyyyzz_yyyyy, g_0_z_xyyyyzz_yyyyz, g_0_z_xyyyyzz_yyyzz, g_0_z_xyyyyzz_yyzzz, g_0_z_xyyyyzz_yzzzz, g_0_z_xyyyyzz_zzzzz, g_0_z_yyyyzz_xxxxx, g_0_z_yyyyzz_xxxxxx, g_0_z_yyyyzz_xxxxxy, g_0_z_yyyyzz_xxxxxz, g_0_z_yyyyzz_xxxxy, g_0_z_yyyyzz_xxxxyy, g_0_z_yyyyzz_xxxxyz, g_0_z_yyyyzz_xxxxz, g_0_z_yyyyzz_xxxxzz, g_0_z_yyyyzz_xxxyy, g_0_z_yyyyzz_xxxyyy, g_0_z_yyyyzz_xxxyyz, g_0_z_yyyyzz_xxxyz, g_0_z_yyyyzz_xxxyzz, g_0_z_yyyyzz_xxxzz, g_0_z_yyyyzz_xxxzzz, g_0_z_yyyyzz_xxyyy, g_0_z_yyyyzz_xxyyyy, g_0_z_yyyyzz_xxyyyz, g_0_z_yyyyzz_xxyyz, g_0_z_yyyyzz_xxyyzz, g_0_z_yyyyzz_xxyzz, g_0_z_yyyyzz_xxyzzz, g_0_z_yyyyzz_xxzzz, g_0_z_yyyyzz_xxzzzz, g_0_z_yyyyzz_xyyyy, g_0_z_yyyyzz_xyyyyy, g_0_z_yyyyzz_xyyyyz, g_0_z_yyyyzz_xyyyz, g_0_z_yyyyzz_xyyyzz, g_0_z_yyyyzz_xyyzz, g_0_z_yyyyzz_xyyzzz, g_0_z_yyyyzz_xyzzz, g_0_z_yyyyzz_xyzzzz, g_0_z_yyyyzz_xzzzz, g_0_z_yyyyzz_xzzzzz, g_0_z_yyyyzz_yyyyy, g_0_z_yyyyzz_yyyyz, g_0_z_yyyyzz_yyyzz, g_0_z_yyyyzz_yyzzz, g_0_z_yyyyzz_yzzzz, g_0_z_yyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyyyyzz_xxxxx[k] = -g_0_z_yyyyzz_xxxxx[k] * ab_x + g_0_z_yyyyzz_xxxxxx[k];

                g_0_z_xyyyyzz_xxxxy[k] = -g_0_z_yyyyzz_xxxxy[k] * ab_x + g_0_z_yyyyzz_xxxxxy[k];

                g_0_z_xyyyyzz_xxxxz[k] = -g_0_z_yyyyzz_xxxxz[k] * ab_x + g_0_z_yyyyzz_xxxxxz[k];

                g_0_z_xyyyyzz_xxxyy[k] = -g_0_z_yyyyzz_xxxyy[k] * ab_x + g_0_z_yyyyzz_xxxxyy[k];

                g_0_z_xyyyyzz_xxxyz[k] = -g_0_z_yyyyzz_xxxyz[k] * ab_x + g_0_z_yyyyzz_xxxxyz[k];

                g_0_z_xyyyyzz_xxxzz[k] = -g_0_z_yyyyzz_xxxzz[k] * ab_x + g_0_z_yyyyzz_xxxxzz[k];

                g_0_z_xyyyyzz_xxyyy[k] = -g_0_z_yyyyzz_xxyyy[k] * ab_x + g_0_z_yyyyzz_xxxyyy[k];

                g_0_z_xyyyyzz_xxyyz[k] = -g_0_z_yyyyzz_xxyyz[k] * ab_x + g_0_z_yyyyzz_xxxyyz[k];

                g_0_z_xyyyyzz_xxyzz[k] = -g_0_z_yyyyzz_xxyzz[k] * ab_x + g_0_z_yyyyzz_xxxyzz[k];

                g_0_z_xyyyyzz_xxzzz[k] = -g_0_z_yyyyzz_xxzzz[k] * ab_x + g_0_z_yyyyzz_xxxzzz[k];

                g_0_z_xyyyyzz_xyyyy[k] = -g_0_z_yyyyzz_xyyyy[k] * ab_x + g_0_z_yyyyzz_xxyyyy[k];

                g_0_z_xyyyyzz_xyyyz[k] = -g_0_z_yyyyzz_xyyyz[k] * ab_x + g_0_z_yyyyzz_xxyyyz[k];

                g_0_z_xyyyyzz_xyyzz[k] = -g_0_z_yyyyzz_xyyzz[k] * ab_x + g_0_z_yyyyzz_xxyyzz[k];

                g_0_z_xyyyyzz_xyzzz[k] = -g_0_z_yyyyzz_xyzzz[k] * ab_x + g_0_z_yyyyzz_xxyzzz[k];

                g_0_z_xyyyyzz_xzzzz[k] = -g_0_z_yyyyzz_xzzzz[k] * ab_x + g_0_z_yyyyzz_xxzzzz[k];

                g_0_z_xyyyyzz_yyyyy[k] = -g_0_z_yyyyzz_yyyyy[k] * ab_x + g_0_z_yyyyzz_xyyyyy[k];

                g_0_z_xyyyyzz_yyyyz[k] = -g_0_z_yyyyzz_yyyyz[k] * ab_x + g_0_z_yyyyzz_xyyyyz[k];

                g_0_z_xyyyyzz_yyyzz[k] = -g_0_z_yyyyzz_yyyzz[k] * ab_x + g_0_z_yyyyzz_xyyyzz[k];

                g_0_z_xyyyyzz_yyzzz[k] = -g_0_z_yyyyzz_yyzzz[k] * ab_x + g_0_z_yyyyzz_xyyzzz[k];

                g_0_z_xyyyyzz_yzzzz[k] = -g_0_z_yyyyzz_yzzzz[k] * ab_x + g_0_z_yyyyzz_xyzzzz[k];

                g_0_z_xyyyyzz_zzzzz[k] = -g_0_z_yyyyzz_zzzzz[k] * ab_x + g_0_z_yyyyzz_xzzzzz[k];
            }

            /// Set up 2016-2037 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2016 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2017 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2018 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2019 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2020 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2021 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2022 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2023 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2024 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2025 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2026 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2027 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2028 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2029 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2030 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2031 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2032 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2033 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2034 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2035 * ccomps * dcomps);

            auto g_0_z_xyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2036 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyyyzzz_xxxxx, g_0_z_xyyyzzz_xxxxy, g_0_z_xyyyzzz_xxxxz, g_0_z_xyyyzzz_xxxyy, g_0_z_xyyyzzz_xxxyz, g_0_z_xyyyzzz_xxxzz, g_0_z_xyyyzzz_xxyyy, g_0_z_xyyyzzz_xxyyz, g_0_z_xyyyzzz_xxyzz, g_0_z_xyyyzzz_xxzzz, g_0_z_xyyyzzz_xyyyy, g_0_z_xyyyzzz_xyyyz, g_0_z_xyyyzzz_xyyzz, g_0_z_xyyyzzz_xyzzz, g_0_z_xyyyzzz_xzzzz, g_0_z_xyyyzzz_yyyyy, g_0_z_xyyyzzz_yyyyz, g_0_z_xyyyzzz_yyyzz, g_0_z_xyyyzzz_yyzzz, g_0_z_xyyyzzz_yzzzz, g_0_z_xyyyzzz_zzzzz, g_0_z_yyyzzz_xxxxx, g_0_z_yyyzzz_xxxxxx, g_0_z_yyyzzz_xxxxxy, g_0_z_yyyzzz_xxxxxz, g_0_z_yyyzzz_xxxxy, g_0_z_yyyzzz_xxxxyy, g_0_z_yyyzzz_xxxxyz, g_0_z_yyyzzz_xxxxz, g_0_z_yyyzzz_xxxxzz, g_0_z_yyyzzz_xxxyy, g_0_z_yyyzzz_xxxyyy, g_0_z_yyyzzz_xxxyyz, g_0_z_yyyzzz_xxxyz, g_0_z_yyyzzz_xxxyzz, g_0_z_yyyzzz_xxxzz, g_0_z_yyyzzz_xxxzzz, g_0_z_yyyzzz_xxyyy, g_0_z_yyyzzz_xxyyyy, g_0_z_yyyzzz_xxyyyz, g_0_z_yyyzzz_xxyyz, g_0_z_yyyzzz_xxyyzz, g_0_z_yyyzzz_xxyzz, g_0_z_yyyzzz_xxyzzz, g_0_z_yyyzzz_xxzzz, g_0_z_yyyzzz_xxzzzz, g_0_z_yyyzzz_xyyyy, g_0_z_yyyzzz_xyyyyy, g_0_z_yyyzzz_xyyyyz, g_0_z_yyyzzz_xyyyz, g_0_z_yyyzzz_xyyyzz, g_0_z_yyyzzz_xyyzz, g_0_z_yyyzzz_xyyzzz, g_0_z_yyyzzz_xyzzz, g_0_z_yyyzzz_xyzzzz, g_0_z_yyyzzz_xzzzz, g_0_z_yyyzzz_xzzzzz, g_0_z_yyyzzz_yyyyy, g_0_z_yyyzzz_yyyyz, g_0_z_yyyzzz_yyyzz, g_0_z_yyyzzz_yyzzz, g_0_z_yyyzzz_yzzzz, g_0_z_yyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyyyzzz_xxxxx[k] = -g_0_z_yyyzzz_xxxxx[k] * ab_x + g_0_z_yyyzzz_xxxxxx[k];

                g_0_z_xyyyzzz_xxxxy[k] = -g_0_z_yyyzzz_xxxxy[k] * ab_x + g_0_z_yyyzzz_xxxxxy[k];

                g_0_z_xyyyzzz_xxxxz[k] = -g_0_z_yyyzzz_xxxxz[k] * ab_x + g_0_z_yyyzzz_xxxxxz[k];

                g_0_z_xyyyzzz_xxxyy[k] = -g_0_z_yyyzzz_xxxyy[k] * ab_x + g_0_z_yyyzzz_xxxxyy[k];

                g_0_z_xyyyzzz_xxxyz[k] = -g_0_z_yyyzzz_xxxyz[k] * ab_x + g_0_z_yyyzzz_xxxxyz[k];

                g_0_z_xyyyzzz_xxxzz[k] = -g_0_z_yyyzzz_xxxzz[k] * ab_x + g_0_z_yyyzzz_xxxxzz[k];

                g_0_z_xyyyzzz_xxyyy[k] = -g_0_z_yyyzzz_xxyyy[k] * ab_x + g_0_z_yyyzzz_xxxyyy[k];

                g_0_z_xyyyzzz_xxyyz[k] = -g_0_z_yyyzzz_xxyyz[k] * ab_x + g_0_z_yyyzzz_xxxyyz[k];

                g_0_z_xyyyzzz_xxyzz[k] = -g_0_z_yyyzzz_xxyzz[k] * ab_x + g_0_z_yyyzzz_xxxyzz[k];

                g_0_z_xyyyzzz_xxzzz[k] = -g_0_z_yyyzzz_xxzzz[k] * ab_x + g_0_z_yyyzzz_xxxzzz[k];

                g_0_z_xyyyzzz_xyyyy[k] = -g_0_z_yyyzzz_xyyyy[k] * ab_x + g_0_z_yyyzzz_xxyyyy[k];

                g_0_z_xyyyzzz_xyyyz[k] = -g_0_z_yyyzzz_xyyyz[k] * ab_x + g_0_z_yyyzzz_xxyyyz[k];

                g_0_z_xyyyzzz_xyyzz[k] = -g_0_z_yyyzzz_xyyzz[k] * ab_x + g_0_z_yyyzzz_xxyyzz[k];

                g_0_z_xyyyzzz_xyzzz[k] = -g_0_z_yyyzzz_xyzzz[k] * ab_x + g_0_z_yyyzzz_xxyzzz[k];

                g_0_z_xyyyzzz_xzzzz[k] = -g_0_z_yyyzzz_xzzzz[k] * ab_x + g_0_z_yyyzzz_xxzzzz[k];

                g_0_z_xyyyzzz_yyyyy[k] = -g_0_z_yyyzzz_yyyyy[k] * ab_x + g_0_z_yyyzzz_xyyyyy[k];

                g_0_z_xyyyzzz_yyyyz[k] = -g_0_z_yyyzzz_yyyyz[k] * ab_x + g_0_z_yyyzzz_xyyyyz[k];

                g_0_z_xyyyzzz_yyyzz[k] = -g_0_z_yyyzzz_yyyzz[k] * ab_x + g_0_z_yyyzzz_xyyyzz[k];

                g_0_z_xyyyzzz_yyzzz[k] = -g_0_z_yyyzzz_yyzzz[k] * ab_x + g_0_z_yyyzzz_xyyzzz[k];

                g_0_z_xyyyzzz_yzzzz[k] = -g_0_z_yyyzzz_yzzzz[k] * ab_x + g_0_z_yyyzzz_xyzzzz[k];

                g_0_z_xyyyzzz_zzzzz[k] = -g_0_z_yyyzzz_zzzzz[k] * ab_x + g_0_z_yyyzzz_xzzzzz[k];
            }

            /// Set up 2037-2058 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2037 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2038 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2039 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2040 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2041 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2042 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2043 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2044 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2045 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2046 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2047 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2048 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2049 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2050 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2051 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2052 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2053 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2054 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2055 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2056 * ccomps * dcomps);

            auto g_0_z_xyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2057 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyyzzzz_xxxxx, g_0_z_xyyzzzz_xxxxy, g_0_z_xyyzzzz_xxxxz, g_0_z_xyyzzzz_xxxyy, g_0_z_xyyzzzz_xxxyz, g_0_z_xyyzzzz_xxxzz, g_0_z_xyyzzzz_xxyyy, g_0_z_xyyzzzz_xxyyz, g_0_z_xyyzzzz_xxyzz, g_0_z_xyyzzzz_xxzzz, g_0_z_xyyzzzz_xyyyy, g_0_z_xyyzzzz_xyyyz, g_0_z_xyyzzzz_xyyzz, g_0_z_xyyzzzz_xyzzz, g_0_z_xyyzzzz_xzzzz, g_0_z_xyyzzzz_yyyyy, g_0_z_xyyzzzz_yyyyz, g_0_z_xyyzzzz_yyyzz, g_0_z_xyyzzzz_yyzzz, g_0_z_xyyzzzz_yzzzz, g_0_z_xyyzzzz_zzzzz, g_0_z_yyzzzz_xxxxx, g_0_z_yyzzzz_xxxxxx, g_0_z_yyzzzz_xxxxxy, g_0_z_yyzzzz_xxxxxz, g_0_z_yyzzzz_xxxxy, g_0_z_yyzzzz_xxxxyy, g_0_z_yyzzzz_xxxxyz, g_0_z_yyzzzz_xxxxz, g_0_z_yyzzzz_xxxxzz, g_0_z_yyzzzz_xxxyy, g_0_z_yyzzzz_xxxyyy, g_0_z_yyzzzz_xxxyyz, g_0_z_yyzzzz_xxxyz, g_0_z_yyzzzz_xxxyzz, g_0_z_yyzzzz_xxxzz, g_0_z_yyzzzz_xxxzzz, g_0_z_yyzzzz_xxyyy, g_0_z_yyzzzz_xxyyyy, g_0_z_yyzzzz_xxyyyz, g_0_z_yyzzzz_xxyyz, g_0_z_yyzzzz_xxyyzz, g_0_z_yyzzzz_xxyzz, g_0_z_yyzzzz_xxyzzz, g_0_z_yyzzzz_xxzzz, g_0_z_yyzzzz_xxzzzz, g_0_z_yyzzzz_xyyyy, g_0_z_yyzzzz_xyyyyy, g_0_z_yyzzzz_xyyyyz, g_0_z_yyzzzz_xyyyz, g_0_z_yyzzzz_xyyyzz, g_0_z_yyzzzz_xyyzz, g_0_z_yyzzzz_xyyzzz, g_0_z_yyzzzz_xyzzz, g_0_z_yyzzzz_xyzzzz, g_0_z_yyzzzz_xzzzz, g_0_z_yyzzzz_xzzzzz, g_0_z_yyzzzz_yyyyy, g_0_z_yyzzzz_yyyyz, g_0_z_yyzzzz_yyyzz, g_0_z_yyzzzz_yyzzz, g_0_z_yyzzzz_yzzzz, g_0_z_yyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyyzzzz_xxxxx[k] = -g_0_z_yyzzzz_xxxxx[k] * ab_x + g_0_z_yyzzzz_xxxxxx[k];

                g_0_z_xyyzzzz_xxxxy[k] = -g_0_z_yyzzzz_xxxxy[k] * ab_x + g_0_z_yyzzzz_xxxxxy[k];

                g_0_z_xyyzzzz_xxxxz[k] = -g_0_z_yyzzzz_xxxxz[k] * ab_x + g_0_z_yyzzzz_xxxxxz[k];

                g_0_z_xyyzzzz_xxxyy[k] = -g_0_z_yyzzzz_xxxyy[k] * ab_x + g_0_z_yyzzzz_xxxxyy[k];

                g_0_z_xyyzzzz_xxxyz[k] = -g_0_z_yyzzzz_xxxyz[k] * ab_x + g_0_z_yyzzzz_xxxxyz[k];

                g_0_z_xyyzzzz_xxxzz[k] = -g_0_z_yyzzzz_xxxzz[k] * ab_x + g_0_z_yyzzzz_xxxxzz[k];

                g_0_z_xyyzzzz_xxyyy[k] = -g_0_z_yyzzzz_xxyyy[k] * ab_x + g_0_z_yyzzzz_xxxyyy[k];

                g_0_z_xyyzzzz_xxyyz[k] = -g_0_z_yyzzzz_xxyyz[k] * ab_x + g_0_z_yyzzzz_xxxyyz[k];

                g_0_z_xyyzzzz_xxyzz[k] = -g_0_z_yyzzzz_xxyzz[k] * ab_x + g_0_z_yyzzzz_xxxyzz[k];

                g_0_z_xyyzzzz_xxzzz[k] = -g_0_z_yyzzzz_xxzzz[k] * ab_x + g_0_z_yyzzzz_xxxzzz[k];

                g_0_z_xyyzzzz_xyyyy[k] = -g_0_z_yyzzzz_xyyyy[k] * ab_x + g_0_z_yyzzzz_xxyyyy[k];

                g_0_z_xyyzzzz_xyyyz[k] = -g_0_z_yyzzzz_xyyyz[k] * ab_x + g_0_z_yyzzzz_xxyyyz[k];

                g_0_z_xyyzzzz_xyyzz[k] = -g_0_z_yyzzzz_xyyzz[k] * ab_x + g_0_z_yyzzzz_xxyyzz[k];

                g_0_z_xyyzzzz_xyzzz[k] = -g_0_z_yyzzzz_xyzzz[k] * ab_x + g_0_z_yyzzzz_xxyzzz[k];

                g_0_z_xyyzzzz_xzzzz[k] = -g_0_z_yyzzzz_xzzzz[k] * ab_x + g_0_z_yyzzzz_xxzzzz[k];

                g_0_z_xyyzzzz_yyyyy[k] = -g_0_z_yyzzzz_yyyyy[k] * ab_x + g_0_z_yyzzzz_xyyyyy[k];

                g_0_z_xyyzzzz_yyyyz[k] = -g_0_z_yyzzzz_yyyyz[k] * ab_x + g_0_z_yyzzzz_xyyyyz[k];

                g_0_z_xyyzzzz_yyyzz[k] = -g_0_z_yyzzzz_yyyzz[k] * ab_x + g_0_z_yyzzzz_xyyyzz[k];

                g_0_z_xyyzzzz_yyzzz[k] = -g_0_z_yyzzzz_yyzzz[k] * ab_x + g_0_z_yyzzzz_xyyzzz[k];

                g_0_z_xyyzzzz_yzzzz[k] = -g_0_z_yyzzzz_yzzzz[k] * ab_x + g_0_z_yyzzzz_xyzzzz[k];

                g_0_z_xyyzzzz_zzzzz[k] = -g_0_z_yyzzzz_zzzzz[k] * ab_x + g_0_z_yyzzzz_xzzzzz[k];
            }

            /// Set up 2058-2079 components of targeted buffer : cbuffer.data(

            auto g_0_z_xyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2058 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2059 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2060 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2061 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2062 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2063 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2064 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2065 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2066 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2067 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2068 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2069 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2070 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2071 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2072 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2073 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2074 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2075 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2076 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2077 * ccomps * dcomps);

            auto g_0_z_xyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2078 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xyzzzzz_xxxxx, g_0_z_xyzzzzz_xxxxy, g_0_z_xyzzzzz_xxxxz, g_0_z_xyzzzzz_xxxyy, g_0_z_xyzzzzz_xxxyz, g_0_z_xyzzzzz_xxxzz, g_0_z_xyzzzzz_xxyyy, g_0_z_xyzzzzz_xxyyz, g_0_z_xyzzzzz_xxyzz, g_0_z_xyzzzzz_xxzzz, g_0_z_xyzzzzz_xyyyy, g_0_z_xyzzzzz_xyyyz, g_0_z_xyzzzzz_xyyzz, g_0_z_xyzzzzz_xyzzz, g_0_z_xyzzzzz_xzzzz, g_0_z_xyzzzzz_yyyyy, g_0_z_xyzzzzz_yyyyz, g_0_z_xyzzzzz_yyyzz, g_0_z_xyzzzzz_yyzzz, g_0_z_xyzzzzz_yzzzz, g_0_z_xyzzzzz_zzzzz, g_0_z_yzzzzz_xxxxx, g_0_z_yzzzzz_xxxxxx, g_0_z_yzzzzz_xxxxxy, g_0_z_yzzzzz_xxxxxz, g_0_z_yzzzzz_xxxxy, g_0_z_yzzzzz_xxxxyy, g_0_z_yzzzzz_xxxxyz, g_0_z_yzzzzz_xxxxz, g_0_z_yzzzzz_xxxxzz, g_0_z_yzzzzz_xxxyy, g_0_z_yzzzzz_xxxyyy, g_0_z_yzzzzz_xxxyyz, g_0_z_yzzzzz_xxxyz, g_0_z_yzzzzz_xxxyzz, g_0_z_yzzzzz_xxxzz, g_0_z_yzzzzz_xxxzzz, g_0_z_yzzzzz_xxyyy, g_0_z_yzzzzz_xxyyyy, g_0_z_yzzzzz_xxyyyz, g_0_z_yzzzzz_xxyyz, g_0_z_yzzzzz_xxyyzz, g_0_z_yzzzzz_xxyzz, g_0_z_yzzzzz_xxyzzz, g_0_z_yzzzzz_xxzzz, g_0_z_yzzzzz_xxzzzz, g_0_z_yzzzzz_xyyyy, g_0_z_yzzzzz_xyyyyy, g_0_z_yzzzzz_xyyyyz, g_0_z_yzzzzz_xyyyz, g_0_z_yzzzzz_xyyyzz, g_0_z_yzzzzz_xyyzz, g_0_z_yzzzzz_xyyzzz, g_0_z_yzzzzz_xyzzz, g_0_z_yzzzzz_xyzzzz, g_0_z_yzzzzz_xzzzz, g_0_z_yzzzzz_xzzzzz, g_0_z_yzzzzz_yyyyy, g_0_z_yzzzzz_yyyyz, g_0_z_yzzzzz_yyyzz, g_0_z_yzzzzz_yyzzz, g_0_z_yzzzzz_yzzzz, g_0_z_yzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xyzzzzz_xxxxx[k] = -g_0_z_yzzzzz_xxxxx[k] * ab_x + g_0_z_yzzzzz_xxxxxx[k];

                g_0_z_xyzzzzz_xxxxy[k] = -g_0_z_yzzzzz_xxxxy[k] * ab_x + g_0_z_yzzzzz_xxxxxy[k];

                g_0_z_xyzzzzz_xxxxz[k] = -g_0_z_yzzzzz_xxxxz[k] * ab_x + g_0_z_yzzzzz_xxxxxz[k];

                g_0_z_xyzzzzz_xxxyy[k] = -g_0_z_yzzzzz_xxxyy[k] * ab_x + g_0_z_yzzzzz_xxxxyy[k];

                g_0_z_xyzzzzz_xxxyz[k] = -g_0_z_yzzzzz_xxxyz[k] * ab_x + g_0_z_yzzzzz_xxxxyz[k];

                g_0_z_xyzzzzz_xxxzz[k] = -g_0_z_yzzzzz_xxxzz[k] * ab_x + g_0_z_yzzzzz_xxxxzz[k];

                g_0_z_xyzzzzz_xxyyy[k] = -g_0_z_yzzzzz_xxyyy[k] * ab_x + g_0_z_yzzzzz_xxxyyy[k];

                g_0_z_xyzzzzz_xxyyz[k] = -g_0_z_yzzzzz_xxyyz[k] * ab_x + g_0_z_yzzzzz_xxxyyz[k];

                g_0_z_xyzzzzz_xxyzz[k] = -g_0_z_yzzzzz_xxyzz[k] * ab_x + g_0_z_yzzzzz_xxxyzz[k];

                g_0_z_xyzzzzz_xxzzz[k] = -g_0_z_yzzzzz_xxzzz[k] * ab_x + g_0_z_yzzzzz_xxxzzz[k];

                g_0_z_xyzzzzz_xyyyy[k] = -g_0_z_yzzzzz_xyyyy[k] * ab_x + g_0_z_yzzzzz_xxyyyy[k];

                g_0_z_xyzzzzz_xyyyz[k] = -g_0_z_yzzzzz_xyyyz[k] * ab_x + g_0_z_yzzzzz_xxyyyz[k];

                g_0_z_xyzzzzz_xyyzz[k] = -g_0_z_yzzzzz_xyyzz[k] * ab_x + g_0_z_yzzzzz_xxyyzz[k];

                g_0_z_xyzzzzz_xyzzz[k] = -g_0_z_yzzzzz_xyzzz[k] * ab_x + g_0_z_yzzzzz_xxyzzz[k];

                g_0_z_xyzzzzz_xzzzz[k] = -g_0_z_yzzzzz_xzzzz[k] * ab_x + g_0_z_yzzzzz_xxzzzz[k];

                g_0_z_xyzzzzz_yyyyy[k] = -g_0_z_yzzzzz_yyyyy[k] * ab_x + g_0_z_yzzzzz_xyyyyy[k];

                g_0_z_xyzzzzz_yyyyz[k] = -g_0_z_yzzzzz_yyyyz[k] * ab_x + g_0_z_yzzzzz_xyyyyz[k];

                g_0_z_xyzzzzz_yyyzz[k] = -g_0_z_yzzzzz_yyyzz[k] * ab_x + g_0_z_yzzzzz_xyyyzz[k];

                g_0_z_xyzzzzz_yyzzz[k] = -g_0_z_yzzzzz_yyzzz[k] * ab_x + g_0_z_yzzzzz_xyyzzz[k];

                g_0_z_xyzzzzz_yzzzz[k] = -g_0_z_yzzzzz_yzzzz[k] * ab_x + g_0_z_yzzzzz_xyzzzz[k];

                g_0_z_xyzzzzz_zzzzz[k] = -g_0_z_yzzzzz_zzzzz[k] * ab_x + g_0_z_yzzzzz_xzzzzz[k];
            }

            /// Set up 2079-2100 components of targeted buffer : cbuffer.data(

            auto g_0_z_xzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2079 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2080 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2081 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2082 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2083 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2084 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2085 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2086 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2087 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2088 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2089 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2090 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2091 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2092 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2093 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2094 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2095 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2096 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2097 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2098 * ccomps * dcomps);

            auto g_0_z_xzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2099 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_xzzzzzz_xxxxx, g_0_z_xzzzzzz_xxxxy, g_0_z_xzzzzzz_xxxxz, g_0_z_xzzzzzz_xxxyy, g_0_z_xzzzzzz_xxxyz, g_0_z_xzzzzzz_xxxzz, g_0_z_xzzzzzz_xxyyy, g_0_z_xzzzzzz_xxyyz, g_0_z_xzzzzzz_xxyzz, g_0_z_xzzzzzz_xxzzz, g_0_z_xzzzzzz_xyyyy, g_0_z_xzzzzzz_xyyyz, g_0_z_xzzzzzz_xyyzz, g_0_z_xzzzzzz_xyzzz, g_0_z_xzzzzzz_xzzzz, g_0_z_xzzzzzz_yyyyy, g_0_z_xzzzzzz_yyyyz, g_0_z_xzzzzzz_yyyzz, g_0_z_xzzzzzz_yyzzz, g_0_z_xzzzzzz_yzzzz, g_0_z_xzzzzzz_zzzzz, g_0_z_zzzzzz_xxxxx, g_0_z_zzzzzz_xxxxxx, g_0_z_zzzzzz_xxxxxy, g_0_z_zzzzzz_xxxxxz, g_0_z_zzzzzz_xxxxy, g_0_z_zzzzzz_xxxxyy, g_0_z_zzzzzz_xxxxyz, g_0_z_zzzzzz_xxxxz, g_0_z_zzzzzz_xxxxzz, g_0_z_zzzzzz_xxxyy, g_0_z_zzzzzz_xxxyyy, g_0_z_zzzzzz_xxxyyz, g_0_z_zzzzzz_xxxyz, g_0_z_zzzzzz_xxxyzz, g_0_z_zzzzzz_xxxzz, g_0_z_zzzzzz_xxxzzz, g_0_z_zzzzzz_xxyyy, g_0_z_zzzzzz_xxyyyy, g_0_z_zzzzzz_xxyyyz, g_0_z_zzzzzz_xxyyz, g_0_z_zzzzzz_xxyyzz, g_0_z_zzzzzz_xxyzz, g_0_z_zzzzzz_xxyzzz, g_0_z_zzzzzz_xxzzz, g_0_z_zzzzzz_xxzzzz, g_0_z_zzzzzz_xyyyy, g_0_z_zzzzzz_xyyyyy, g_0_z_zzzzzz_xyyyyz, g_0_z_zzzzzz_xyyyz, g_0_z_zzzzzz_xyyyzz, g_0_z_zzzzzz_xyyzz, g_0_z_zzzzzz_xyyzzz, g_0_z_zzzzzz_xyzzz, g_0_z_zzzzzz_xyzzzz, g_0_z_zzzzzz_xzzzz, g_0_z_zzzzzz_xzzzzz, g_0_z_zzzzzz_yyyyy, g_0_z_zzzzzz_yyyyz, g_0_z_zzzzzz_yyyzz, g_0_z_zzzzzz_yyzzz, g_0_z_zzzzzz_yzzzz, g_0_z_zzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_xzzzzzz_xxxxx[k] = -g_0_z_zzzzzz_xxxxx[k] * ab_x + g_0_z_zzzzzz_xxxxxx[k];

                g_0_z_xzzzzzz_xxxxy[k] = -g_0_z_zzzzzz_xxxxy[k] * ab_x + g_0_z_zzzzzz_xxxxxy[k];

                g_0_z_xzzzzzz_xxxxz[k] = -g_0_z_zzzzzz_xxxxz[k] * ab_x + g_0_z_zzzzzz_xxxxxz[k];

                g_0_z_xzzzzzz_xxxyy[k] = -g_0_z_zzzzzz_xxxyy[k] * ab_x + g_0_z_zzzzzz_xxxxyy[k];

                g_0_z_xzzzzzz_xxxyz[k] = -g_0_z_zzzzzz_xxxyz[k] * ab_x + g_0_z_zzzzzz_xxxxyz[k];

                g_0_z_xzzzzzz_xxxzz[k] = -g_0_z_zzzzzz_xxxzz[k] * ab_x + g_0_z_zzzzzz_xxxxzz[k];

                g_0_z_xzzzzzz_xxyyy[k] = -g_0_z_zzzzzz_xxyyy[k] * ab_x + g_0_z_zzzzzz_xxxyyy[k];

                g_0_z_xzzzzzz_xxyyz[k] = -g_0_z_zzzzzz_xxyyz[k] * ab_x + g_0_z_zzzzzz_xxxyyz[k];

                g_0_z_xzzzzzz_xxyzz[k] = -g_0_z_zzzzzz_xxyzz[k] * ab_x + g_0_z_zzzzzz_xxxyzz[k];

                g_0_z_xzzzzzz_xxzzz[k] = -g_0_z_zzzzzz_xxzzz[k] * ab_x + g_0_z_zzzzzz_xxxzzz[k];

                g_0_z_xzzzzzz_xyyyy[k] = -g_0_z_zzzzzz_xyyyy[k] * ab_x + g_0_z_zzzzzz_xxyyyy[k];

                g_0_z_xzzzzzz_xyyyz[k] = -g_0_z_zzzzzz_xyyyz[k] * ab_x + g_0_z_zzzzzz_xxyyyz[k];

                g_0_z_xzzzzzz_xyyzz[k] = -g_0_z_zzzzzz_xyyzz[k] * ab_x + g_0_z_zzzzzz_xxyyzz[k];

                g_0_z_xzzzzzz_xyzzz[k] = -g_0_z_zzzzzz_xyzzz[k] * ab_x + g_0_z_zzzzzz_xxyzzz[k];

                g_0_z_xzzzzzz_xzzzz[k] = -g_0_z_zzzzzz_xzzzz[k] * ab_x + g_0_z_zzzzzz_xxzzzz[k];

                g_0_z_xzzzzzz_yyyyy[k] = -g_0_z_zzzzzz_yyyyy[k] * ab_x + g_0_z_zzzzzz_xyyyyy[k];

                g_0_z_xzzzzzz_yyyyz[k] = -g_0_z_zzzzzz_yyyyz[k] * ab_x + g_0_z_zzzzzz_xyyyyz[k];

                g_0_z_xzzzzzz_yyyzz[k] = -g_0_z_zzzzzz_yyyzz[k] * ab_x + g_0_z_zzzzzz_xyyyzz[k];

                g_0_z_xzzzzzz_yyzzz[k] = -g_0_z_zzzzzz_yyzzz[k] * ab_x + g_0_z_zzzzzz_xyyzzz[k];

                g_0_z_xzzzzzz_yzzzz[k] = -g_0_z_zzzzzz_yzzzz[k] * ab_x + g_0_z_zzzzzz_xyzzzz[k];

                g_0_z_xzzzzzz_zzzzz[k] = -g_0_z_zzzzzz_zzzzz[k] * ab_x + g_0_z_zzzzzz_xzzzzz[k];
            }

            /// Set up 2100-2121 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyyyyyy_xxxxx = cbuffer.data(kh_geom_01_off + 2100 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxxxy = cbuffer.data(kh_geom_01_off + 2101 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxxxz = cbuffer.data(kh_geom_01_off + 2102 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxxyy = cbuffer.data(kh_geom_01_off + 2103 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxxyz = cbuffer.data(kh_geom_01_off + 2104 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxxzz = cbuffer.data(kh_geom_01_off + 2105 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxyyy = cbuffer.data(kh_geom_01_off + 2106 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxyyz = cbuffer.data(kh_geom_01_off + 2107 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxyzz = cbuffer.data(kh_geom_01_off + 2108 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xxzzz = cbuffer.data(kh_geom_01_off + 2109 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xyyyy = cbuffer.data(kh_geom_01_off + 2110 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xyyyz = cbuffer.data(kh_geom_01_off + 2111 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xyyzz = cbuffer.data(kh_geom_01_off + 2112 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xyzzz = cbuffer.data(kh_geom_01_off + 2113 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_xzzzz = cbuffer.data(kh_geom_01_off + 2114 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_yyyyy = cbuffer.data(kh_geom_01_off + 2115 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_yyyyz = cbuffer.data(kh_geom_01_off + 2116 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_yyyzz = cbuffer.data(kh_geom_01_off + 2117 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_yyzzz = cbuffer.data(kh_geom_01_off + 2118 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_yzzzz = cbuffer.data(kh_geom_01_off + 2119 * ccomps * dcomps);

            auto g_0_z_yyyyyyy_zzzzz = cbuffer.data(kh_geom_01_off + 2120 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyyyyy_xxxxx, g_0_z_yyyyyy_xxxxxy, g_0_z_yyyyyy_xxxxy, g_0_z_yyyyyy_xxxxyy, g_0_z_yyyyyy_xxxxyz, g_0_z_yyyyyy_xxxxz, g_0_z_yyyyyy_xxxyy, g_0_z_yyyyyy_xxxyyy, g_0_z_yyyyyy_xxxyyz, g_0_z_yyyyyy_xxxyz, g_0_z_yyyyyy_xxxyzz, g_0_z_yyyyyy_xxxzz, g_0_z_yyyyyy_xxyyy, g_0_z_yyyyyy_xxyyyy, g_0_z_yyyyyy_xxyyyz, g_0_z_yyyyyy_xxyyz, g_0_z_yyyyyy_xxyyzz, g_0_z_yyyyyy_xxyzz, g_0_z_yyyyyy_xxyzzz, g_0_z_yyyyyy_xxzzz, g_0_z_yyyyyy_xyyyy, g_0_z_yyyyyy_xyyyyy, g_0_z_yyyyyy_xyyyyz, g_0_z_yyyyyy_xyyyz, g_0_z_yyyyyy_xyyyzz, g_0_z_yyyyyy_xyyzz, g_0_z_yyyyyy_xyyzzz, g_0_z_yyyyyy_xyzzz, g_0_z_yyyyyy_xyzzzz, g_0_z_yyyyyy_xzzzz, g_0_z_yyyyyy_yyyyy, g_0_z_yyyyyy_yyyyyy, g_0_z_yyyyyy_yyyyyz, g_0_z_yyyyyy_yyyyz, g_0_z_yyyyyy_yyyyzz, g_0_z_yyyyyy_yyyzz, g_0_z_yyyyyy_yyyzzz, g_0_z_yyyyyy_yyzzz, g_0_z_yyyyyy_yyzzzz, g_0_z_yyyyyy_yzzzz, g_0_z_yyyyyy_yzzzzz, g_0_z_yyyyyy_zzzzz, g_0_z_yyyyyyy_xxxxx, g_0_z_yyyyyyy_xxxxy, g_0_z_yyyyyyy_xxxxz, g_0_z_yyyyyyy_xxxyy, g_0_z_yyyyyyy_xxxyz, g_0_z_yyyyyyy_xxxzz, g_0_z_yyyyyyy_xxyyy, g_0_z_yyyyyyy_xxyyz, g_0_z_yyyyyyy_xxyzz, g_0_z_yyyyyyy_xxzzz, g_0_z_yyyyyyy_xyyyy, g_0_z_yyyyyyy_xyyyz, g_0_z_yyyyyyy_xyyzz, g_0_z_yyyyyyy_xyzzz, g_0_z_yyyyyyy_xzzzz, g_0_z_yyyyyyy_yyyyy, g_0_z_yyyyyyy_yyyyz, g_0_z_yyyyyyy_yyyzz, g_0_z_yyyyyyy_yyzzz, g_0_z_yyyyyyy_yzzzz, g_0_z_yyyyyyy_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyyyyyy_xxxxx[k] = -g_0_z_yyyyyy_xxxxx[k] * ab_y + g_0_z_yyyyyy_xxxxxy[k];

                g_0_z_yyyyyyy_xxxxy[k] = -g_0_z_yyyyyy_xxxxy[k] * ab_y + g_0_z_yyyyyy_xxxxyy[k];

                g_0_z_yyyyyyy_xxxxz[k] = -g_0_z_yyyyyy_xxxxz[k] * ab_y + g_0_z_yyyyyy_xxxxyz[k];

                g_0_z_yyyyyyy_xxxyy[k] = -g_0_z_yyyyyy_xxxyy[k] * ab_y + g_0_z_yyyyyy_xxxyyy[k];

                g_0_z_yyyyyyy_xxxyz[k] = -g_0_z_yyyyyy_xxxyz[k] * ab_y + g_0_z_yyyyyy_xxxyyz[k];

                g_0_z_yyyyyyy_xxxzz[k] = -g_0_z_yyyyyy_xxxzz[k] * ab_y + g_0_z_yyyyyy_xxxyzz[k];

                g_0_z_yyyyyyy_xxyyy[k] = -g_0_z_yyyyyy_xxyyy[k] * ab_y + g_0_z_yyyyyy_xxyyyy[k];

                g_0_z_yyyyyyy_xxyyz[k] = -g_0_z_yyyyyy_xxyyz[k] * ab_y + g_0_z_yyyyyy_xxyyyz[k];

                g_0_z_yyyyyyy_xxyzz[k] = -g_0_z_yyyyyy_xxyzz[k] * ab_y + g_0_z_yyyyyy_xxyyzz[k];

                g_0_z_yyyyyyy_xxzzz[k] = -g_0_z_yyyyyy_xxzzz[k] * ab_y + g_0_z_yyyyyy_xxyzzz[k];

                g_0_z_yyyyyyy_xyyyy[k] = -g_0_z_yyyyyy_xyyyy[k] * ab_y + g_0_z_yyyyyy_xyyyyy[k];

                g_0_z_yyyyyyy_xyyyz[k] = -g_0_z_yyyyyy_xyyyz[k] * ab_y + g_0_z_yyyyyy_xyyyyz[k];

                g_0_z_yyyyyyy_xyyzz[k] = -g_0_z_yyyyyy_xyyzz[k] * ab_y + g_0_z_yyyyyy_xyyyzz[k];

                g_0_z_yyyyyyy_xyzzz[k] = -g_0_z_yyyyyy_xyzzz[k] * ab_y + g_0_z_yyyyyy_xyyzzz[k];

                g_0_z_yyyyyyy_xzzzz[k] = -g_0_z_yyyyyy_xzzzz[k] * ab_y + g_0_z_yyyyyy_xyzzzz[k];

                g_0_z_yyyyyyy_yyyyy[k] = -g_0_z_yyyyyy_yyyyy[k] * ab_y + g_0_z_yyyyyy_yyyyyy[k];

                g_0_z_yyyyyyy_yyyyz[k] = -g_0_z_yyyyyy_yyyyz[k] * ab_y + g_0_z_yyyyyy_yyyyyz[k];

                g_0_z_yyyyyyy_yyyzz[k] = -g_0_z_yyyyyy_yyyzz[k] * ab_y + g_0_z_yyyyyy_yyyyzz[k];

                g_0_z_yyyyyyy_yyzzz[k] = -g_0_z_yyyyyy_yyzzz[k] * ab_y + g_0_z_yyyyyy_yyyzzz[k];

                g_0_z_yyyyyyy_yzzzz[k] = -g_0_z_yyyyyy_yzzzz[k] * ab_y + g_0_z_yyyyyy_yyzzzz[k];

                g_0_z_yyyyyyy_zzzzz[k] = -g_0_z_yyyyyy_zzzzz[k] * ab_y + g_0_z_yyyyyy_yzzzzz[k];
            }

            /// Set up 2121-2142 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyyyyyz_xxxxx = cbuffer.data(kh_geom_01_off + 2121 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxxxy = cbuffer.data(kh_geom_01_off + 2122 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxxxz = cbuffer.data(kh_geom_01_off + 2123 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxxyy = cbuffer.data(kh_geom_01_off + 2124 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxxyz = cbuffer.data(kh_geom_01_off + 2125 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxxzz = cbuffer.data(kh_geom_01_off + 2126 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxyyy = cbuffer.data(kh_geom_01_off + 2127 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxyyz = cbuffer.data(kh_geom_01_off + 2128 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxyzz = cbuffer.data(kh_geom_01_off + 2129 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xxzzz = cbuffer.data(kh_geom_01_off + 2130 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xyyyy = cbuffer.data(kh_geom_01_off + 2131 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xyyyz = cbuffer.data(kh_geom_01_off + 2132 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xyyzz = cbuffer.data(kh_geom_01_off + 2133 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xyzzz = cbuffer.data(kh_geom_01_off + 2134 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_xzzzz = cbuffer.data(kh_geom_01_off + 2135 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_yyyyy = cbuffer.data(kh_geom_01_off + 2136 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_yyyyz = cbuffer.data(kh_geom_01_off + 2137 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_yyyzz = cbuffer.data(kh_geom_01_off + 2138 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_yyzzz = cbuffer.data(kh_geom_01_off + 2139 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_yzzzz = cbuffer.data(kh_geom_01_off + 2140 * ccomps * dcomps);

            auto g_0_z_yyyyyyz_zzzzz = cbuffer.data(kh_geom_01_off + 2141 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyyyyyz_xxxxx, g_0_z_yyyyyyz_xxxxy, g_0_z_yyyyyyz_xxxxz, g_0_z_yyyyyyz_xxxyy, g_0_z_yyyyyyz_xxxyz, g_0_z_yyyyyyz_xxxzz, g_0_z_yyyyyyz_xxyyy, g_0_z_yyyyyyz_xxyyz, g_0_z_yyyyyyz_xxyzz, g_0_z_yyyyyyz_xxzzz, g_0_z_yyyyyyz_xyyyy, g_0_z_yyyyyyz_xyyyz, g_0_z_yyyyyyz_xyyzz, g_0_z_yyyyyyz_xyzzz, g_0_z_yyyyyyz_xzzzz, g_0_z_yyyyyyz_yyyyy, g_0_z_yyyyyyz_yyyyz, g_0_z_yyyyyyz_yyyzz, g_0_z_yyyyyyz_yyzzz, g_0_z_yyyyyyz_yzzzz, g_0_z_yyyyyyz_zzzzz, g_0_z_yyyyyz_xxxxx, g_0_z_yyyyyz_xxxxxy, g_0_z_yyyyyz_xxxxy, g_0_z_yyyyyz_xxxxyy, g_0_z_yyyyyz_xxxxyz, g_0_z_yyyyyz_xxxxz, g_0_z_yyyyyz_xxxyy, g_0_z_yyyyyz_xxxyyy, g_0_z_yyyyyz_xxxyyz, g_0_z_yyyyyz_xxxyz, g_0_z_yyyyyz_xxxyzz, g_0_z_yyyyyz_xxxzz, g_0_z_yyyyyz_xxyyy, g_0_z_yyyyyz_xxyyyy, g_0_z_yyyyyz_xxyyyz, g_0_z_yyyyyz_xxyyz, g_0_z_yyyyyz_xxyyzz, g_0_z_yyyyyz_xxyzz, g_0_z_yyyyyz_xxyzzz, g_0_z_yyyyyz_xxzzz, g_0_z_yyyyyz_xyyyy, g_0_z_yyyyyz_xyyyyy, g_0_z_yyyyyz_xyyyyz, g_0_z_yyyyyz_xyyyz, g_0_z_yyyyyz_xyyyzz, g_0_z_yyyyyz_xyyzz, g_0_z_yyyyyz_xyyzzz, g_0_z_yyyyyz_xyzzz, g_0_z_yyyyyz_xyzzzz, g_0_z_yyyyyz_xzzzz, g_0_z_yyyyyz_yyyyy, g_0_z_yyyyyz_yyyyyy, g_0_z_yyyyyz_yyyyyz, g_0_z_yyyyyz_yyyyz, g_0_z_yyyyyz_yyyyzz, g_0_z_yyyyyz_yyyzz, g_0_z_yyyyyz_yyyzzz, g_0_z_yyyyyz_yyzzz, g_0_z_yyyyyz_yyzzzz, g_0_z_yyyyyz_yzzzz, g_0_z_yyyyyz_yzzzzz, g_0_z_yyyyyz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyyyyyz_xxxxx[k] = -g_0_z_yyyyyz_xxxxx[k] * ab_y + g_0_z_yyyyyz_xxxxxy[k];

                g_0_z_yyyyyyz_xxxxy[k] = -g_0_z_yyyyyz_xxxxy[k] * ab_y + g_0_z_yyyyyz_xxxxyy[k];

                g_0_z_yyyyyyz_xxxxz[k] = -g_0_z_yyyyyz_xxxxz[k] * ab_y + g_0_z_yyyyyz_xxxxyz[k];

                g_0_z_yyyyyyz_xxxyy[k] = -g_0_z_yyyyyz_xxxyy[k] * ab_y + g_0_z_yyyyyz_xxxyyy[k];

                g_0_z_yyyyyyz_xxxyz[k] = -g_0_z_yyyyyz_xxxyz[k] * ab_y + g_0_z_yyyyyz_xxxyyz[k];

                g_0_z_yyyyyyz_xxxzz[k] = -g_0_z_yyyyyz_xxxzz[k] * ab_y + g_0_z_yyyyyz_xxxyzz[k];

                g_0_z_yyyyyyz_xxyyy[k] = -g_0_z_yyyyyz_xxyyy[k] * ab_y + g_0_z_yyyyyz_xxyyyy[k];

                g_0_z_yyyyyyz_xxyyz[k] = -g_0_z_yyyyyz_xxyyz[k] * ab_y + g_0_z_yyyyyz_xxyyyz[k];

                g_0_z_yyyyyyz_xxyzz[k] = -g_0_z_yyyyyz_xxyzz[k] * ab_y + g_0_z_yyyyyz_xxyyzz[k];

                g_0_z_yyyyyyz_xxzzz[k] = -g_0_z_yyyyyz_xxzzz[k] * ab_y + g_0_z_yyyyyz_xxyzzz[k];

                g_0_z_yyyyyyz_xyyyy[k] = -g_0_z_yyyyyz_xyyyy[k] * ab_y + g_0_z_yyyyyz_xyyyyy[k];

                g_0_z_yyyyyyz_xyyyz[k] = -g_0_z_yyyyyz_xyyyz[k] * ab_y + g_0_z_yyyyyz_xyyyyz[k];

                g_0_z_yyyyyyz_xyyzz[k] = -g_0_z_yyyyyz_xyyzz[k] * ab_y + g_0_z_yyyyyz_xyyyzz[k];

                g_0_z_yyyyyyz_xyzzz[k] = -g_0_z_yyyyyz_xyzzz[k] * ab_y + g_0_z_yyyyyz_xyyzzz[k];

                g_0_z_yyyyyyz_xzzzz[k] = -g_0_z_yyyyyz_xzzzz[k] * ab_y + g_0_z_yyyyyz_xyzzzz[k];

                g_0_z_yyyyyyz_yyyyy[k] = -g_0_z_yyyyyz_yyyyy[k] * ab_y + g_0_z_yyyyyz_yyyyyy[k];

                g_0_z_yyyyyyz_yyyyz[k] = -g_0_z_yyyyyz_yyyyz[k] * ab_y + g_0_z_yyyyyz_yyyyyz[k];

                g_0_z_yyyyyyz_yyyzz[k] = -g_0_z_yyyyyz_yyyzz[k] * ab_y + g_0_z_yyyyyz_yyyyzz[k];

                g_0_z_yyyyyyz_yyzzz[k] = -g_0_z_yyyyyz_yyzzz[k] * ab_y + g_0_z_yyyyyz_yyyzzz[k];

                g_0_z_yyyyyyz_yzzzz[k] = -g_0_z_yyyyyz_yzzzz[k] * ab_y + g_0_z_yyyyyz_yyzzzz[k];

                g_0_z_yyyyyyz_zzzzz[k] = -g_0_z_yyyyyz_zzzzz[k] * ab_y + g_0_z_yyyyyz_yzzzzz[k];
            }

            /// Set up 2142-2163 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyyyyzz_xxxxx = cbuffer.data(kh_geom_01_off + 2142 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxxxy = cbuffer.data(kh_geom_01_off + 2143 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxxxz = cbuffer.data(kh_geom_01_off + 2144 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxxyy = cbuffer.data(kh_geom_01_off + 2145 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxxyz = cbuffer.data(kh_geom_01_off + 2146 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxxzz = cbuffer.data(kh_geom_01_off + 2147 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxyyy = cbuffer.data(kh_geom_01_off + 2148 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxyyz = cbuffer.data(kh_geom_01_off + 2149 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxyzz = cbuffer.data(kh_geom_01_off + 2150 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xxzzz = cbuffer.data(kh_geom_01_off + 2151 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xyyyy = cbuffer.data(kh_geom_01_off + 2152 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xyyyz = cbuffer.data(kh_geom_01_off + 2153 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xyyzz = cbuffer.data(kh_geom_01_off + 2154 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xyzzz = cbuffer.data(kh_geom_01_off + 2155 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_xzzzz = cbuffer.data(kh_geom_01_off + 2156 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_yyyyy = cbuffer.data(kh_geom_01_off + 2157 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_yyyyz = cbuffer.data(kh_geom_01_off + 2158 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_yyyzz = cbuffer.data(kh_geom_01_off + 2159 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_yyzzz = cbuffer.data(kh_geom_01_off + 2160 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_yzzzz = cbuffer.data(kh_geom_01_off + 2161 * ccomps * dcomps);

            auto g_0_z_yyyyyzz_zzzzz = cbuffer.data(kh_geom_01_off + 2162 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyyyyzz_xxxxx, g_0_z_yyyyyzz_xxxxy, g_0_z_yyyyyzz_xxxxz, g_0_z_yyyyyzz_xxxyy, g_0_z_yyyyyzz_xxxyz, g_0_z_yyyyyzz_xxxzz, g_0_z_yyyyyzz_xxyyy, g_0_z_yyyyyzz_xxyyz, g_0_z_yyyyyzz_xxyzz, g_0_z_yyyyyzz_xxzzz, g_0_z_yyyyyzz_xyyyy, g_0_z_yyyyyzz_xyyyz, g_0_z_yyyyyzz_xyyzz, g_0_z_yyyyyzz_xyzzz, g_0_z_yyyyyzz_xzzzz, g_0_z_yyyyyzz_yyyyy, g_0_z_yyyyyzz_yyyyz, g_0_z_yyyyyzz_yyyzz, g_0_z_yyyyyzz_yyzzz, g_0_z_yyyyyzz_yzzzz, g_0_z_yyyyyzz_zzzzz, g_0_z_yyyyzz_xxxxx, g_0_z_yyyyzz_xxxxxy, g_0_z_yyyyzz_xxxxy, g_0_z_yyyyzz_xxxxyy, g_0_z_yyyyzz_xxxxyz, g_0_z_yyyyzz_xxxxz, g_0_z_yyyyzz_xxxyy, g_0_z_yyyyzz_xxxyyy, g_0_z_yyyyzz_xxxyyz, g_0_z_yyyyzz_xxxyz, g_0_z_yyyyzz_xxxyzz, g_0_z_yyyyzz_xxxzz, g_0_z_yyyyzz_xxyyy, g_0_z_yyyyzz_xxyyyy, g_0_z_yyyyzz_xxyyyz, g_0_z_yyyyzz_xxyyz, g_0_z_yyyyzz_xxyyzz, g_0_z_yyyyzz_xxyzz, g_0_z_yyyyzz_xxyzzz, g_0_z_yyyyzz_xxzzz, g_0_z_yyyyzz_xyyyy, g_0_z_yyyyzz_xyyyyy, g_0_z_yyyyzz_xyyyyz, g_0_z_yyyyzz_xyyyz, g_0_z_yyyyzz_xyyyzz, g_0_z_yyyyzz_xyyzz, g_0_z_yyyyzz_xyyzzz, g_0_z_yyyyzz_xyzzz, g_0_z_yyyyzz_xyzzzz, g_0_z_yyyyzz_xzzzz, g_0_z_yyyyzz_yyyyy, g_0_z_yyyyzz_yyyyyy, g_0_z_yyyyzz_yyyyyz, g_0_z_yyyyzz_yyyyz, g_0_z_yyyyzz_yyyyzz, g_0_z_yyyyzz_yyyzz, g_0_z_yyyyzz_yyyzzz, g_0_z_yyyyzz_yyzzz, g_0_z_yyyyzz_yyzzzz, g_0_z_yyyyzz_yzzzz, g_0_z_yyyyzz_yzzzzz, g_0_z_yyyyzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyyyyzz_xxxxx[k] = -g_0_z_yyyyzz_xxxxx[k] * ab_y + g_0_z_yyyyzz_xxxxxy[k];

                g_0_z_yyyyyzz_xxxxy[k] = -g_0_z_yyyyzz_xxxxy[k] * ab_y + g_0_z_yyyyzz_xxxxyy[k];

                g_0_z_yyyyyzz_xxxxz[k] = -g_0_z_yyyyzz_xxxxz[k] * ab_y + g_0_z_yyyyzz_xxxxyz[k];

                g_0_z_yyyyyzz_xxxyy[k] = -g_0_z_yyyyzz_xxxyy[k] * ab_y + g_0_z_yyyyzz_xxxyyy[k];

                g_0_z_yyyyyzz_xxxyz[k] = -g_0_z_yyyyzz_xxxyz[k] * ab_y + g_0_z_yyyyzz_xxxyyz[k];

                g_0_z_yyyyyzz_xxxzz[k] = -g_0_z_yyyyzz_xxxzz[k] * ab_y + g_0_z_yyyyzz_xxxyzz[k];

                g_0_z_yyyyyzz_xxyyy[k] = -g_0_z_yyyyzz_xxyyy[k] * ab_y + g_0_z_yyyyzz_xxyyyy[k];

                g_0_z_yyyyyzz_xxyyz[k] = -g_0_z_yyyyzz_xxyyz[k] * ab_y + g_0_z_yyyyzz_xxyyyz[k];

                g_0_z_yyyyyzz_xxyzz[k] = -g_0_z_yyyyzz_xxyzz[k] * ab_y + g_0_z_yyyyzz_xxyyzz[k];

                g_0_z_yyyyyzz_xxzzz[k] = -g_0_z_yyyyzz_xxzzz[k] * ab_y + g_0_z_yyyyzz_xxyzzz[k];

                g_0_z_yyyyyzz_xyyyy[k] = -g_0_z_yyyyzz_xyyyy[k] * ab_y + g_0_z_yyyyzz_xyyyyy[k];

                g_0_z_yyyyyzz_xyyyz[k] = -g_0_z_yyyyzz_xyyyz[k] * ab_y + g_0_z_yyyyzz_xyyyyz[k];

                g_0_z_yyyyyzz_xyyzz[k] = -g_0_z_yyyyzz_xyyzz[k] * ab_y + g_0_z_yyyyzz_xyyyzz[k];

                g_0_z_yyyyyzz_xyzzz[k] = -g_0_z_yyyyzz_xyzzz[k] * ab_y + g_0_z_yyyyzz_xyyzzz[k];

                g_0_z_yyyyyzz_xzzzz[k] = -g_0_z_yyyyzz_xzzzz[k] * ab_y + g_0_z_yyyyzz_xyzzzz[k];

                g_0_z_yyyyyzz_yyyyy[k] = -g_0_z_yyyyzz_yyyyy[k] * ab_y + g_0_z_yyyyzz_yyyyyy[k];

                g_0_z_yyyyyzz_yyyyz[k] = -g_0_z_yyyyzz_yyyyz[k] * ab_y + g_0_z_yyyyzz_yyyyyz[k];

                g_0_z_yyyyyzz_yyyzz[k] = -g_0_z_yyyyzz_yyyzz[k] * ab_y + g_0_z_yyyyzz_yyyyzz[k];

                g_0_z_yyyyyzz_yyzzz[k] = -g_0_z_yyyyzz_yyzzz[k] * ab_y + g_0_z_yyyyzz_yyyzzz[k];

                g_0_z_yyyyyzz_yzzzz[k] = -g_0_z_yyyyzz_yzzzz[k] * ab_y + g_0_z_yyyyzz_yyzzzz[k];

                g_0_z_yyyyyzz_zzzzz[k] = -g_0_z_yyyyzz_zzzzz[k] * ab_y + g_0_z_yyyyzz_yzzzzz[k];
            }

            /// Set up 2163-2184 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyyyzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2163 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2164 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2165 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2166 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2167 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2168 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2169 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2170 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2171 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2172 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2173 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2174 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2175 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2176 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2177 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2178 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2179 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2180 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2181 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2182 * ccomps * dcomps);

            auto g_0_z_yyyyzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2183 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyyyzzz_xxxxx, g_0_z_yyyyzzz_xxxxy, g_0_z_yyyyzzz_xxxxz, g_0_z_yyyyzzz_xxxyy, g_0_z_yyyyzzz_xxxyz, g_0_z_yyyyzzz_xxxzz, g_0_z_yyyyzzz_xxyyy, g_0_z_yyyyzzz_xxyyz, g_0_z_yyyyzzz_xxyzz, g_0_z_yyyyzzz_xxzzz, g_0_z_yyyyzzz_xyyyy, g_0_z_yyyyzzz_xyyyz, g_0_z_yyyyzzz_xyyzz, g_0_z_yyyyzzz_xyzzz, g_0_z_yyyyzzz_xzzzz, g_0_z_yyyyzzz_yyyyy, g_0_z_yyyyzzz_yyyyz, g_0_z_yyyyzzz_yyyzz, g_0_z_yyyyzzz_yyzzz, g_0_z_yyyyzzz_yzzzz, g_0_z_yyyyzzz_zzzzz, g_0_z_yyyzzz_xxxxx, g_0_z_yyyzzz_xxxxxy, g_0_z_yyyzzz_xxxxy, g_0_z_yyyzzz_xxxxyy, g_0_z_yyyzzz_xxxxyz, g_0_z_yyyzzz_xxxxz, g_0_z_yyyzzz_xxxyy, g_0_z_yyyzzz_xxxyyy, g_0_z_yyyzzz_xxxyyz, g_0_z_yyyzzz_xxxyz, g_0_z_yyyzzz_xxxyzz, g_0_z_yyyzzz_xxxzz, g_0_z_yyyzzz_xxyyy, g_0_z_yyyzzz_xxyyyy, g_0_z_yyyzzz_xxyyyz, g_0_z_yyyzzz_xxyyz, g_0_z_yyyzzz_xxyyzz, g_0_z_yyyzzz_xxyzz, g_0_z_yyyzzz_xxyzzz, g_0_z_yyyzzz_xxzzz, g_0_z_yyyzzz_xyyyy, g_0_z_yyyzzz_xyyyyy, g_0_z_yyyzzz_xyyyyz, g_0_z_yyyzzz_xyyyz, g_0_z_yyyzzz_xyyyzz, g_0_z_yyyzzz_xyyzz, g_0_z_yyyzzz_xyyzzz, g_0_z_yyyzzz_xyzzz, g_0_z_yyyzzz_xyzzzz, g_0_z_yyyzzz_xzzzz, g_0_z_yyyzzz_yyyyy, g_0_z_yyyzzz_yyyyyy, g_0_z_yyyzzz_yyyyyz, g_0_z_yyyzzz_yyyyz, g_0_z_yyyzzz_yyyyzz, g_0_z_yyyzzz_yyyzz, g_0_z_yyyzzz_yyyzzz, g_0_z_yyyzzz_yyzzz, g_0_z_yyyzzz_yyzzzz, g_0_z_yyyzzz_yzzzz, g_0_z_yyyzzz_yzzzzz, g_0_z_yyyzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyyyzzz_xxxxx[k] = -g_0_z_yyyzzz_xxxxx[k] * ab_y + g_0_z_yyyzzz_xxxxxy[k];

                g_0_z_yyyyzzz_xxxxy[k] = -g_0_z_yyyzzz_xxxxy[k] * ab_y + g_0_z_yyyzzz_xxxxyy[k];

                g_0_z_yyyyzzz_xxxxz[k] = -g_0_z_yyyzzz_xxxxz[k] * ab_y + g_0_z_yyyzzz_xxxxyz[k];

                g_0_z_yyyyzzz_xxxyy[k] = -g_0_z_yyyzzz_xxxyy[k] * ab_y + g_0_z_yyyzzz_xxxyyy[k];

                g_0_z_yyyyzzz_xxxyz[k] = -g_0_z_yyyzzz_xxxyz[k] * ab_y + g_0_z_yyyzzz_xxxyyz[k];

                g_0_z_yyyyzzz_xxxzz[k] = -g_0_z_yyyzzz_xxxzz[k] * ab_y + g_0_z_yyyzzz_xxxyzz[k];

                g_0_z_yyyyzzz_xxyyy[k] = -g_0_z_yyyzzz_xxyyy[k] * ab_y + g_0_z_yyyzzz_xxyyyy[k];

                g_0_z_yyyyzzz_xxyyz[k] = -g_0_z_yyyzzz_xxyyz[k] * ab_y + g_0_z_yyyzzz_xxyyyz[k];

                g_0_z_yyyyzzz_xxyzz[k] = -g_0_z_yyyzzz_xxyzz[k] * ab_y + g_0_z_yyyzzz_xxyyzz[k];

                g_0_z_yyyyzzz_xxzzz[k] = -g_0_z_yyyzzz_xxzzz[k] * ab_y + g_0_z_yyyzzz_xxyzzz[k];

                g_0_z_yyyyzzz_xyyyy[k] = -g_0_z_yyyzzz_xyyyy[k] * ab_y + g_0_z_yyyzzz_xyyyyy[k];

                g_0_z_yyyyzzz_xyyyz[k] = -g_0_z_yyyzzz_xyyyz[k] * ab_y + g_0_z_yyyzzz_xyyyyz[k];

                g_0_z_yyyyzzz_xyyzz[k] = -g_0_z_yyyzzz_xyyzz[k] * ab_y + g_0_z_yyyzzz_xyyyzz[k];

                g_0_z_yyyyzzz_xyzzz[k] = -g_0_z_yyyzzz_xyzzz[k] * ab_y + g_0_z_yyyzzz_xyyzzz[k];

                g_0_z_yyyyzzz_xzzzz[k] = -g_0_z_yyyzzz_xzzzz[k] * ab_y + g_0_z_yyyzzz_xyzzzz[k];

                g_0_z_yyyyzzz_yyyyy[k] = -g_0_z_yyyzzz_yyyyy[k] * ab_y + g_0_z_yyyzzz_yyyyyy[k];

                g_0_z_yyyyzzz_yyyyz[k] = -g_0_z_yyyzzz_yyyyz[k] * ab_y + g_0_z_yyyzzz_yyyyyz[k];

                g_0_z_yyyyzzz_yyyzz[k] = -g_0_z_yyyzzz_yyyzz[k] * ab_y + g_0_z_yyyzzz_yyyyzz[k];

                g_0_z_yyyyzzz_yyzzz[k] = -g_0_z_yyyzzz_yyzzz[k] * ab_y + g_0_z_yyyzzz_yyyzzz[k];

                g_0_z_yyyyzzz_yzzzz[k] = -g_0_z_yyyzzz_yzzzz[k] * ab_y + g_0_z_yyyzzz_yyzzzz[k];

                g_0_z_yyyyzzz_zzzzz[k] = -g_0_z_yyyzzz_zzzzz[k] * ab_y + g_0_z_yyyzzz_yzzzzz[k];
            }

            /// Set up 2184-2205 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyyzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2184 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2185 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2186 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2187 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2188 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2189 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2190 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2191 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2192 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2193 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2194 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2195 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2196 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2197 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2198 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2199 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2200 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2201 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2202 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2203 * ccomps * dcomps);

            auto g_0_z_yyyzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2204 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyyzzzz_xxxxx, g_0_z_yyyzzzz_xxxxy, g_0_z_yyyzzzz_xxxxz, g_0_z_yyyzzzz_xxxyy, g_0_z_yyyzzzz_xxxyz, g_0_z_yyyzzzz_xxxzz, g_0_z_yyyzzzz_xxyyy, g_0_z_yyyzzzz_xxyyz, g_0_z_yyyzzzz_xxyzz, g_0_z_yyyzzzz_xxzzz, g_0_z_yyyzzzz_xyyyy, g_0_z_yyyzzzz_xyyyz, g_0_z_yyyzzzz_xyyzz, g_0_z_yyyzzzz_xyzzz, g_0_z_yyyzzzz_xzzzz, g_0_z_yyyzzzz_yyyyy, g_0_z_yyyzzzz_yyyyz, g_0_z_yyyzzzz_yyyzz, g_0_z_yyyzzzz_yyzzz, g_0_z_yyyzzzz_yzzzz, g_0_z_yyyzzzz_zzzzz, g_0_z_yyzzzz_xxxxx, g_0_z_yyzzzz_xxxxxy, g_0_z_yyzzzz_xxxxy, g_0_z_yyzzzz_xxxxyy, g_0_z_yyzzzz_xxxxyz, g_0_z_yyzzzz_xxxxz, g_0_z_yyzzzz_xxxyy, g_0_z_yyzzzz_xxxyyy, g_0_z_yyzzzz_xxxyyz, g_0_z_yyzzzz_xxxyz, g_0_z_yyzzzz_xxxyzz, g_0_z_yyzzzz_xxxzz, g_0_z_yyzzzz_xxyyy, g_0_z_yyzzzz_xxyyyy, g_0_z_yyzzzz_xxyyyz, g_0_z_yyzzzz_xxyyz, g_0_z_yyzzzz_xxyyzz, g_0_z_yyzzzz_xxyzz, g_0_z_yyzzzz_xxyzzz, g_0_z_yyzzzz_xxzzz, g_0_z_yyzzzz_xyyyy, g_0_z_yyzzzz_xyyyyy, g_0_z_yyzzzz_xyyyyz, g_0_z_yyzzzz_xyyyz, g_0_z_yyzzzz_xyyyzz, g_0_z_yyzzzz_xyyzz, g_0_z_yyzzzz_xyyzzz, g_0_z_yyzzzz_xyzzz, g_0_z_yyzzzz_xyzzzz, g_0_z_yyzzzz_xzzzz, g_0_z_yyzzzz_yyyyy, g_0_z_yyzzzz_yyyyyy, g_0_z_yyzzzz_yyyyyz, g_0_z_yyzzzz_yyyyz, g_0_z_yyzzzz_yyyyzz, g_0_z_yyzzzz_yyyzz, g_0_z_yyzzzz_yyyzzz, g_0_z_yyzzzz_yyzzz, g_0_z_yyzzzz_yyzzzz, g_0_z_yyzzzz_yzzzz, g_0_z_yyzzzz_yzzzzz, g_0_z_yyzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyyzzzz_xxxxx[k] = -g_0_z_yyzzzz_xxxxx[k] * ab_y + g_0_z_yyzzzz_xxxxxy[k];

                g_0_z_yyyzzzz_xxxxy[k] = -g_0_z_yyzzzz_xxxxy[k] * ab_y + g_0_z_yyzzzz_xxxxyy[k];

                g_0_z_yyyzzzz_xxxxz[k] = -g_0_z_yyzzzz_xxxxz[k] * ab_y + g_0_z_yyzzzz_xxxxyz[k];

                g_0_z_yyyzzzz_xxxyy[k] = -g_0_z_yyzzzz_xxxyy[k] * ab_y + g_0_z_yyzzzz_xxxyyy[k];

                g_0_z_yyyzzzz_xxxyz[k] = -g_0_z_yyzzzz_xxxyz[k] * ab_y + g_0_z_yyzzzz_xxxyyz[k];

                g_0_z_yyyzzzz_xxxzz[k] = -g_0_z_yyzzzz_xxxzz[k] * ab_y + g_0_z_yyzzzz_xxxyzz[k];

                g_0_z_yyyzzzz_xxyyy[k] = -g_0_z_yyzzzz_xxyyy[k] * ab_y + g_0_z_yyzzzz_xxyyyy[k];

                g_0_z_yyyzzzz_xxyyz[k] = -g_0_z_yyzzzz_xxyyz[k] * ab_y + g_0_z_yyzzzz_xxyyyz[k];

                g_0_z_yyyzzzz_xxyzz[k] = -g_0_z_yyzzzz_xxyzz[k] * ab_y + g_0_z_yyzzzz_xxyyzz[k];

                g_0_z_yyyzzzz_xxzzz[k] = -g_0_z_yyzzzz_xxzzz[k] * ab_y + g_0_z_yyzzzz_xxyzzz[k];

                g_0_z_yyyzzzz_xyyyy[k] = -g_0_z_yyzzzz_xyyyy[k] * ab_y + g_0_z_yyzzzz_xyyyyy[k];

                g_0_z_yyyzzzz_xyyyz[k] = -g_0_z_yyzzzz_xyyyz[k] * ab_y + g_0_z_yyzzzz_xyyyyz[k];

                g_0_z_yyyzzzz_xyyzz[k] = -g_0_z_yyzzzz_xyyzz[k] * ab_y + g_0_z_yyzzzz_xyyyzz[k];

                g_0_z_yyyzzzz_xyzzz[k] = -g_0_z_yyzzzz_xyzzz[k] * ab_y + g_0_z_yyzzzz_xyyzzz[k];

                g_0_z_yyyzzzz_xzzzz[k] = -g_0_z_yyzzzz_xzzzz[k] * ab_y + g_0_z_yyzzzz_xyzzzz[k];

                g_0_z_yyyzzzz_yyyyy[k] = -g_0_z_yyzzzz_yyyyy[k] * ab_y + g_0_z_yyzzzz_yyyyyy[k];

                g_0_z_yyyzzzz_yyyyz[k] = -g_0_z_yyzzzz_yyyyz[k] * ab_y + g_0_z_yyzzzz_yyyyyz[k];

                g_0_z_yyyzzzz_yyyzz[k] = -g_0_z_yyzzzz_yyyzz[k] * ab_y + g_0_z_yyzzzz_yyyyzz[k];

                g_0_z_yyyzzzz_yyzzz[k] = -g_0_z_yyzzzz_yyzzz[k] * ab_y + g_0_z_yyzzzz_yyyzzz[k];

                g_0_z_yyyzzzz_yzzzz[k] = -g_0_z_yyzzzz_yzzzz[k] * ab_y + g_0_z_yyzzzz_yyzzzz[k];

                g_0_z_yyyzzzz_zzzzz[k] = -g_0_z_yyzzzz_zzzzz[k] * ab_y + g_0_z_yyzzzz_yzzzzz[k];
            }

            /// Set up 2205-2226 components of targeted buffer : cbuffer.data(

            auto g_0_z_yyzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2205 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2206 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2207 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2208 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2209 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2210 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2211 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2212 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2213 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2214 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2215 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2216 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2217 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2218 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2219 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2220 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2221 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2222 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2223 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2224 * ccomps * dcomps);

            auto g_0_z_yyzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2225 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yyzzzzz_xxxxx, g_0_z_yyzzzzz_xxxxy, g_0_z_yyzzzzz_xxxxz, g_0_z_yyzzzzz_xxxyy, g_0_z_yyzzzzz_xxxyz, g_0_z_yyzzzzz_xxxzz, g_0_z_yyzzzzz_xxyyy, g_0_z_yyzzzzz_xxyyz, g_0_z_yyzzzzz_xxyzz, g_0_z_yyzzzzz_xxzzz, g_0_z_yyzzzzz_xyyyy, g_0_z_yyzzzzz_xyyyz, g_0_z_yyzzzzz_xyyzz, g_0_z_yyzzzzz_xyzzz, g_0_z_yyzzzzz_xzzzz, g_0_z_yyzzzzz_yyyyy, g_0_z_yyzzzzz_yyyyz, g_0_z_yyzzzzz_yyyzz, g_0_z_yyzzzzz_yyzzz, g_0_z_yyzzzzz_yzzzz, g_0_z_yyzzzzz_zzzzz, g_0_z_yzzzzz_xxxxx, g_0_z_yzzzzz_xxxxxy, g_0_z_yzzzzz_xxxxy, g_0_z_yzzzzz_xxxxyy, g_0_z_yzzzzz_xxxxyz, g_0_z_yzzzzz_xxxxz, g_0_z_yzzzzz_xxxyy, g_0_z_yzzzzz_xxxyyy, g_0_z_yzzzzz_xxxyyz, g_0_z_yzzzzz_xxxyz, g_0_z_yzzzzz_xxxyzz, g_0_z_yzzzzz_xxxzz, g_0_z_yzzzzz_xxyyy, g_0_z_yzzzzz_xxyyyy, g_0_z_yzzzzz_xxyyyz, g_0_z_yzzzzz_xxyyz, g_0_z_yzzzzz_xxyyzz, g_0_z_yzzzzz_xxyzz, g_0_z_yzzzzz_xxyzzz, g_0_z_yzzzzz_xxzzz, g_0_z_yzzzzz_xyyyy, g_0_z_yzzzzz_xyyyyy, g_0_z_yzzzzz_xyyyyz, g_0_z_yzzzzz_xyyyz, g_0_z_yzzzzz_xyyyzz, g_0_z_yzzzzz_xyyzz, g_0_z_yzzzzz_xyyzzz, g_0_z_yzzzzz_xyzzz, g_0_z_yzzzzz_xyzzzz, g_0_z_yzzzzz_xzzzz, g_0_z_yzzzzz_yyyyy, g_0_z_yzzzzz_yyyyyy, g_0_z_yzzzzz_yyyyyz, g_0_z_yzzzzz_yyyyz, g_0_z_yzzzzz_yyyyzz, g_0_z_yzzzzz_yyyzz, g_0_z_yzzzzz_yyyzzz, g_0_z_yzzzzz_yyzzz, g_0_z_yzzzzz_yyzzzz, g_0_z_yzzzzz_yzzzz, g_0_z_yzzzzz_yzzzzz, g_0_z_yzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yyzzzzz_xxxxx[k] = -g_0_z_yzzzzz_xxxxx[k] * ab_y + g_0_z_yzzzzz_xxxxxy[k];

                g_0_z_yyzzzzz_xxxxy[k] = -g_0_z_yzzzzz_xxxxy[k] * ab_y + g_0_z_yzzzzz_xxxxyy[k];

                g_0_z_yyzzzzz_xxxxz[k] = -g_0_z_yzzzzz_xxxxz[k] * ab_y + g_0_z_yzzzzz_xxxxyz[k];

                g_0_z_yyzzzzz_xxxyy[k] = -g_0_z_yzzzzz_xxxyy[k] * ab_y + g_0_z_yzzzzz_xxxyyy[k];

                g_0_z_yyzzzzz_xxxyz[k] = -g_0_z_yzzzzz_xxxyz[k] * ab_y + g_0_z_yzzzzz_xxxyyz[k];

                g_0_z_yyzzzzz_xxxzz[k] = -g_0_z_yzzzzz_xxxzz[k] * ab_y + g_0_z_yzzzzz_xxxyzz[k];

                g_0_z_yyzzzzz_xxyyy[k] = -g_0_z_yzzzzz_xxyyy[k] * ab_y + g_0_z_yzzzzz_xxyyyy[k];

                g_0_z_yyzzzzz_xxyyz[k] = -g_0_z_yzzzzz_xxyyz[k] * ab_y + g_0_z_yzzzzz_xxyyyz[k];

                g_0_z_yyzzzzz_xxyzz[k] = -g_0_z_yzzzzz_xxyzz[k] * ab_y + g_0_z_yzzzzz_xxyyzz[k];

                g_0_z_yyzzzzz_xxzzz[k] = -g_0_z_yzzzzz_xxzzz[k] * ab_y + g_0_z_yzzzzz_xxyzzz[k];

                g_0_z_yyzzzzz_xyyyy[k] = -g_0_z_yzzzzz_xyyyy[k] * ab_y + g_0_z_yzzzzz_xyyyyy[k];

                g_0_z_yyzzzzz_xyyyz[k] = -g_0_z_yzzzzz_xyyyz[k] * ab_y + g_0_z_yzzzzz_xyyyyz[k];

                g_0_z_yyzzzzz_xyyzz[k] = -g_0_z_yzzzzz_xyyzz[k] * ab_y + g_0_z_yzzzzz_xyyyzz[k];

                g_0_z_yyzzzzz_xyzzz[k] = -g_0_z_yzzzzz_xyzzz[k] * ab_y + g_0_z_yzzzzz_xyyzzz[k];

                g_0_z_yyzzzzz_xzzzz[k] = -g_0_z_yzzzzz_xzzzz[k] * ab_y + g_0_z_yzzzzz_xyzzzz[k];

                g_0_z_yyzzzzz_yyyyy[k] = -g_0_z_yzzzzz_yyyyy[k] * ab_y + g_0_z_yzzzzz_yyyyyy[k];

                g_0_z_yyzzzzz_yyyyz[k] = -g_0_z_yzzzzz_yyyyz[k] * ab_y + g_0_z_yzzzzz_yyyyyz[k];

                g_0_z_yyzzzzz_yyyzz[k] = -g_0_z_yzzzzz_yyyzz[k] * ab_y + g_0_z_yzzzzz_yyyyzz[k];

                g_0_z_yyzzzzz_yyzzz[k] = -g_0_z_yzzzzz_yyzzz[k] * ab_y + g_0_z_yzzzzz_yyyzzz[k];

                g_0_z_yyzzzzz_yzzzz[k] = -g_0_z_yzzzzz_yzzzz[k] * ab_y + g_0_z_yzzzzz_yyzzzz[k];

                g_0_z_yyzzzzz_zzzzz[k] = -g_0_z_yzzzzz_zzzzz[k] * ab_y + g_0_z_yzzzzz_yzzzzz[k];
            }

            /// Set up 2226-2247 components of targeted buffer : cbuffer.data(

            auto g_0_z_yzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2226 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2227 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2228 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2229 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2230 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2231 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2232 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2233 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2234 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2235 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2236 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2237 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2238 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2239 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2240 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2241 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2242 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2243 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2244 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2245 * ccomps * dcomps);

            auto g_0_z_yzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2246 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_yzzzzzz_xxxxx, g_0_z_yzzzzzz_xxxxy, g_0_z_yzzzzzz_xxxxz, g_0_z_yzzzzzz_xxxyy, g_0_z_yzzzzzz_xxxyz, g_0_z_yzzzzzz_xxxzz, g_0_z_yzzzzzz_xxyyy, g_0_z_yzzzzzz_xxyyz, g_0_z_yzzzzzz_xxyzz, g_0_z_yzzzzzz_xxzzz, g_0_z_yzzzzzz_xyyyy, g_0_z_yzzzzzz_xyyyz, g_0_z_yzzzzzz_xyyzz, g_0_z_yzzzzzz_xyzzz, g_0_z_yzzzzzz_xzzzz, g_0_z_yzzzzzz_yyyyy, g_0_z_yzzzzzz_yyyyz, g_0_z_yzzzzzz_yyyzz, g_0_z_yzzzzzz_yyzzz, g_0_z_yzzzzzz_yzzzz, g_0_z_yzzzzzz_zzzzz, g_0_z_zzzzzz_xxxxx, g_0_z_zzzzzz_xxxxxy, g_0_z_zzzzzz_xxxxy, g_0_z_zzzzzz_xxxxyy, g_0_z_zzzzzz_xxxxyz, g_0_z_zzzzzz_xxxxz, g_0_z_zzzzzz_xxxyy, g_0_z_zzzzzz_xxxyyy, g_0_z_zzzzzz_xxxyyz, g_0_z_zzzzzz_xxxyz, g_0_z_zzzzzz_xxxyzz, g_0_z_zzzzzz_xxxzz, g_0_z_zzzzzz_xxyyy, g_0_z_zzzzzz_xxyyyy, g_0_z_zzzzzz_xxyyyz, g_0_z_zzzzzz_xxyyz, g_0_z_zzzzzz_xxyyzz, g_0_z_zzzzzz_xxyzz, g_0_z_zzzzzz_xxyzzz, g_0_z_zzzzzz_xxzzz, g_0_z_zzzzzz_xyyyy, g_0_z_zzzzzz_xyyyyy, g_0_z_zzzzzz_xyyyyz, g_0_z_zzzzzz_xyyyz, g_0_z_zzzzzz_xyyyzz, g_0_z_zzzzzz_xyyzz, g_0_z_zzzzzz_xyyzzz, g_0_z_zzzzzz_xyzzz, g_0_z_zzzzzz_xyzzzz, g_0_z_zzzzzz_xzzzz, g_0_z_zzzzzz_yyyyy, g_0_z_zzzzzz_yyyyyy, g_0_z_zzzzzz_yyyyyz, g_0_z_zzzzzz_yyyyz, g_0_z_zzzzzz_yyyyzz, g_0_z_zzzzzz_yyyzz, g_0_z_zzzzzz_yyyzzz, g_0_z_zzzzzz_yyzzz, g_0_z_zzzzzz_yyzzzz, g_0_z_zzzzzz_yzzzz, g_0_z_zzzzzz_yzzzzz, g_0_z_zzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_yzzzzzz_xxxxx[k] = -g_0_z_zzzzzz_xxxxx[k] * ab_y + g_0_z_zzzzzz_xxxxxy[k];

                g_0_z_yzzzzzz_xxxxy[k] = -g_0_z_zzzzzz_xxxxy[k] * ab_y + g_0_z_zzzzzz_xxxxyy[k];

                g_0_z_yzzzzzz_xxxxz[k] = -g_0_z_zzzzzz_xxxxz[k] * ab_y + g_0_z_zzzzzz_xxxxyz[k];

                g_0_z_yzzzzzz_xxxyy[k] = -g_0_z_zzzzzz_xxxyy[k] * ab_y + g_0_z_zzzzzz_xxxyyy[k];

                g_0_z_yzzzzzz_xxxyz[k] = -g_0_z_zzzzzz_xxxyz[k] * ab_y + g_0_z_zzzzzz_xxxyyz[k];

                g_0_z_yzzzzzz_xxxzz[k] = -g_0_z_zzzzzz_xxxzz[k] * ab_y + g_0_z_zzzzzz_xxxyzz[k];

                g_0_z_yzzzzzz_xxyyy[k] = -g_0_z_zzzzzz_xxyyy[k] * ab_y + g_0_z_zzzzzz_xxyyyy[k];

                g_0_z_yzzzzzz_xxyyz[k] = -g_0_z_zzzzzz_xxyyz[k] * ab_y + g_0_z_zzzzzz_xxyyyz[k];

                g_0_z_yzzzzzz_xxyzz[k] = -g_0_z_zzzzzz_xxyzz[k] * ab_y + g_0_z_zzzzzz_xxyyzz[k];

                g_0_z_yzzzzzz_xxzzz[k] = -g_0_z_zzzzzz_xxzzz[k] * ab_y + g_0_z_zzzzzz_xxyzzz[k];

                g_0_z_yzzzzzz_xyyyy[k] = -g_0_z_zzzzzz_xyyyy[k] * ab_y + g_0_z_zzzzzz_xyyyyy[k];

                g_0_z_yzzzzzz_xyyyz[k] = -g_0_z_zzzzzz_xyyyz[k] * ab_y + g_0_z_zzzzzz_xyyyyz[k];

                g_0_z_yzzzzzz_xyyzz[k] = -g_0_z_zzzzzz_xyyzz[k] * ab_y + g_0_z_zzzzzz_xyyyzz[k];

                g_0_z_yzzzzzz_xyzzz[k] = -g_0_z_zzzzzz_xyzzz[k] * ab_y + g_0_z_zzzzzz_xyyzzz[k];

                g_0_z_yzzzzzz_xzzzz[k] = -g_0_z_zzzzzz_xzzzz[k] * ab_y + g_0_z_zzzzzz_xyzzzz[k];

                g_0_z_yzzzzzz_yyyyy[k] = -g_0_z_zzzzzz_yyyyy[k] * ab_y + g_0_z_zzzzzz_yyyyyy[k];

                g_0_z_yzzzzzz_yyyyz[k] = -g_0_z_zzzzzz_yyyyz[k] * ab_y + g_0_z_zzzzzz_yyyyyz[k];

                g_0_z_yzzzzzz_yyyzz[k] = -g_0_z_zzzzzz_yyyzz[k] * ab_y + g_0_z_zzzzzz_yyyyzz[k];

                g_0_z_yzzzzzz_yyzzz[k] = -g_0_z_zzzzzz_yyzzz[k] * ab_y + g_0_z_zzzzzz_yyyzzz[k];

                g_0_z_yzzzzzz_yzzzz[k] = -g_0_z_zzzzzz_yzzzz[k] * ab_y + g_0_z_zzzzzz_yyzzzz[k];

                g_0_z_yzzzzzz_zzzzz[k] = -g_0_z_zzzzzz_zzzzz[k] * ab_y + g_0_z_zzzzzz_yzzzzz[k];
            }

            /// Set up 2247-2268 components of targeted buffer : cbuffer.data(

            auto g_0_z_zzzzzzz_xxxxx = cbuffer.data(kh_geom_01_off + 2247 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxxxy = cbuffer.data(kh_geom_01_off + 2248 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxxxz = cbuffer.data(kh_geom_01_off + 2249 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxxyy = cbuffer.data(kh_geom_01_off + 2250 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxxyz = cbuffer.data(kh_geom_01_off + 2251 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxxzz = cbuffer.data(kh_geom_01_off + 2252 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxyyy = cbuffer.data(kh_geom_01_off + 2253 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxyyz = cbuffer.data(kh_geom_01_off + 2254 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxyzz = cbuffer.data(kh_geom_01_off + 2255 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xxzzz = cbuffer.data(kh_geom_01_off + 2256 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xyyyy = cbuffer.data(kh_geom_01_off + 2257 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xyyyz = cbuffer.data(kh_geom_01_off + 2258 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xyyzz = cbuffer.data(kh_geom_01_off + 2259 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xyzzz = cbuffer.data(kh_geom_01_off + 2260 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_xzzzz = cbuffer.data(kh_geom_01_off + 2261 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_yyyyy = cbuffer.data(kh_geom_01_off + 2262 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_yyyyz = cbuffer.data(kh_geom_01_off + 2263 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_yyyzz = cbuffer.data(kh_geom_01_off + 2264 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_yyzzz = cbuffer.data(kh_geom_01_off + 2265 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_yzzzz = cbuffer.data(kh_geom_01_off + 2266 * ccomps * dcomps);

            auto g_0_z_zzzzzzz_zzzzz = cbuffer.data(kh_geom_01_off + 2267 * ccomps * dcomps);

            #pragma omp simd aligned(g_0_z_zzzzzz_xxxxx, g_0_z_zzzzzz_xxxxxz, g_0_z_zzzzzz_xxxxy, g_0_z_zzzzzz_xxxxyz, g_0_z_zzzzzz_xxxxz, g_0_z_zzzzzz_xxxxzz, g_0_z_zzzzzz_xxxyy, g_0_z_zzzzzz_xxxyyz, g_0_z_zzzzzz_xxxyz, g_0_z_zzzzzz_xxxyzz, g_0_z_zzzzzz_xxxzz, g_0_z_zzzzzz_xxxzzz, g_0_z_zzzzzz_xxyyy, g_0_z_zzzzzz_xxyyyz, g_0_z_zzzzzz_xxyyz, g_0_z_zzzzzz_xxyyzz, g_0_z_zzzzzz_xxyzz, g_0_z_zzzzzz_xxyzzz, g_0_z_zzzzzz_xxzzz, g_0_z_zzzzzz_xxzzzz, g_0_z_zzzzzz_xyyyy, g_0_z_zzzzzz_xyyyyz, g_0_z_zzzzzz_xyyyz, g_0_z_zzzzzz_xyyyzz, g_0_z_zzzzzz_xyyzz, g_0_z_zzzzzz_xyyzzz, g_0_z_zzzzzz_xyzzz, g_0_z_zzzzzz_xyzzzz, g_0_z_zzzzzz_xzzzz, g_0_z_zzzzzz_xzzzzz, g_0_z_zzzzzz_yyyyy, g_0_z_zzzzzz_yyyyyz, g_0_z_zzzzzz_yyyyz, g_0_z_zzzzzz_yyyyzz, g_0_z_zzzzzz_yyyzz, g_0_z_zzzzzz_yyyzzz, g_0_z_zzzzzz_yyzzz, g_0_z_zzzzzz_yyzzzz, g_0_z_zzzzzz_yzzzz, g_0_z_zzzzzz_yzzzzz, g_0_z_zzzzzz_zzzzz, g_0_z_zzzzzz_zzzzzz, g_0_z_zzzzzzz_xxxxx, g_0_z_zzzzzzz_xxxxy, g_0_z_zzzzzzz_xxxxz, g_0_z_zzzzzzz_xxxyy, g_0_z_zzzzzzz_xxxyz, g_0_z_zzzzzzz_xxxzz, g_0_z_zzzzzzz_xxyyy, g_0_z_zzzzzzz_xxyyz, g_0_z_zzzzzzz_xxyzz, g_0_z_zzzzzzz_xxzzz, g_0_z_zzzzzzz_xyyyy, g_0_z_zzzzzzz_xyyyz, g_0_z_zzzzzzz_xyyzz, g_0_z_zzzzzzz_xyzzz, g_0_z_zzzzzzz_xzzzz, g_0_z_zzzzzzz_yyyyy, g_0_z_zzzzzzz_yyyyz, g_0_z_zzzzzzz_yyyzz, g_0_z_zzzzzzz_yyzzz, g_0_z_zzzzzzz_yzzzz, g_0_z_zzzzzzz_zzzzz, g_zzzzzz_xxxxx, g_zzzzzz_xxxxy, g_zzzzzz_xxxxz, g_zzzzzz_xxxyy, g_zzzzzz_xxxyz, g_zzzzzz_xxxzz, g_zzzzzz_xxyyy, g_zzzzzz_xxyyz, g_zzzzzz_xxyzz, g_zzzzzz_xxzzz, g_zzzzzz_xyyyy, g_zzzzzz_xyyyz, g_zzzzzz_xyyzz, g_zzzzzz_xyzzz, g_zzzzzz_xzzzz, g_zzzzzz_yyyyy, g_zzzzzz_yyyyz, g_zzzzzz_yyyzz, g_zzzzzz_yyzzz, g_zzzzzz_yzzzz, g_zzzzzz_zzzzz  : 64)
            for (size_t k = 0; k < nelems; k++)
            {
                g_0_z_zzzzzzz_xxxxx[k] = g_zzzzzz_xxxxx[k] - g_0_z_zzzzzz_xxxxx[k] * ab_z + g_0_z_zzzzzz_xxxxxz[k];

                g_0_z_zzzzzzz_xxxxy[k] = g_zzzzzz_xxxxy[k] - g_0_z_zzzzzz_xxxxy[k] * ab_z + g_0_z_zzzzzz_xxxxyz[k];

                g_0_z_zzzzzzz_xxxxz[k] = g_zzzzzz_xxxxz[k] - g_0_z_zzzzzz_xxxxz[k] * ab_z + g_0_z_zzzzzz_xxxxzz[k];

                g_0_z_zzzzzzz_xxxyy[k] = g_zzzzzz_xxxyy[k] - g_0_z_zzzzzz_xxxyy[k] * ab_z + g_0_z_zzzzzz_xxxyyz[k];

                g_0_z_zzzzzzz_xxxyz[k] = g_zzzzzz_xxxyz[k] - g_0_z_zzzzzz_xxxyz[k] * ab_z + g_0_z_zzzzzz_xxxyzz[k];

                g_0_z_zzzzzzz_xxxzz[k] = g_zzzzzz_xxxzz[k] - g_0_z_zzzzzz_xxxzz[k] * ab_z + g_0_z_zzzzzz_xxxzzz[k];

                g_0_z_zzzzzzz_xxyyy[k] = g_zzzzzz_xxyyy[k] - g_0_z_zzzzzz_xxyyy[k] * ab_z + g_0_z_zzzzzz_xxyyyz[k];

                g_0_z_zzzzzzz_xxyyz[k] = g_zzzzzz_xxyyz[k] - g_0_z_zzzzzz_xxyyz[k] * ab_z + g_0_z_zzzzzz_xxyyzz[k];

                g_0_z_zzzzzzz_xxyzz[k] = g_zzzzzz_xxyzz[k] - g_0_z_zzzzzz_xxyzz[k] * ab_z + g_0_z_zzzzzz_xxyzzz[k];

                g_0_z_zzzzzzz_xxzzz[k] = g_zzzzzz_xxzzz[k] - g_0_z_zzzzzz_xxzzz[k] * ab_z + g_0_z_zzzzzz_xxzzzz[k];

                g_0_z_zzzzzzz_xyyyy[k] = g_zzzzzz_xyyyy[k] - g_0_z_zzzzzz_xyyyy[k] * ab_z + g_0_z_zzzzzz_xyyyyz[k];

                g_0_z_zzzzzzz_xyyyz[k] = g_zzzzzz_xyyyz[k] - g_0_z_zzzzzz_xyyyz[k] * ab_z + g_0_z_zzzzzz_xyyyzz[k];

                g_0_z_zzzzzzz_xyyzz[k] = g_zzzzzz_xyyzz[k] - g_0_z_zzzzzz_xyyzz[k] * ab_z + g_0_z_zzzzzz_xyyzzz[k];

                g_0_z_zzzzzzz_xyzzz[k] = g_zzzzzz_xyzzz[k] - g_0_z_zzzzzz_xyzzz[k] * ab_z + g_0_z_zzzzzz_xyzzzz[k];

                g_0_z_zzzzzzz_xzzzz[k] = g_zzzzzz_xzzzz[k] - g_0_z_zzzzzz_xzzzz[k] * ab_z + g_0_z_zzzzzz_xzzzzz[k];

                g_0_z_zzzzzzz_yyyyy[k] = g_zzzzzz_yyyyy[k] - g_0_z_zzzzzz_yyyyy[k] * ab_z + g_0_z_zzzzzz_yyyyyz[k];

                g_0_z_zzzzzzz_yyyyz[k] = g_zzzzzz_yyyyz[k] - g_0_z_zzzzzz_yyyyz[k] * ab_z + g_0_z_zzzzzz_yyyyzz[k];

                g_0_z_zzzzzzz_yyyzz[k] = g_zzzzzz_yyyzz[k] - g_0_z_zzzzzz_yyyzz[k] * ab_z + g_0_z_zzzzzz_yyyzzz[k];

                g_0_z_zzzzzzz_yyzzz[k] = g_zzzzzz_yyzzz[k] - g_0_z_zzzzzz_yyzzz[k] * ab_z + g_0_z_zzzzzz_yyzzzz[k];

                g_0_z_zzzzzzz_yzzzz[k] = g_zzzzzz_yzzzz[k] - g_0_z_zzzzzz_yzzzz[k] * ab_z + g_0_z_zzzzzz_yzzzzz[k];

                g_0_z_zzzzzzz_zzzzz[k] = g_zzzzzz_zzzzz[k] - g_0_z_zzzzzz_zzzzz[k] * ab_z + g_0_z_zzzzzz_zzzzzz[k];
            }
        }
    }
}

} // erirec namespace

