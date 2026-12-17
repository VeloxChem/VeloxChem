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

#include "TCOPGradientscreenedcontracted.hpp"

#include <omp.h>

#include <algorithm>
#include <iostream>
#include <unordered_map>
#include <vector>

#include "ErrorHandler.hpp"
#include "GtoFunc.hpp"
#include "GtoInfo.hpp"
#include "MathFunc.hpp"

#define CHUNK_SIZE 4

#define MATH_CONST_PI 3.14159265358979323846

#define MATH_CONST_TWO_OVER_SQRT_PI 1.12837916709551255856

namespace onee {  // onee namespace

auto
computescreenedcontractedTCOPGradient(const             CMolecule& molecule, 
                                      const             CMolecularBasis& basis, 
                                      const double*     point_coords, 
                                      const int         npoints, 
                                      const double*     point_exp, 
                                      const double*     point_amp,
                                      const double*     point_norms,
                                      const double*     point_norm_const,
                                      const double      point_norm_const_max,
                                      const int*        point_atom_ids,
                                      const double*     D,
                                      const int         naos,
                                      const double      tco_tol) -> CDenseMatrix
{
    const auto gto_blocks = gtofunc::make_gto_blocks(basis, molecule);

    errors::assertMsgCritical(
            naos == gtofunc::getNumberOfAtomicOrbitals(gto_blocks),
            std::string("computescreenedcontractedTCOPGradient: Inconsistent number of AOs"));

    auto natoms = molecule.number_of_atoms();
    auto nthreads = omp_get_max_threads();

    std::vector<double> grad_omp(nthreads * natoms * 3, 0.0);
    auto ptr_grad_omp = grad_omp.data();
    
    // points info

    std::vector<double> points_info(npoints * 9);

    for (int c = 0; c < npoints; c++)
    {
        points_info[c + npoints * 0] = point_coords[c * 3 + 0];
        points_info[c + npoints * 1] = point_coords[c * 3 + 1];
        points_info[c + npoints * 2] = point_coords[c * 3 + 2];
        points_info[c + npoints * 3] = point_exp[c];
        points_info[c + npoints * 4] = point_amp[c];
        points_info[c + npoints * 5] = point_norms[c * 3 + 0];
        points_info[c + npoints * 6] = point_norms[c * 3 + 1];
        points_info[c + npoints * 7] = point_norms[c * 3 + 2];
        points_info[c + npoints * 8] = point_norm_const[c];
    }

    double N_max = point_norm_const_max;

    // gto blocks

    int s_prim_count = 0;
    int p_prim_count = 0;
    int d_prim_count = 0;
    int f_prim_count = 0;

    int ncgtos_d = 0;
    int naos_cart = 0;

    for (const auto& gto_block : gto_blocks)
    {
        const auto ncgtos = gto_block.number_of_basis_functions();
        const auto npgtos = gto_block.number_of_primitives();

        const auto gto_ang = gto_block.angular_momentum();

        if (gto_ang == 0)
        {
            s_prim_count += npgtos * ncgtos;

            naos_cart += ncgtos;
        }
        else if (gto_ang == 1)
        {
            p_prim_count += npgtos * ncgtos;

            naos_cart += ncgtos * 3;
        }
        else if (gto_ang == 2)
        {
            d_prim_count += npgtos * ncgtos;

            ncgtos_d += ncgtos;

            naos_cart += ncgtos * 6;
        }
        else if (gto_ang == 3)
        {
            f_prim_count += npgtos * ncgtos;

            naos_cart += ncgtos * 10;
        }
        else
        {
            std::string errangmom("computescreenedcontractedTCOPGradient: Only implemented up to f-orbitals");

            errors::assertMsgCritical(false, errangmom);
        }
    }

    // Cartesian to spherical index mapping for P and D

    std::unordered_map<int, std::vector<std::pair<int, double>>> cart_sph_p;
    std::unordered_map<int, std::vector<std::pair<int, double>>> cart_sph_d;
    std::unordered_map<int, std::vector<std::pair<int, double>>> cart_sph_f;

    for (const auto& gto_block : gto_blocks)
    {
        const auto gto_ang = gto_block.angular_momentum();

        if (gto_ang == 1)
        {
            auto p_map = gto_block.getCartesianToSphericalMappingForP();

            for (const auto& [cart_ind, sph_ind_coef] : p_map)
            {
                cart_sph_p[cart_ind] = sph_ind_coef;
            }
        }
        else if (gto_ang == 2)
        {
            auto d_map = gto_block.getCartesianToSphericalMappingForD();

            for (const auto& [cart_ind, sph_ind_coef] : d_map)
            {
                cart_sph_d[cart_ind] = sph_ind_coef;
            }
        }
        else if (gto_ang == 3)
        {
            auto f_map = gto_block.getCartesianToSphericalMappingForF(ncgtos_d);

            for (const auto& [cart_ind, sph_ind_coef] : f_map)
            {
                cart_sph_f[cart_ind] = sph_ind_coef;
            }
        }
    }

    // Cartesian AO to atom mapping

    std::vector<int> cart_ao_to_atom_ids(naos_cart);

    for (int iatom = 0; iatom < natoms; iatom++)
    {
        std::vector<int> atomidx({iatom});

        const auto atom_gto_blocks = gtofunc::make_gto_blocks(basis, molecule, atomidx);

        for (const auto& atom_gto_block : atom_gto_blocks)
        {
            const auto gto_ao_inds = atom_gto_block.getAtomicOrbitalsIndexesForCartesian(ncgtos_d);

            for (const auto aoidx : gto_ao_inds)
            {
                cart_ao_to_atom_ids[aoidx] = iatom;
            }
        }
    }

    // S gto block

    std::vector<double> s_prim_info(5 * s_prim_count);
    std::vector<int>    s_prim_aoinds(1 * s_prim_count);

    gtoinfo::updatePrimitiveInfoForS(s_prim_info.data(), s_prim_aoinds.data(), s_prim_count, gto_blocks);

    // P gto block

    std::vector<double> p_prim_info(5 * p_prim_count);
    std::vector<int>    p_prim_aoinds(3 * p_prim_count);

    gtoinfo::updatePrimitiveInfoForP(p_prim_info.data(), p_prim_aoinds.data(), p_prim_count, gto_blocks);

    // D gto block

    std::vector<double> d_prim_info(5 * d_prim_count);
    std::vector<int>    d_prim_aoinds(6 * d_prim_count);

    gtoinfo::updatePrimitiveInfoForD(d_prim_info.data(), d_prim_aoinds.data(), d_prim_count, gto_blocks);

    // F gto block

    std::vector<double> f_prim_info(5 * f_prim_count);
    std::vector<int>    f_prim_aoinds(10 * f_prim_count);

    gtoinfo::updatePrimitiveInfoForF(f_prim_info.data(), f_prim_aoinds.data(), f_prim_count, gto_blocks, ncgtos_d);

    // primitive pairs

    std::vector<std::tuple<int, int>> pair_inds_ss;
    std::vector<std::tuple<int, int>> pair_inds_sp;
    std::vector<std::tuple<int, int>> pair_inds_sd;
    std::vector<std::tuple<int, int>> pair_inds_sf;
    std::vector<std::tuple<int, int>> pair_inds_pp;
    std::vector<std::tuple<int, int>> pair_inds_pd;
    std::vector<std::tuple<int, int>> pair_inds_pf;
    std::vector<std::tuple<int, int>> pair_inds_dd;
    std::vector<std::tuple<int, int>> pair_inds_df;
    std::vector<std::tuple<int, int>> pair_inds_ff;

    for (int i = 0; i < s_prim_count; i++)
    {
        // S-S gto block pair

        for (int j = i; j < s_prim_count; j++)
        {
            pair_inds_ss.push_back(std::make_tuple(i, j));
        }

        // S-P gto block pair

        for (int j = 0; j < p_prim_count; j++)
        {
            for (int s = 0; s < 3; s++)
            {
                pair_inds_sp.push_back(std::make_tuple(i, j * 3 + s));
            }
        }

        // S-D gto block pair

        for (int j = 0; j < d_prim_count; j++)
        {
            for (int s = 0; s < 6; s++)
            {
                pair_inds_sd.push_back(std::make_tuple(i, j * 6 + s));
            }
        }

        // S-F gto block pair

        for (int j = 0; j < f_prim_count; j++)
        {
            for (int s = 0; s < 10; s++)
            {
                pair_inds_sf.push_back(std::make_tuple(i, j * 10 + s));
            }
        }
    }

    for (int i = 0; i < p_prim_count; i++)
    {
        // P-P gto block pair

        for (int j = i; j < p_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 3; i_cart++)
            {
                auto j_cart_start = (j == i ? i_cart : 0);

                for (int j_cart = j_cart_start; j_cart < 3; j_cart++)
                {
                    pair_inds_pp.push_back(std::make_tuple(i * 3 + i_cart, j * 3 + j_cart));
                }
            }
        }

        // P-D gto block pair

        for (int j = 0; j < d_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 3; i_cart++)
            {
                for (int j_cart = 0; j_cart < 6; j_cart++)
                {
                    pair_inds_pd.push_back(std::make_tuple(i * 3 + i_cart, j * 6 + j_cart));
                }
            }
        }

        // P-F gto block pair

        for (int j = 0; j < f_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 3; i_cart++)
            {
                for (int j_cart = 0; j_cart < 10; j_cart++)
                {
                    pair_inds_pf.push_back(std::make_tuple(i * 3 + i_cart, j * 10 + j_cart));
                }
            }
        }
    }

    for (int i = 0; i < d_prim_count; i++)
    {
        // D-D gto block pair

        for (int j = i; j < d_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 6; i_cart++)
            {
                auto j_cart_start = (j == i ? i_cart : 0);

                for (int j_cart = j_cart_start; j_cart < 6; j_cart++)
                {
                    pair_inds_dd.push_back(std::make_tuple(i * 6 + i_cart, j * 6 + j_cart));
                }
            }
        }

        // D-F gto block pair

        for (int j = 0; j < f_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 6; i_cart++)
            {
                for (int j_cart = 0; j_cart < 10; j_cart++)
                {
                    pair_inds_df.push_back(std::make_tuple(i * 6 + i_cart, j * 10 + j_cart));
                }
            }
        }
    }

    for (int i = 0; i < f_prim_count; i++)
    {
        // F-F gto block pair

        for (int j = i; j < f_prim_count; j++)
        {
            for (int i_cart = 0; i_cart < 10; i_cart++)
            {
                auto j_cart_start = (j == i ? i_cart : 0);

                for (int j_cart = j_cart_start; j_cart < 10; j_cart++)
                {
                    pair_inds_ff.push_back(std::make_tuple(i * 10 + i_cart, j * 10 + j_cart));
                }
            }
        }
    }

    const auto ss_prim_pair_count = static_cast<int>(pair_inds_ss.size());
    const auto sp_prim_pair_count = static_cast<int>(pair_inds_sp.size());
    const auto sd_prim_pair_count = static_cast<int>(pair_inds_sd.size());
    const auto sf_prim_pair_count = static_cast<int>(pair_inds_sf.size());
    const auto pp_prim_pair_count = static_cast<int>(pair_inds_pp.size());
    const auto pd_prim_pair_count = static_cast<int>(pair_inds_pd.size());
    const auto pf_prim_pair_count = static_cast<int>(pair_inds_pf.size());
    const auto dd_prim_pair_count = static_cast<int>(pair_inds_dd.size());
    const auto df_prim_pair_count = static_cast<int>(pair_inds_df.size());
    const auto ff_prim_pair_count = static_cast<int>(pair_inds_ff.size());

    const double delta[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

    const int d_cart_inds[6][2] = {
        {0,0}, {0,1}, {0,2},
        {1,1}, {1,2},
        {2,2}
    };

    const int f_cart_inds[10][3] = {
        {0,0,0}, {0,0,1}, {0,0,2}, {0,1,1}, {0,1,2}, {0,2,2},
        {1,1,1}, {1,1,2}, {1,2,2},
        {2,2,2}
    };

    // auto-generated code begins here

    // S-S block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < ss_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_ss[ij]);
        const auto j = std::get<1>(pair_inds_ss[ij]);

        const auto a_i = s_prim_info[i + s_prim_count * 0];
        const auto c_i = s_prim_info[i + s_prim_count * 1];
        const auto x_i = s_prim_info[i + s_prim_count * 2];
        const auto y_i = s_prim_info[i + s_prim_count * 3];
        const auto z_i = s_prim_info[i + s_prim_count * 4];

        const auto a_j = s_prim_info[j + s_prim_count * 0];
        const auto c_j = s_prim_info[j + s_prim_count * 1];
        const auto x_j = s_prim_info[j + s_prim_count * 2];
        const auto y_j = s_prim_info[j + s_prim_count * 3];
        const auto z_j = s_prim_info[j + s_prim_count * 4];


        const auto i_cgto = s_prim_aoinds[i];
        const auto j_cgto = s_prim_aoinds[j];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};




            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        2.0 * a_i * (
                            GA_n
                        )

                    )

                    + G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_i * (
                            delta[m][n]
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        2.0 * a_j * (
                            GB_n
                        )

                    )

                    + G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n]
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                {
                    auto i_cgto_sph = i_cgto;
                    double i_coef_sph = 1.0;

                    {
                        auto j_cgto_sph = j_cgto;
                        double j_coef_sph = 1.0;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = ((i == j) ? Dij : (Dij + Dji));

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // S-P block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < sp_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_sp[ij]);
        const auto j = std::get<1>(pair_inds_sp[ij]);

        const auto a_i = s_prim_info[i + s_prim_count * 0];
        const auto c_i = s_prim_info[i + s_prim_count * 1];
        const auto x_i = s_prim_info[i + s_prim_count * 2];
        const auto y_i = s_prim_info[i + s_prim_count * 3];
        const auto z_i = s_prim_info[i + s_prim_count * 4];

        const auto a_j = p_prim_info[j / 3 + p_prim_count * 0];
        const auto c_j = p_prim_info[j / 3 + p_prim_count * 1];
        const auto x_j = p_prim_info[j / 3 + p_prim_count * 2];
        const auto y_j = p_prim_info[j / 3 + p_prim_count * 3];
        const auto z_j = p_prim_info[j / 3 + p_prim_count * 4];

        const auto b0 = j % 3;

        const auto i_cgto = s_prim_aoinds[i];
        const auto j_cgto = p_prim_aoinds[(j / 3) + p_prim_count * (j % 3)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};


            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][n]
                        )

                        + 2.0 * a_i * (
                            GA_n * GB_0
                        )

                    )

                    + G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][m] * (GA_n)
                            + delta[m][n] * (GB_0)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-1.0) * (
                            delta[b0][n]
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b0][n]
                        )

                        + 2.0 * a_j * (
                            GB_0 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GB_0)
                            + delta[b0][m] * (GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                {
                    auto i_cgto_sph = i_cgto;
                    double i_coef_sph = 1.0;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_p[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // S-D block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < sd_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_sd[ij]);
        const auto j = std::get<1>(pair_inds_sd[ij]);

        const auto a_i = s_prim_info[i + s_prim_count * 0];
        const auto c_i = s_prim_info[i + s_prim_count * 1];
        const auto x_i = s_prim_info[i + s_prim_count * 2];
        const auto y_i = s_prim_info[i + s_prim_count * 3];
        const auto z_i = s_prim_info[i + s_prim_count * 4];

        const auto a_j = d_prim_info[j / 6 + d_prim_count * 0];
        const auto c_j = d_prim_info[j / 6 + d_prim_count * 1];
        const auto x_j = d_prim_info[j / 6 + d_prim_count * 2];
        const auto y_j = d_prim_info[j / 6 + d_prim_count * 3];
        const auto z_j = d_prim_info[j / 6 + d_prim_count * 4];

        const auto b0 = d_cart_inds[j % 6][0];
        const auto b1 = d_cart_inds[j % 6][1];

        const auto i_cgto = s_prim_aoinds[i];
        const auto j_cgto = d_prim_aoinds[(j / 6) + d_prim_count * (j % 6)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};


            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][b1] * (GA_n)
                            + delta[b1][n] * (GB_0)
                            + delta[b0][n] * (GB_1)
                        )

                        + 2.0 * a_i * (
                            GA_n * GB_0 * GB_1
                        )

                    )

                    + G_ij_00 * (

                        0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m])
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][m] * (GA_n * GB_0)
                            + delta[b0][m] * (GA_n * GB_1)
                            + delta[m][n] * (GB_0 * GB_1)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-1.0) * (
                            delta[b1][n] * (GB_0)
                            + delta[b0][n] * (GB_1)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b1][n] * (GB_0)
                            + delta[b0][n] * (GB_1)
                            + delta[b0][b1] * (GB_n)
                        )

                        + 2.0 * a_j * (
                            GB_0 * GB_1 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m])
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GB_0 * GB_1)
                            + delta[b1][m] * (GB_0 * GB_n)
                            + delta[b0][m] * (GB_1 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                {
                    auto i_cgto_sph = i_cgto;
                    double i_coef_sph = 1.0;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_d[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // S-F block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < sf_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_sf[ij]);
        const auto j = std::get<1>(pair_inds_sf[ij]);

        const auto a_i = s_prim_info[i + s_prim_count * 0];
        const auto c_i = s_prim_info[i + s_prim_count * 1];
        const auto x_i = s_prim_info[i + s_prim_count * 2];
        const auto y_i = s_prim_info[i + s_prim_count * 3];
        const auto z_i = s_prim_info[i + s_prim_count * 4];

        const auto a_j = f_prim_info[j / 10 + f_prim_count * 0];
        const auto c_j = f_prim_info[j / 10 + f_prim_count * 1];
        const auto x_j = f_prim_info[j / 10 + f_prim_count * 2];
        const auto y_j = f_prim_info[j / 10 + f_prim_count * 3];
        const auto z_j = f_prim_info[j / 10 + f_prim_count * 4];

        const auto b0 = f_cart_inds[j % 10][0];
        const auto b1 = f_cart_inds[j % 10][1];
        const auto b2 = f_cart_inds[j % 10][2];

        const auto i_cgto = s_prim_aoinds[i];
        const auto j_cgto = f_prim_aoinds[(j / 10) + f_prim_count * (j % 10)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};


            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);
            const auto GB_2 = (-a_i * rij[b2] + zeta_c * rcj[b2]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2])
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][b2] * (GA_n * GB_0)
                            + delta[b0][b2] * (GA_n * GB_1)
                            + delta[b0][b1] * (GA_n * GB_2)
                            + delta[b2][n] * (GB_0 * GB_1)
                            + delta[b1][n] * (GB_0 * GB_2)
                            + delta[b0][n] * (GB_1 * GB_2)
                        )

                        + 2.0 * a_i * (
                            GA_n * GB_0 * GB_1 * GB_2
                        )

                    )

                    + G_ij_00 * (

                        0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_n)
                            + (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b2][m] * (GA_n * GB_0 * GB_1)
                            + delta[b1][m] * (GA_n * GB_0 * GB_2)
                            + delta[b0][m] * (GA_n * GB_1 * GB_2)
                            + delta[m][n] * (GB_0 * GB_1 * GB_2)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2])
                        )

                        + (-1.0) * (
                            delta[b2][n] * (GB_0 * GB_1)
                            + delta[b1][n] * (GB_0 * GB_2)
                            + delta[b0][n] * (GB_1 * GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2])
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b2][n] * (GB_0 * GB_1)
                            + delta[b1][n] * (GB_0 * GB_2)
                            + delta[b1][b2] * (GB_0 * GB_n)
                            + delta[b0][n] * (GB_1 * GB_2)
                            + delta[b0][b2] * (GB_1 * GB_n)
                            + delta[b0][b1] * (GB_2 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GB_0 * GB_1 * GB_2 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GB_0)
                            + (delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GB_1)
                            + (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GB_2)
                            + (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GB_0 * GB_1 * GB_2)
                            + delta[b2][m] * (GB_0 * GB_1 * GB_n)
                            + delta[b1][m] * (GB_0 * GB_2 * GB_n)
                            + delta[b0][m] * (GB_1 * GB_2 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                {
                    auto i_cgto_sph = i_cgto;
                    double i_coef_sph = 1.0;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_f[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // P-P block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < pp_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_pp[ij]);
        const auto j = std::get<1>(pair_inds_pp[ij]);

        const auto a_i = p_prim_info[i / 3 + p_prim_count * 0];
        const auto c_i = p_prim_info[i / 3 + p_prim_count * 1];
        const auto x_i = p_prim_info[i / 3 + p_prim_count * 2];
        const auto y_i = p_prim_info[i / 3 + p_prim_count * 3];
        const auto z_i = p_prim_info[i / 3 + p_prim_count * 4];

        const auto a_j = p_prim_info[j / 3 + p_prim_count * 0];
        const auto c_j = p_prim_info[j / 3 + p_prim_count * 1];
        const auto x_j = p_prim_info[j / 3 + p_prim_count * 2];
        const auto y_j = p_prim_info[j / 3 + p_prim_count * 3];
        const auto z_j = p_prim_info[j / 3 + p_prim_count * 4];
        const auto a0 = i % 3;

        const auto b0 = j % 3;

        const auto i_cgto = p_prim_aoinds[(i / 3) + p_prim_count * (i % 3)];
        const auto j_cgto = p_prim_aoinds[(j / 3) + p_prim_count * (j % 3)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-1.0) * (
                            delta[a0][n] * (GB_0)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][n] * (GA_0)
                            + delta[a0][b0] * (GA_n)
                            + delta[a0][n] * (GB_0)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_n * GB_0
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a0][n] * delta[b0][m]
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m])
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][m] * (GA_0 * GA_n)
                            + delta[m][n] * (GA_0 * GB_0)
                            + delta[a0][m] * (GA_n * GB_0)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-1.0) * (
                            delta[b0][n] * (GA_0)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b0][n] * (GA_0)
                            + delta[a0][n] * (GB_0)
                            + delta[a0][b0] * (GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GB_0 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a0][m] * delta[b0][n]
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m])
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GB_0)
                            + delta[b0][m] * (GA_0 * GB_n)
                            + delta[a0][m] * (GB_0 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_p[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_p[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = ((i == j) ? Dij : (Dij + Dji));

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // P-D block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < pd_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_pd[ij]);
        const auto j = std::get<1>(pair_inds_pd[ij]);

        const auto a_i = p_prim_info[i / 3 + p_prim_count * 0];
        const auto c_i = p_prim_info[i / 3 + p_prim_count * 1];
        const auto x_i = p_prim_info[i / 3 + p_prim_count * 2];
        const auto y_i = p_prim_info[i / 3 + p_prim_count * 3];
        const auto z_i = p_prim_info[i / 3 + p_prim_count * 4];

        const auto a_j = d_prim_info[j / 6 + d_prim_count * 0];
        const auto c_j = d_prim_info[j / 6 + d_prim_count * 1];
        const auto x_j = d_prim_info[j / 6 + d_prim_count * 2];
        const auto y_j = d_prim_info[j / 6 + d_prim_count * 3];
        const auto z_j = d_prim_info[j / 6 + d_prim_count * 4];
        const auto a0 = i % 3;

        const auto b0 = d_cart_inds[j % 6][0];
        const auto b1 = d_cart_inds[j % 6][1];

        const auto i_cgto = p_prim_aoinds[(i / 3) + p_prim_count * (i % 3)];
        const auto j_cgto = d_prim_aoinds[(j / 6) + d_prim_count * (j % 6)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a0][n] * delta[b0][b1]
                        )

                        + (-1.0) * (
                            delta[a0][n] * (GB_0 * GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1])
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][b1] * (GA_0 * GA_n)
                            + delta[b1][n] * (GA_0 * GB_0)
                            + delta[b0][n] * (GA_0 * GB_1)
                            + delta[a0][b1] * (GA_n * GB_0)
                            + delta[a0][b0] * (GA_n * GB_1)
                            + delta[a0][n] * (GB_0 * GB_1)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_n * GB_0 * GB_1
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a0][n] * delta[b1][m] * (GB_0)
                            + delta[a0][n] * delta[b0][m] * (GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_n)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GB_0)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GB_1)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][m] * (GA_0 * GA_n * GB_0)
                            + delta[b0][m] * (GA_0 * GA_n * GB_1)
                            + delta[m][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a0][m] * (GA_n * GB_0 * GB_1)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n])
                        )

                        + (-1.0) * (
                            delta[b1][n] * (GA_0 * GB_0)
                            + delta[b0][n] * (GA_0 * GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1])
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b1][n] * (GA_0 * GB_0)
                            + delta[b0][n] * (GA_0 * GB_1)
                            + delta[b0][b1] * (GA_0 * GB_n)
                            + delta[a0][n] * (GB_0 * GB_1)
                            + delta[a0][b1] * (GB_0 * GB_n)
                            + delta[a0][b0] * (GB_1 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GB_0 * GB_1 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0)
                            + delta[a0][m] * delta[b1][n] * (GB_0)
                            + delta[a0][m] * delta[b0][n] * (GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GB_0)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GB_0 * GB_1)
                            + delta[b1][m] * (GA_0 * GB_0 * GB_n)
                            + delta[b0][m] * (GA_0 * GB_1 * GB_n)
                            + delta[a0][m] * (GB_0 * GB_1 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_p[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_d[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // P-F block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < pf_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_pf[ij]);
        const auto j = std::get<1>(pair_inds_pf[ij]);

        const auto a_i = p_prim_info[i / 3 + p_prim_count * 0];
        const auto c_i = p_prim_info[i / 3 + p_prim_count * 1];
        const auto x_i = p_prim_info[i / 3 + p_prim_count * 2];
        const auto y_i = p_prim_info[i / 3 + p_prim_count * 3];
        const auto z_i = p_prim_info[i / 3 + p_prim_count * 4];

        const auto a_j = f_prim_info[j / 10 + f_prim_count * 0];
        const auto c_j = f_prim_info[j / 10 + f_prim_count * 1];
        const auto x_j = f_prim_info[j / 10 + f_prim_count * 2];
        const auto y_j = f_prim_info[j / 10 + f_prim_count * 3];
        const auto z_j = f_prim_info[j / 10 + f_prim_count * 4];
        const auto a0 = i % 3;

        const auto b0 = f_cart_inds[j % 10][0];
        const auto b1 = f_cart_inds[j % 10][1];
        const auto b2 = f_cart_inds[j % 10][2];

        const auto i_cgto = p_prim_aoinds[(i / 3) + p_prim_count * (i % 3)];
        const auto j_cgto = f_prim_aoinds[(j / 10) + f_prim_count * (j % 10)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);
            const auto GB_2 = (-a_i * rij[b2] + zeta_c * rcj[b2]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a0][n] * delta[b1][b2] * (GB_0)
                            + delta[a0][n] * delta[b0][b2] * (GB_1)
                            + delta[a0][n] * delta[b0][b1] * (GB_2)
                        )

                        + (-1.0) * (
                            delta[a0][n] * (GB_0 * GB_1 * GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GA_n)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][b2] * (GA_0 * GA_n * GB_0)
                            + delta[b0][b2] * (GA_0 * GA_n * GB_1)
                            + delta[b0][b1] * (GA_0 * GA_n * GB_2)
                            + delta[b2][n] * (GA_0 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GA_n * GB_0 * GB_1)
                            + delta[a0][b1] * (GA_n * GB_0 * GB_2)
                            + delta[a0][b0] * (GA_n * GB_1 * GB_2)
                            + delta[a0][n] * (GB_0 * GB_1 * GB_2)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_n * GB_0 * GB_1 * GB_2
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a0][n] * delta[b2][m] * (GB_0 * GB_1)
                            + delta[a0][n] * delta[b1][m] * (GB_0 * GB_2)
                            + delta[a0][n] * delta[b0][m] * (GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_n)
                            + (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GA_n * GB_0)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GA_n * GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_n * GB_2)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GB_0 * GB_2)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GB_1 * GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b2][m] * (GA_0 * GA_n * GB_0 * GB_1)
                            + delta[b1][m] * (GA_0 * GA_n * GB_0 * GB_2)
                            + delta[b0][m] * (GA_0 * GA_n * GB_1 * GB_2)
                            + delta[m][n] * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[a0][m] * (GA_n * GB_0 * GB_1 * GB_2)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n]) * (GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n]) * (GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n]) * (GB_2)
                        )

                        + (-1.0) * (
                            delta[b2][n] * (GA_0 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GB_1 * GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GB_2)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b2][n] * (GA_0 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GB_0 * GB_2)
                            + delta[b1][b2] * (GA_0 * GB_0 * GB_n)
                            + delta[b0][n] * (GA_0 * GB_1 * GB_2)
                            + delta[b0][b2] * (GA_0 * GB_1 * GB_n)
                            + delta[b0][b1] * (GA_0 * GB_2 * GB_n)
                            + delta[a0][n] * (GB_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GB_0 * GB_1 * GB_n)
                            + delta[a0][b1] * (GB_0 * GB_2 * GB_n)
                            + delta[a0][b0] * (GB_1 * GB_2 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GB_0 * GB_1 * GB_2 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GB_0)
                            + (delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GB_1)
                            + (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GB_2)
                            + delta[a0][m] * delta[b2][n] * (GB_0 * GB_1)
                            + delta[a0][m] * delta[b1][n] * (GB_0 * GB_2)
                            + delta[a0][m] * delta[b0][n] * (GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GB_2)
                            + (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GB_n)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GB_0 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GB_0 * GB_n)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GB_1 * GB_2)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GB_1 * GB_n)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GB_2 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[b2][m] * (GA_0 * GB_0 * GB_1 * GB_n)
                            + delta[b1][m] * (GA_0 * GB_0 * GB_2 * GB_n)
                            + delta[b0][m] * (GA_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][m] * (GB_0 * GB_1 * GB_2 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_p[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_f[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // D-D block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < dd_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_dd[ij]);
        const auto j = std::get<1>(pair_inds_dd[ij]);

        const auto a_i = d_prim_info[i / 6 + d_prim_count * 0];
        const auto c_i = d_prim_info[i / 6 + d_prim_count * 1];
        const auto x_i = d_prim_info[i / 6 + d_prim_count * 2];
        const auto y_i = d_prim_info[i / 6 + d_prim_count * 3];
        const auto z_i = d_prim_info[i / 6 + d_prim_count * 4];

        const auto a_j = d_prim_info[j / 6 + d_prim_count * 0];
        const auto c_j = d_prim_info[j / 6 + d_prim_count * 1];
        const auto x_j = d_prim_info[j / 6 + d_prim_count * 2];
        const auto y_j = d_prim_info[j / 6 + d_prim_count * 3];
        const auto z_j = d_prim_info[j / 6 + d_prim_count * 4];
        const auto a0 = d_cart_inds[i % 6][0];
        const auto a1 = d_cart_inds[i % 6][1];

        const auto b0 = d_cart_inds[j % 6][0];
        const auto b1 = d_cart_inds[j % 6][1];

        const auto i_cgto = d_prim_aoinds[(i / 6) + d_prim_count * (i % 6)];
        const auto j_cgto = d_prim_aoinds[(j / 6) + d_prim_count * (j % 6)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);
            const auto GA_1 = (a_j * rij[a1] + zeta_c * rci[a1]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            delta[a1][n] * delta[b0][b1] * (GA_0)
                            + delta[a0][n] * delta[b0][b1] * (GA_1)
                            + (delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0)
                            + (delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1)
                        )

                        + (-1.0) * (
                            delta[a1][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GA_n)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b0][b1] * (GA_0 * GA_1 * GA_n)
                            + delta[b1][n] * (GA_0 * GA_1 * GB_0)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1)
                            + delta[a1][b1] * (GA_0 * GA_n * GB_0)
                            + delta[a1][b0] * (GA_0 * GA_n * GB_1)
                            + delta[a1][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a0][b1] * (GA_1 * GA_n * GB_0)
                            + delta[a0][b0] * (GA_1 * GA_n * GB_1)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1)
                            + delta[a0][a1] * (GA_n * GB_0 * GB_1)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_1 * GA_n * GB_0 * GB_1
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a1][n] * delta[b1][m] * (GA_0 * GB_0)
                            + delta[a1][n] * delta[b0][m] * (GA_0 * GB_1)
                            + delta[a0][n] * delta[b1][m] * (GA_1 * GB_0)
                            + delta[a0][n] * delta[b0][m] * (GA_1 * GB_1)
                            + (delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GA_n)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GA_n)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GB_1)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GA_n * GB_0)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GA_n * GB_1)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][m] * (GA_0 * GA_1 * GA_n * GB_0)
                            + delta[b0][m] * (GA_0 * GA_1 * GA_n * GB_1)
                            + delta[m][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[a1][m] * (GA_0 * GA_n * GB_0 * GB_1)
                            + delta[a0][m] * (GA_1 * GA_n * GB_0 * GB_1)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.5) / (zeta + zeta_c) * (
                            (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n]) * (GA_1)
                            + delta[a0][a1] * delta[b1][n] * (GB_0)
                            + delta[a0][a1] * delta[b0][n] * (GB_1)
                        )

                        + (-1.0) * (
                            delta[b1][n] * (GA_0 * GA_1 * GB_0)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b1][n] * (GA_0 * GA_1 * GB_0)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1)
                            + delta[b0][b1] * (GA_0 * GA_1 * GB_n)
                            + delta[a1][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a1][b1] * (GA_0 * GB_0 * GB_n)
                            + delta[a1][b0] * (GA_0 * GB_1 * GB_n)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1)
                            + delta[a0][b1] * (GA_1 * GB_0 * GB_n)
                            + delta[a0][b0] * (GA_1 * GB_1 * GB_n)
                            + delta[a0][a1] * (GB_0 * GB_1 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GA_1 * GB_0 * GB_1 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1)
                            + delta[a1][m] * delta[b1][n] * (GA_0 * GB_0)
                            + delta[a1][m] * delta[b0][n] * (GA_0 * GB_1)
                            + delta[a0][m] * delta[b1][n] * (GA_1 * GB_0)
                            + delta[a0][m] * delta[b0][n] * (GA_1 * GB_1)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GB_1)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GB_n)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GB_n)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GB_0 * GB_n)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GB_1 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[b1][m] * (GA_0 * GA_1 * GB_0 * GB_n)
                            + delta[b0][m] * (GA_0 * GA_1 * GB_1 * GB_n)
                            + delta[a1][m] * (GA_0 * GB_0 * GB_1 * GB_n)
                            + delta[a0][m] * (GA_1 * GB_0 * GB_1 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_d[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_d[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = ((i == j) ? Dij : (Dij + Dji));

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // D-F block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < df_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_df[ij]);
        const auto j = std::get<1>(pair_inds_df[ij]);

        const auto a_i = d_prim_info[i / 6 + d_prim_count * 0];
        const auto c_i = d_prim_info[i / 6 + d_prim_count * 1];
        const auto x_i = d_prim_info[i / 6 + d_prim_count * 2];
        const auto y_i = d_prim_info[i / 6 + d_prim_count * 3];
        const auto z_i = d_prim_info[i / 6 + d_prim_count * 4];

        const auto a_j = f_prim_info[j / 10 + f_prim_count * 0];
        const auto c_j = f_prim_info[j / 10 + f_prim_count * 1];
        const auto x_j = f_prim_info[j / 10 + f_prim_count * 2];
        const auto y_j = f_prim_info[j / 10 + f_prim_count * 3];
        const auto z_j = f_prim_info[j / 10 + f_prim_count * 4];
        const auto a0 = d_cart_inds[i % 6][0];
        const auto a1 = d_cart_inds[i % 6][1];

        const auto b0 = f_cart_inds[j % 10][0];
        const auto b1 = f_cart_inds[j % 10][1];
        const auto b2 = f_cart_inds[j % 10][2];

        const auto i_cgto = d_prim_aoinds[(i / 6) + d_prim_count * (i % 6)];
        const auto j_cgto = f_prim_aoinds[(j / 10) + f_prim_count * (j % 10)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);
            const auto GA_1 = (a_j * rij[a1] + zeta_c * rci[a1]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);
            const auto GB_2 = (-a_i * rij[b2] + zeta_c * rcj[b2]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a1][n] * delta[b1][b2] * (GA_0 * GB_0)
                            + delta[a1][n] * delta[b0][b2] * (GA_0 * GB_1)
                            + delta[a1][n] * delta[b0][b1] * (GA_0 * GB_2)
                            + delta[a0][n] * delta[b1][b2] * (GA_1 * GB_0)
                            + delta[a0][n] * delta[b0][b2] * (GA_1 * GB_1)
                            + delta[a0][n] * delta[b0][b1] * (GA_1 * GB_2)
                            + (delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GB_0 * GB_1)
                            + (delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0 * GB_2)
                            + (delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1 * GB_2)
                        )

                        + (-1.0) * (
                            delta[a1][n] * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b0] * delta[b1][b2] + delta[a1][b1] * delta[b0][b2] + delta[a1][b2] * delta[b0][b1]) * (GA_0 * GA_n)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n] + delta[a1][n] * delta[b1][b2]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n] + delta[a1][n] * delta[b0][b2]) * (GA_0 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0 * GB_2)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GA_1 * GA_n)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GA_1 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1 * GB_2)
                            + (delta[a0][a1] * delta[b1][b2] + delta[a0][b1] * delta[a1][b2] + delta[a0][b2] * delta[a1][b1]) * (GA_n * GB_0)
                            + (delta[a0][a1] * delta[b0][b2] + delta[a0][b0] * delta[a1][b2] + delta[a0][b2] * delta[a1][b0]) * (GA_n * GB_1)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GA_n * GB_2)
                            + (delta[a0][a1] * delta[b2][n] + delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1 * GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][b2] * (GA_0 * GA_1 * GA_n * GB_0)
                            + delta[b0][b2] * (GA_0 * GA_1 * GA_n * GB_1)
                            + delta[b0][b1] * (GA_0 * GA_1 * GA_n * GB_2)
                            + delta[b2][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1 * GB_2)
                            + delta[a1][b2] * (GA_0 * GA_n * GB_0 * GB_1)
                            + delta[a1][b1] * (GA_0 * GA_n * GB_0 * GB_2)
                            + delta[a1][b0] * (GA_0 * GA_n * GB_1 * GB_2)
                            + delta[a1][n] * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GA_1 * GA_n * GB_0 * GB_1)
                            + delta[a0][b1] * (GA_1 * GA_n * GB_0 * GB_2)
                            + delta[a0][b0] * (GA_1 * GA_n * GB_1 * GB_2)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a0][a1] * (GA_n * GB_0 * GB_1 * GB_2)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_1 * GA_n * GB_0 * GB_1 * GB_2
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1)
                            + (delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GB_0)
                            + (delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GB_1)
                            + (delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a1][n] * delta[b2][m] * (GA_0 * GB_0 * GB_1)
                            + delta[a1][n] * delta[b1][m] * (GA_0 * GB_0 * GB_2)
                            + delta[a1][n] * delta[b0][m] * (GA_0 * GB_1 * GB_2)
                            + delta[a0][n] * delta[b2][m] * (GA_1 * GB_0 * GB_1)
                            + delta[a0][n] * delta[b1][m] * (GA_1 * GB_0 * GB_2)
                            + delta[a0][n] * delta[b0][m] * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[b0][b1]) * (GA_n)
                            + (delta[a0][a1] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b1] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GB_0)
                            + (delta[a0][a1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b0] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GB_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1 * GA_n)
                            + (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GB_2)
                            + (delta[a1][b1] * delta[b2][m] + delta[a1][b2] * delta[b1][m] + delta[a1][m] * delta[b1][b2]) * (GA_0 * GA_n * GB_0)
                            + (delta[a1][b0] * delta[b2][m] + delta[a1][b2] * delta[b0][m] + delta[a1][m] * delta[b0][b2]) * (GA_0 * GA_n * GB_1)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GA_n * GB_2)
                            + (delta[a1][b2] * delta[m][n] + delta[a1][m] * delta[b2][n] + delta[a1][n] * delta[b2][m]) * (GA_0 * GB_0 * GB_1)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GB_0 * GB_2)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GB_1 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GA_1 * GA_n * GB_0)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GA_1 * GA_n * GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GA_n * GB_2)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GA_1 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GB_0 * GB_2)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b2][m] + delta[a0][b2] * delta[a1][m] + delta[a0][m] * delta[a1][b2]) * (GA_n * GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GA_n * GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GA_n * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1 * GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b2][m] * (GA_0 * GA_1 * GA_n * GB_0 * GB_1)
                            + delta[b1][m] * (GA_0 * GA_1 * GA_n * GB_0 * GB_2)
                            + delta[b0][m] * (GA_0 * GA_1 * GA_n * GB_1 * GB_2)
                            + delta[m][n] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a1][m] * (GA_0 * GA_n * GB_0 * GB_1 * GB_2)
                            + delta[a0][m] * (GA_1 * GA_n * GB_0 * GB_1 * GB_2)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n])
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n]) * (GA_0 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n]) * (GA_0 * GB_2)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n]) * (GA_1 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n]) * (GA_1 * GB_2)
                            + delta[a0][a1] * delta[b2][n] * (GB_0 * GB_1)
                            + delta[a0][a1] * delta[b1][n] * (GB_0 * GB_2)
                            + delta[a0][a1] * delta[b0][n] * (GB_1 * GB_2)
                        )

                        + (-1.0) * (
                            delta[b2][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1])
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n] + delta[a1][n] * delta[b1][b2]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n] + delta[a1][n] * delta[b0][b2]) * (GA_0 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0 * GB_2)
                            + (delta[a1][b0] * delta[b1][b2] + delta[a1][b1] * delta[b0][b2] + delta[a1][b2] * delta[b0][b1]) * (GA_0 * GB_n)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GA_1 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1 * GB_2)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GA_1 * GB_n)
                            + (delta[a0][a1] * delta[b2][n] + delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b1][b2] + delta[a0][b1] * delta[a1][b2] + delta[a0][b2] * delta[a1][b1]) * (GB_0 * GB_n)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b0][b2] + delta[a0][b0] * delta[a1][b2] + delta[a0][b2] * delta[a1][b0]) * (GB_1 * GB_n)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GB_2 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b2][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GB_0 * GB_2)
                            + delta[b1][b2] * (GA_0 * GA_1 * GB_0 * GB_n)
                            + delta[b0][n] * (GA_0 * GA_1 * GB_1 * GB_2)
                            + delta[b0][b2] * (GA_0 * GA_1 * GB_1 * GB_n)
                            + delta[b0][b1] * (GA_0 * GA_1 * GB_2 * GB_n)
                            + delta[a1][n] * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[a1][b2] * (GA_0 * GB_0 * GB_1 * GB_n)
                            + delta[a1][b1] * (GA_0 * GB_0 * GB_2 * GB_n)
                            + delta[a1][b0] * (GA_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][n] * (GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GA_1 * GB_0 * GB_1 * GB_n)
                            + delta[a0][b1] * (GA_1 * GB_0 * GB_2 * GB_n)
                            + delta[a0][b0] * (GA_1 * GB_1 * GB_2 * GB_n)
                            + delta[a0][a1] * (GB_0 * GB_1 * GB_2 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GA_1 * GB_0 * GB_1 * GB_2 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2]) * (GA_1)
                            + (delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n]) * (GB_0)
                            + (delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n]) * (GB_1)
                            + (delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n]) * (GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_0)
                            + (delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_1)
                            + (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GB_2)
                            + delta[a1][m] * delta[b2][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a1][m] * delta[b1][n] * (GA_0 * GB_0 * GB_2)
                            + delta[a1][m] * delta[b0][n] * (GA_0 * GB_1 * GB_2)
                            + delta[a0][m] * delta[b2][n] * (GA_1 * GB_0 * GB_1)
                            + delta[a0][m] * delta[b1][n] * (GA_1 * GB_0 * GB_2)
                            + delta[a0][m] * delta[b0][n] * (GA_1 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0)
                            + (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1)
                            + (delta[a0][a1] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b1] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GB_0)
                            + (delta[a0][a1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b0] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GB_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GB_2)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[b0][b1]) * (GB_n)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GB_2)
                            + (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1 * GB_n)
                            + (delta[a1][b2] * delta[m][n] + delta[a1][m] * delta[b2][n] + delta[a1][n] * delta[b2][m]) * (GA_0 * GB_0 * GB_1)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GB_0 * GB_2)
                            + (delta[a1][b1] * delta[b2][m] + delta[a1][b2] * delta[b1][m] + delta[a1][m] * delta[b1][b2]) * (GA_0 * GB_0 * GB_n)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GB_1 * GB_2)
                            + (delta[a1][b0] * delta[b2][m] + delta[a1][b2] * delta[b0][m] + delta[a1][m] * delta[b0][b2]) * (GA_0 * GB_1 * GB_n)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GB_2 * GB_n)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GA_1 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GB_0 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GA_1 * GB_0 * GB_n)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GA_1 * GB_1 * GB_n)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GB_0 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b2][m] + delta[a0][b2] * delta[a1][m] + delta[a0][m] * delta[a1][b2]) * (GB_0 * GB_1 * GB_n)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GB_0 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GB_1 * GB_2 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[b2][m] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_n)
                            + delta[b1][m] * (GA_0 * GA_1 * GB_0 * GB_2 * GB_n)
                            + delta[b0][m] * (GA_0 * GA_1 * GB_1 * GB_2 * GB_n)
                            + delta[a1][m] * (GA_0 * GB_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][m] * (GA_1 * GB_0 * GB_1 * GB_2 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_d[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_f[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = (Dij + Dji);

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }


    // F-F block

    #pragma omp parallel for schedule(dynamic, CHUNK_SIZE)
    for (int ij = 0; ij < ff_prim_pair_count; ij++)
    {
        const auto thread_id = omp_get_thread_num();

        const auto i = std::get<0>(pair_inds_ff[ij]);
        const auto j = std::get<1>(pair_inds_ff[ij]);

        const auto a_i = f_prim_info[i / 10 + f_prim_count * 0];
        const auto c_i = f_prim_info[i / 10 + f_prim_count * 1];
        const auto x_i = f_prim_info[i / 10 + f_prim_count * 2];
        const auto y_i = f_prim_info[i / 10 + f_prim_count * 3];
        const auto z_i = f_prim_info[i / 10 + f_prim_count * 4];

        const auto a_j = f_prim_info[j / 10 + f_prim_count * 0];
        const auto c_j = f_prim_info[j / 10 + f_prim_count * 1];
        const auto x_j = f_prim_info[j / 10 + f_prim_count * 2];
        const auto y_j = f_prim_info[j / 10 + f_prim_count * 3];
        const auto z_j = f_prim_info[j / 10 + f_prim_count * 4];
        const auto a0 = f_cart_inds[i % 10][0];
        const auto a1 = f_cart_inds[i % 10][1];
        const auto a2 = f_cart_inds[i % 10][2];

        const auto b0 = f_cart_inds[j % 10][0];
        const auto b1 = f_cart_inds[j % 10][1];
        const auto b2 = f_cart_inds[j % 10][2];

        const auto i_cgto = f_prim_aoinds[(i / 10) + f_prim_count * (i % 10)];
        const auto j_cgto = f_prim_aoinds[(j / 10) + f_prim_count * (j % 10)];

        const auto i_atom = cart_ao_to_atom_ids[i_cgto];
        const auto j_atom = cart_ao_to_atom_ids[j_cgto];

        const double rij[3] = {x_j - x_i, y_j - y_i, z_j - z_i};

        const auto r2_ij = rij[0] * rij[0] + rij[1] * rij[1] + rij[2] * rij[2];

        const auto S_ij_00 = c_i * c_j * std::pow(MATH_CONST_PI / (a_i + a_j), 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        const auto zeta = a_i + a_j;

        const auto S_ij_00_norm = std::pow(4 * a_i * a_j, 0.75) / std::pow(a_i + a_j, 1.5) * std::exp(-a_i * a_j / (a_i + a_j) * r2_ij);

        // J. Chem. Theory Comput. (2025) 21 (2): 747-761

        if (N_max * S_ij_00_norm < tco_tol) continue;


        // J. Chem. Phys. 84, 3963-3974 (1986)

        for (int c = 0; c < npoints; c++)
        {
            const auto x_c = points_info[c + npoints * 0];
            const auto y_c = points_info[c + npoints * 1];
            const auto z_c = points_info[c + npoints * 2];
            const auto zeta_c = points_info[c + npoints * 3];
            const auto p_c = points_info[c + npoints * 4];
            const auto nx_c = points_info[c + npoints * 5];
            const auto ny_c = points_info[c + npoints * 6];
            const auto nz_c = points_info[c + npoints * 7];
            const auto N_c = points_info[c + npoints * 8];
            const auto atom_c = point_atom_ids[c];

            const double n_c[3] = {nx_c, ny_c, nz_c};

            const double PC[3] = {(a_i * x_i + a_j * x_j) / (a_i + a_j) - x_c,
                                  (a_i * y_i + a_j * y_j) / (a_i + a_j) - y_c,
                                  (a_i * z_i + a_j * z_j) / (a_i + a_j) - z_c};

            const auto r2_PC = PC[0] * PC[0] + PC[1] * PC[1] + PC[2] * PC[2];

            const double rci[3] = {x_c - x_i, y_c - y_i, z_c - z_i};

            const double rcj[3] = {x_c - x_j, y_c - y_j, z_c - z_j};

            const auto G_ij_00 = std::pow((a_i + a_j) / (a_i + a_j + zeta_c), 1.5) * std::exp(-(a_i + a_j) * zeta_c / (a_i + a_j + zeta_c) * r2_PC);

            const double GC[3] = {(a_i * x_i + a_j * x_j + zeta_c * x_c) / (a_i +  a_j + zeta_c) - x_c,
                            (a_i * y_i + a_j * y_j + zeta_c * y_c) / (a_i + a_j + zeta_c) - y_c,
                            (a_i * z_i + a_j * z_j + zeta_c * z_c) / (a_i + a_j + zeta_c) - z_c};

            const auto GA_0 = (a_j * rij[a0] + zeta_c * rci[a0]) / (a_i + a_j + zeta_c);
            const auto GA_1 = (a_j * rij[a1] + zeta_c * rci[a1]) / (a_i + a_j + zeta_c);
            const auto GA_2 = (a_j * rij[a2] + zeta_c * rci[a2]) / (a_i + a_j + zeta_c);

            const auto GB_0 = (-a_i * rij[b0] + zeta_c * rcj[b0]) / (a_i + a_j + zeta_c);
            const auto GB_1 = (-a_i * rij[b1] + zeta_c * rcj[b1]) / (a_i + a_j + zeta_c);
            const auto GB_2 = (-a_i * rij[b2] + zeta_c * rcj[b2]) / (a_i + a_j + zeta_c);


            for (int n = 0; n < 3; n++)
            {
                const auto GA_n = (a_j * rij[n] + zeta_c * rci[n]) / (a_i + a_j + zeta_c) ;
                const auto GB_n = (-a_i * rij[n] + zeta_c * rcj[n]) / (a_i + a_j + zeta_c) ;

                double tco_p_n_grad_i = 0.0;
                double tco_p_n_grad_j = 0.0;

                for (int m = 0; m < 3; m++)
                    {
                
                        tco_p_n_grad_i -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a1][n] * delta[a2][b2] * delta[b0][b1]) * (GA_0)
                            + (delta[a0][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a2][b2] * delta[b0][b1]) * (GA_1)
                            + (delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1]) * (GA_2)
                            + (delta[a0][a1] * delta[a2][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b1]) * (GB_0)
                            + (delta[a0][a1] * delta[a2][n] * delta[b0][b2] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0]) * (GB_1)
                            + (delta[a0][a1] * delta[a2][n] * delta[b0][b1] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] + delta[a0][n] * delta[a1][b1] * delta[a2][b0]) * (GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a2][n] * delta[b1][b2] * (GA_0 * GA_1 * GB_0)
                            + delta[a2][n] * delta[b0][b2] * (GA_0 * GA_1 * GB_1)
                            + delta[a2][n] * delta[b0][b1] * (GA_0 * GA_1 * GB_2)
                            + delta[a1][n] * delta[b1][b2] * (GA_0 * GA_2 * GB_0)
                            + delta[a1][n] * delta[b0][b2] * (GA_0 * GA_2 * GB_1)
                            + delta[a1][n] * delta[b0][b1] * (GA_0 * GA_2 * GB_2)
                            + (delta[a1][b2] * delta[a2][n] + delta[a1][n] * delta[a2][b2]) * (GA_0 * GB_0 * GB_1)
                            + (delta[a1][b1] * delta[a2][n] + delta[a1][n] * delta[a2][b1]) * (GA_0 * GB_0 * GB_2)
                            + (delta[a1][b0] * delta[a2][n] + delta[a1][n] * delta[a2][b0]) * (GA_0 * GB_1 * GB_2)
                            + delta[a0][n] * delta[b1][b2] * (GA_1 * GA_2 * GB_0)
                            + delta[a0][n] * delta[b0][b2] * (GA_1 * GA_2 * GB_1)
                            + delta[a0][n] * delta[b0][b1] * (GA_1 * GA_2 * GB_2)
                            + (delta[a0][b2] * delta[a2][n] + delta[a0][n] * delta[a2][b2]) * (GA_1 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[a2][n] + delta[a0][n] * delta[a2][b1]) * (GA_1 * GB_0 * GB_2)
                            + (delta[a0][b0] * delta[a2][n] + delta[a0][n] * delta[a2][b0]) * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GA_2 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GA_2 * GB_0 * GB_2)
                            + (delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GA_2 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][n] + delta[a0][a2] * delta[a1][n] + delta[a0][n] * delta[a1][a2]) * (GB_0 * GB_1 * GB_2)
                        )

                        + (-1.0) * (
                            delta[a2][n] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a1][n] * (GA_0 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a0][n] * (GA_1 * GA_2 * GB_0 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a1][b2] * delta[a2][b1] * delta[b0][n] + delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a1][n] * delta[a2][b2] * delta[b0][b1]) * (GA_0)
                            + (delta[a0][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a2][b1] * delta[b0][n] + delta[a0][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a2][b2] * delta[b0][b1]) * (GA_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1]) * (GA_2)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][b2] + delta[a0][a1] * delta[a2][b1] * delta[b0][b2] + delta[a0][a1] * delta[a2][b2] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b0][b2] + delta[a0][a2] * delta[a1][b2] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[a2][b2] + delta[a0][b0] * delta[a1][b2] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][b2] + delta[a0][b1] * delta[a1][b0] * delta[a2][b2] + delta[a0][b1] * delta[a1][b2] * delta[a2][b0] + delta[a0][b2] * delta[a1][a2] * delta[b0][b1] + delta[a0][b2] * delta[a1][b0] * delta[a2][b1] + delta[a0][b2] * delta[a1][b1] * delta[a2][b0]) * (GA_n)
                            + (delta[a0][a1] * delta[a2][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b1][n] + delta[a0][a1] * delta[a2][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b1]) * (GB_0)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][b2] + delta[a0][a2] * delta[a1][b0] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] + delta[a0][b0] * delta[a1][a2] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0]) * (GB_1)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] + delta[a0][n] * delta[a1][b1] * delta[a2][b0]) * (GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1 * GA_2)
                            + (delta[a2][b0] * delta[b1][b2] + delta[a2][b1] * delta[b0][b2] + delta[a2][b2] * delta[b0][b1]) * (GA_0 * GA_1 * GA_n)
                            + (delta[a2][b1] * delta[b2][n] + delta[a2][b2] * delta[b1][n] + delta[a2][n] * delta[b1][b2]) * (GA_0 * GA_1 * GB_0)
                            + (delta[a2][b0] * delta[b2][n] + delta[a2][b2] * delta[b0][n] + delta[a2][n] * delta[b0][b2]) * (GA_0 * GA_1 * GB_1)
                            + (delta[a2][b0] * delta[b1][n] + delta[a2][b1] * delta[b0][n] + delta[a2][n] * delta[b0][b1]) * (GA_0 * GA_1 * GB_2)
                            + (delta[a1][b0] * delta[b1][b2] + delta[a1][b1] * delta[b0][b2] + delta[a1][b2] * delta[b0][b1]) * (GA_0 * GA_2 * GA_n)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n] + delta[a1][n] * delta[b1][b2]) * (GA_0 * GA_2 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n] + delta[a1][n] * delta[b0][b2]) * (GA_0 * GA_2 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0 * GA_2 * GB_2)
                            + (delta[a1][a2] * delta[b1][b2] + delta[a1][b1] * delta[a2][b2] + delta[a1][b2] * delta[a2][b1]) * (GA_0 * GA_n * GB_0)
                            + (delta[a1][a2] * delta[b0][b2] + delta[a1][b0] * delta[a2][b2] + delta[a1][b2] * delta[a2][b0]) * (GA_0 * GA_n * GB_1)
                            + (delta[a1][a2] * delta[b0][b1] + delta[a1][b0] * delta[a2][b1] + delta[a1][b1] * delta[a2][b0]) * (GA_0 * GA_n * GB_2)
                            + (delta[a1][a2] * delta[b2][n] + delta[a1][b2] * delta[a2][n] + delta[a1][n] * delta[a2][b2]) * (GA_0 * GB_0 * GB_1)
                            + (delta[a1][a2] * delta[b1][n] + delta[a1][b1] * delta[a2][n] + delta[a1][n] * delta[a2][b1]) * (GA_0 * GB_0 * GB_2)
                            + (delta[a1][a2] * delta[b0][n] + delta[a1][b0] * delta[a2][n] + delta[a1][n] * delta[a2][b0]) * (GA_0 * GB_1 * GB_2)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GA_1 * GA_2 * GA_n)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GA_1 * GA_2 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GA_1 * GA_2 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1 * GA_2 * GB_2)
                            + (delta[a0][a2] * delta[b1][b2] + delta[a0][b1] * delta[a2][b2] + delta[a0][b2] * delta[a2][b1]) * (GA_1 * GA_n * GB_0)
                            + (delta[a0][a2] * delta[b0][b2] + delta[a0][b0] * delta[a2][b2] + delta[a0][b2] * delta[a2][b0]) * (GA_1 * GA_n * GB_1)
                            + (delta[a0][a2] * delta[b0][b1] + delta[a0][b0] * delta[a2][b1] + delta[a0][b1] * delta[a2][b0]) * (GA_1 * GA_n * GB_2)
                            + (delta[a0][a2] * delta[b2][n] + delta[a0][b2] * delta[a2][n] + delta[a0][n] * delta[a2][b2]) * (GA_1 * GB_0 * GB_1)
                            + (delta[a0][a2] * delta[b1][n] + delta[a0][b1] * delta[a2][n] + delta[a0][n] * delta[a2][b1]) * (GA_1 * GB_0 * GB_2)
                            + (delta[a0][a2] * delta[b0][n] + delta[a0][b0] * delta[a2][n] + delta[a0][n] * delta[a2][b0]) * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b1][b2] + delta[a0][b1] * delta[a1][b2] + delta[a0][b2] * delta[a1][b1]) * (GA_2 * GA_n * GB_0)
                            + (delta[a0][a1] * delta[b0][b2] + delta[a0][b0] * delta[a1][b2] + delta[a0][b2] * delta[a1][b0]) * (GA_2 * GA_n * GB_1)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GA_2 * GA_n * GB_2)
                            + (delta[a0][a1] * delta[b2][n] + delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GA_2 * GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GA_2 * GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GA_2 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][b2] + delta[a0][a2] * delta[a1][b2] + delta[a0][b2] * delta[a1][a2]) * (GA_n * GB_0 * GB_1)
                            + (delta[a0][a1] * delta[a2][b1] + delta[a0][a2] * delta[a1][b1] + delta[a0][b1] * delta[a1][a2]) * (GA_n * GB_0 * GB_2)
                            + (delta[a0][a1] * delta[a2][b0] + delta[a0][a2] * delta[a1][b0] + delta[a0][b0] * delta[a1][a2]) * (GA_n * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][n] + delta[a0][a2] * delta[a1][n] + delta[a0][n] * delta[a1][a2]) * (GB_0 * GB_1 * GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b1][b2] * (GA_0 * GA_1 * GA_2 * GA_n * GB_0)
                            + delta[b0][b2] * (GA_0 * GA_1 * GA_2 * GA_n * GB_1)
                            + delta[b0][b1] * (GA_0 * GA_1 * GA_2 * GA_n * GB_2)
                            + delta[b2][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GA_1 * GA_2 * GB_1 * GB_2)
                            + delta[a2][b2] * (GA_0 * GA_1 * GA_n * GB_0 * GB_1)
                            + delta[a2][b1] * (GA_0 * GA_1 * GA_n * GB_0 * GB_2)
                            + delta[a2][b0] * (GA_0 * GA_1 * GA_n * GB_1 * GB_2)
                            + delta[a2][n] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a1][b2] * (GA_0 * GA_2 * GA_n * GB_0 * GB_1)
                            + delta[a1][b1] * (GA_0 * GA_2 * GA_n * GB_0 * GB_2)
                            + delta[a1][b0] * (GA_0 * GA_2 * GA_n * GB_1 * GB_2)
                            + delta[a1][n] * (GA_0 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a1][a2] * (GA_0 * GA_n * GB_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GA_1 * GA_2 * GA_n * GB_0 * GB_1)
                            + delta[a0][b1] * (GA_1 * GA_2 * GA_n * GB_0 * GB_2)
                            + delta[a0][b0] * (GA_1 * GA_2 * GA_n * GB_1 * GB_2)
                            + delta[a0][n] * (GA_1 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a0][a2] * (GA_1 * GA_n * GB_0 * GB_1 * GB_2)
                            + delta[a0][a1] * (GA_2 * GA_n * GB_0 * GB_1 * GB_2)
                        )

                        + 2.0 * a_i * (
                            GA_0 * GA_1 * GA_2 * GA_n * GB_0 * GB_1 * GB_2
                        )

                    )

                    + G_ij_00 * (

                        (-0.125) / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][a1] * delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[a2][n] * delta[b0][m] * delta[b1][b2] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a2] * delta[a1][n] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][n] * delta[a2][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][n] * delta[a2][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][n] * delta[a2][m] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][m] * delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b2] * delta[b0][b1] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[a1][a2] * delta[b0][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b2] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] * delta[b0][b1] + delta[a0][n] * delta[a1][m] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b2] * delta[b0][b1])
                        )

                        + (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a2][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_2)
                            + (delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a1][n] * delta[a2][m] * delta[b1][b2]) * (GA_0 * GB_0)
                            + (delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b2]) * (GA_0 * GB_1)
                            + (delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b1]) * (GA_0 * GB_2)
                            + (delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1 * GA_2)
                            + (delta[a0][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][n] * delta[b1][m] + delta[a0][m] * delta[a2][n] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a2][m] * delta[b1][b2]) * (GA_1 * GB_0)
                            + (delta[a0][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][n] * delta[b0][b2] + delta[a0][n] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b2]) * (GA_1 * GB_1)
                            + (delta[a0][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b1] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b1]) * (GA_1 * GB_2)
                            + (delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GA_2 * GB_0)
                            + (delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GA_2 * GB_1)
                            + (delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GA_2 * GB_2)
                            + (delta[a0][a1] * delta[a2][n] * delta[b2][m] + delta[a0][a2] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][m] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][b2] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b2] + delta[a0][n] * delta[a1][a2] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b2]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[a2][n] * delta[b1][m] + delta[a0][a2] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][m] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][b1] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b1]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[a2][n] * delta[b0][m] + delta[a0][a2] * delta[a1][n] * delta[b0][m] + delta[a0][b0] * delta[a1][m] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][b0] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b0]) * (GB_1 * GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            delta[a2][n] * delta[b2][m] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[a2][n] * delta[b1][m] * (GA_0 * GA_1 * GB_0 * GB_2)
                            + delta[a2][n] * delta[b0][m] * (GA_0 * GA_1 * GB_1 * GB_2)
                            + delta[a1][n] * delta[b2][m] * (GA_0 * GA_2 * GB_0 * GB_1)
                            + delta[a1][n] * delta[b1][m] * (GA_0 * GA_2 * GB_0 * GB_2)
                            + delta[a1][n] * delta[b0][m] * (GA_0 * GA_2 * GB_1 * GB_2)
                            + (delta[a1][m] * delta[a2][n] + delta[a1][n] * delta[a2][m]) * (GA_0 * GB_0 * GB_1 * GB_2)
                            + delta[a0][n] * delta[b2][m] * (GA_1 * GA_2 * GB_0 * GB_1)
                            + delta[a0][n] * delta[b1][m] * (GA_1 * GA_2 * GB_0 * GB_2)
                            + delta[a0][n] * delta[b0][m] * (GA_1 * GA_2 * GB_1 * GB_2)
                            + (delta[a0][m] * delta[a2][n] + delta[a0][n] * delta[a2][m]) * (GA_1 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GA_2 * GB_0 * GB_1 * GB_2)
                        )

                        + 0.125 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a0][a1] * delta[a2][b0] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[a2][m] * delta[b0][n] * delta[b1][b2] + delta[a0][a1] * delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[a2][n] * delta[b0][m] * delta[b1][b2] + delta[a0][a2] * delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a2] * delta[a1][n] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][a2] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b1] * delta[a2][b2] * delta[m][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[a2][b1] * delta[m][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][m] * delta[a2][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][n] * delta[a2][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b0] * delta[a2][b2] * delta[m][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[a2][b0] * delta[m][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][m] * delta[a2][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][n] * delta[a2][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b0] * delta[a2][b1] * delta[m][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[a2][b0] * delta[m][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][m] * delta[a2][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][n] * delta[a2][m] * delta[b0][b1] + delta[a0][m] * delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][m] * delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][m] * delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b2] * delta[a2][b1] * delta[b0][n] + delta[a0][m] * delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][m] * delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b2] * delta[b0][b1] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[a1][a2] * delta[b0][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b2] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] * delta[b0][b1] + delta[a0][n] * delta[a1][m] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b2] * delta[b0][b1])
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[a2][b0] * delta[b1][b2] * delta[m][n] + delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a2][b1] * delta[b0][b2] * delta[m][n] + delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a2][b2] * delta[b0][b1] * delta[m][n] + delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a2][m] * delta[b0][n] * delta[b1][b2] + delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a2][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_2)
                            + (delta[a1][a2] * delta[b0][b1] * delta[b2][m] + delta[a1][a2] * delta[b0][b2] * delta[b1][m] + delta[a1][a2] * delta[b0][m] * delta[b1][b2] + delta[a1][b0] * delta[a2][b1] * delta[b2][m] + delta[a1][b0] * delta[a2][b2] * delta[b1][m] + delta[a1][b0] * delta[a2][m] * delta[b1][b2] + delta[a1][b1] * delta[a2][b0] * delta[b2][m] + delta[a1][b1] * delta[a2][b2] * delta[b0][m] + delta[a1][b1] * delta[a2][m] * delta[b0][b2] + delta[a1][b2] * delta[a2][b0] * delta[b1][m] + delta[a1][b2] * delta[a2][b1] * delta[b0][m] + delta[a1][b2] * delta[a2][m] * delta[b0][b1] + delta[a1][m] * delta[a2][b0] * delta[b1][b2] + delta[a1][m] * delta[a2][b1] * delta[b0][b2] + delta[a1][m] * delta[a2][b2] * delta[b0][b1]) * (GA_0 * GA_n)
                            + (delta[a1][a2] * delta[b1][b2] * delta[m][n] + delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[a2][b2] * delta[m][n] + delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][b1] * delta[m][n] + delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b1][n] + delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a1][n] * delta[a2][m] * delta[b1][b2]) * (GA_0 * GB_0)
                            + (delta[a1][a2] * delta[b0][b2] * delta[m][n] + delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a1][b0] * delta[a2][b2] * delta[m][n] + delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][b0] * delta[m][n] + delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b0][n] + delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b2]) * (GA_0 * GB_1)
                            + (delta[a1][a2] * delta[b0][b1] * delta[m][n] + delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a1][b0] * delta[a2][b1] * delta[m][n] + delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a1][b1] * delta[a2][b0] * delta[m][n] + delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a1][m] * delta[a2][b1] * delta[b0][n] + delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b1]) * (GA_0 * GB_2)
                            + (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1 * GA_2)
                            + (delta[a0][a2] * delta[b0][b1] * delta[b2][m] + delta[a0][a2] * delta[b0][b2] * delta[b1][m] + delta[a0][a2] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a2][b1] * delta[b2][m] + delta[a0][b0] * delta[a2][b2] * delta[b1][m] + delta[a0][b0] * delta[a2][m] * delta[b1][b2] + delta[a0][b1] * delta[a2][b0] * delta[b2][m] + delta[a0][b1] * delta[a2][b2] * delta[b0][m] + delta[a0][b1] * delta[a2][m] * delta[b0][b2] + delta[a0][b2] * delta[a2][b0] * delta[b1][m] + delta[a0][b2] * delta[a2][b1] * delta[b0][m] + delta[a0][b2] * delta[a2][m] * delta[b0][b1] + delta[a0][m] * delta[a2][b0] * delta[b1][b2] + delta[a0][m] * delta[a2][b1] * delta[b0][b2] + delta[a0][m] * delta[a2][b2] * delta[b0][b1]) * (GA_1 * GA_n)
                            + (delta[a0][a2] * delta[b1][b2] * delta[m][n] + delta[a0][a2] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a2][b2] * delta[m][n] + delta[a0][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][b1] * delta[m][n] + delta[a0][b2] * delta[a2][m] * delta[b1][n] + delta[a0][b2] * delta[a2][n] * delta[b1][m] + delta[a0][m] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b1][n] + delta[a0][m] * delta[a2][n] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a2][m] * delta[b1][b2]) * (GA_1 * GB_0)
                            + (delta[a0][a2] * delta[b0][b2] * delta[m][n] + delta[a0][a2] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a2][b2] * delta[m][n] + delta[a0][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][b0] * delta[m][n] + delta[a0][b2] * delta[a2][m] * delta[b0][n] + delta[a0][b2] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b0][n] + delta[a0][m] * delta[a2][n] * delta[b0][b2] + delta[a0][n] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b2]) * (GA_1 * GB_1)
                            + (delta[a0][a2] * delta[b0][b1] * delta[m][n] + delta[a0][a2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a2][b1] * delta[m][n] + delta[a0][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b1] * delta[a2][b0] * delta[m][n] + delta[a0][b1] * delta[a2][m] * delta[b0][n] + delta[a0][b1] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a2][b1] * delta[b0][n] + delta[a0][m] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b1]) * (GA_1 * GB_2)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[b0][b1]) * (GA_2 * GA_n)
                            + (delta[a0][a1] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b1] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GA_2 * GB_0)
                            + (delta[a0][a1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b0] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GA_2 * GB_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GA_2 * GB_2)
                            + (delta[a0][a1] * delta[a2][b1] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b1][m] + delta[a0][a1] * delta[a2][m] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b1][m] + delta[a0][a2] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[a2][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[a2][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b1] + delta[a0][m] * delta[a1][a2] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[a2][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b1]) * (GA_n * GB_0)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b0][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b2] + delta[a0][a2] * delta[a1][b0] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b0][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b2] + delta[a0][b0] * delta[a1][a2] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[a2][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][m] + delta[a0][b2] * delta[a1][b0] * delta[a2][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b0] + delta[a0][m] * delta[a1][a2] * delta[b0][b2] + delta[a0][m] * delta[a1][b0] * delta[a2][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b0]) * (GA_n * GB_1)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][m] + delta[a0][a1] * delta[a2][b1] * delta[b0][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][m] + delta[a0][a2] * delta[a1][b1] * delta[b0][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[a2][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][m] + delta[a0][b1] * delta[a1][b0] * delta[a2][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b0] + delta[a0][m] * delta[a1][a2] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[a2][b1] + delta[a0][m] * delta[a1][b1] * delta[a2][b0]) * (GA_n * GB_2)
                            + (delta[a0][a1] * delta[a2][b2] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b2][n] + delta[a0][a1] * delta[a2][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b2][n] + delta[a0][a2] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][a2] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b2] + delta[a0][n] * delta[a1][a2] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b2]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[a2][b1] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b1][n] + delta[a0][a1] * delta[a2][n] * delta[b1][m] + delta[a0][a2] * delta[a1][b1] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b1][n] + delta[a0][a2] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][a2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b1]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[a2][b0] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][m] + delta[a0][a2] * delta[a1][b0] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][m] + delta[a0][b0] * delta[a1][a2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b0]) * (GB_1 * GB_2)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_i * (
                            (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1 * GA_2 * GA_n)
                            + (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GA_2 * GB_2)
                            + (delta[a2][b1] * delta[b2][m] + delta[a2][b2] * delta[b1][m] + delta[a2][m] * delta[b1][b2]) * (GA_0 * GA_1 * GA_n * GB_0)
                            + (delta[a2][b0] * delta[b2][m] + delta[a2][b2] * delta[b0][m] + delta[a2][m] * delta[b0][b2]) * (GA_0 * GA_1 * GA_n * GB_1)
                            + (delta[a2][b0] * delta[b1][m] + delta[a2][b1] * delta[b0][m] + delta[a2][m] * delta[b0][b1]) * (GA_0 * GA_1 * GA_n * GB_2)
                            + (delta[a2][b2] * delta[m][n] + delta[a2][m] * delta[b2][n] + delta[a2][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_0 * GB_1)
                            + (delta[a2][b1] * delta[m][n] + delta[a2][m] * delta[b1][n] + delta[a2][n] * delta[b1][m]) * (GA_0 * GA_1 * GB_0 * GB_2)
                            + (delta[a2][b0] * delta[m][n] + delta[a2][m] * delta[b0][n] + delta[a2][n] * delta[b0][m]) * (GA_0 * GA_1 * GB_1 * GB_2)
                            + (delta[a1][b1] * delta[b2][m] + delta[a1][b2] * delta[b1][m] + delta[a1][m] * delta[b1][b2]) * (GA_0 * GA_2 * GA_n * GB_0)
                            + (delta[a1][b0] * delta[b2][m] + delta[a1][b2] * delta[b0][m] + delta[a1][m] * delta[b0][b2]) * (GA_0 * GA_2 * GA_n * GB_1)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GA_2 * GA_n * GB_2)
                            + (delta[a1][b2] * delta[m][n] + delta[a1][m] * delta[b2][n] + delta[a1][n] * delta[b2][m]) * (GA_0 * GA_2 * GB_0 * GB_1)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GA_2 * GB_0 * GB_2)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GA_2 * GB_1 * GB_2)
                            + (delta[a1][a2] * delta[b2][m] + delta[a1][b2] * delta[a2][m] + delta[a1][m] * delta[a2][b2]) * (GA_0 * GA_n * GB_0 * GB_1)
                            + (delta[a1][a2] * delta[b1][m] + delta[a1][b1] * delta[a2][m] + delta[a1][m] * delta[a2][b1]) * (GA_0 * GA_n * GB_0 * GB_2)
                            + (delta[a1][a2] * delta[b0][m] + delta[a1][b0] * delta[a2][m] + delta[a1][m] * delta[a2][b0]) * (GA_0 * GA_n * GB_1 * GB_2)
                            + (delta[a1][a2] * delta[m][n] + delta[a1][m] * delta[a2][n] + delta[a1][n] * delta[a2][m]) * (GA_0 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GA_1 * GA_2 * GA_n * GB_0)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GA_1 * GA_2 * GA_n * GB_1)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GA_2 * GA_n * GB_2)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GA_1 * GA_2 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GA_2 * GB_0 * GB_2)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GA_2 * GB_1 * GB_2)
                            + (delta[a0][a2] * delta[b2][m] + delta[a0][b2] * delta[a2][m] + delta[a0][m] * delta[a2][b2]) * (GA_1 * GA_n * GB_0 * GB_1)
                            + (delta[a0][a2] * delta[b1][m] + delta[a0][b1] * delta[a2][m] + delta[a0][m] * delta[a2][b1]) * (GA_1 * GA_n * GB_0 * GB_2)
                            + (delta[a0][a2] * delta[b0][m] + delta[a0][b0] * delta[a2][m] + delta[a0][m] * delta[a2][b0]) * (GA_1 * GA_n * GB_1 * GB_2)
                            + (delta[a0][a2] * delta[m][n] + delta[a0][m] * delta[a2][n] + delta[a0][n] * delta[a2][m]) * (GA_1 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b2][m] + delta[a0][b2] * delta[a1][m] + delta[a0][m] * delta[a1][b2]) * (GA_2 * GA_n * GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GA_2 * GA_n * GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GA_2 * GA_n * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GA_2 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][m] + delta[a0][a2] * delta[a1][m] + delta[a0][m] * delta[a1][a2]) * (GA_n * GB_0 * GB_1 * GB_2)
                        )

                        + 1.0 / (zeta + zeta_c) * a_i * (
                            delta[b2][m] * (GA_0 * GA_1 * GA_2 * GA_n * GB_0 * GB_1)
                            + delta[b1][m] * (GA_0 * GA_1 * GA_2 * GA_n * GB_0 * GB_2)
                            + delta[b0][m] * (GA_0 * GA_1 * GA_2 * GA_n * GB_1 * GB_2)
                            + delta[m][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a2][m] * (GA_0 * GA_1 * GA_n * GB_0 * GB_1 * GB_2)
                            + delta[a1][m] * (GA_0 * GA_2 * GA_n * GB_0 * GB_1 * GB_2)
                            + delta[a0][m] * (GA_1 * GA_2 * GA_n * GB_0 * GB_1 * GB_2)
                        )

                    )

                        );

                        tco_p_n_grad_j -= 2 * zeta_c * n_c[m] * N_c * p_c * S_ij_00 * (


                    GC[m] * G_ij_00 * (

                        (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a1][b2] * delta[a2][b1] * delta[b0][n]) * (GA_0)
                            + (delta[a0][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a2][b1] * delta[b0][n]) * (GA_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n]) * (GA_2)
                            + (delta[a0][a1] * delta[a2][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b1][n] + delta[a0][b1] * delta[a1][a2] * delta[b2][n] + delta[a0][b2] * delta[a1][a2] * delta[b1][n]) * (GB_0)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] + delta[a0][a2] * delta[a1][b0] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] + delta[a0][b0] * delta[a1][a2] * delta[b2][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][n]) * (GB_1)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][n]) * (GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1 * GA_2)
                            + (delta[a2][b1] * delta[b2][n] + delta[a2][b2] * delta[b1][n]) * (GA_0 * GA_1 * GB_0)
                            + (delta[a2][b0] * delta[b2][n] + delta[a2][b2] * delta[b0][n]) * (GA_0 * GA_1 * GB_1)
                            + (delta[a2][b0] * delta[b1][n] + delta[a2][b1] * delta[b0][n]) * (GA_0 * GA_1 * GB_2)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n]) * (GA_0 * GA_2 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n]) * (GA_0 * GA_2 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n]) * (GA_0 * GA_2 * GB_2)
                            + delta[a1][a2] * delta[b2][n] * (GA_0 * GB_0 * GB_1)
                            + delta[a1][a2] * delta[b1][n] * (GA_0 * GB_0 * GB_2)
                            + delta[a1][a2] * delta[b0][n] * (GA_0 * GB_1 * GB_2)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n]) * (GA_1 * GA_2 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n]) * (GA_1 * GA_2 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n]) * (GA_1 * GA_2 * GB_2)
                            + delta[a0][a2] * delta[b2][n] * (GA_1 * GB_0 * GB_1)
                            + delta[a0][a2] * delta[b1][n] * (GA_1 * GB_0 * GB_2)
                            + delta[a0][a2] * delta[b0][n] * (GA_1 * GB_1 * GB_2)
                            + delta[a0][a1] * delta[b2][n] * (GA_2 * GB_0 * GB_1)
                            + delta[a0][a1] * delta[b1][n] * (GA_2 * GB_0 * GB_2)
                            + delta[a0][a1] * delta[b0][n] * (GA_2 * GB_1 * GB_2)
                        )

                        + (-1.0) * (
                            delta[b2][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_2)
                            + delta[b0][n] * (GA_0 * GA_1 * GA_2 * GB_1 * GB_2)
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a1][b2] * delta[a2][b1] * delta[b0][n] + delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a1][n] * delta[a2][b2] * delta[b0][b1]) * (GA_0)
                            + (delta[a0][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a2][b1] * delta[b0][n] + delta[a0][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a2][b2] * delta[b0][b1]) * (GA_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[b0][b1]) * (GA_2)
                            + (delta[a0][a1] * delta[a2][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b1][n] + delta[a0][a1] * delta[a2][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][n] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b1]) * (GB_0)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b2][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][b2] + delta[a0][a2] * delta[a1][b0] * delta[b2][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] + delta[a0][b0] * delta[a1][a2] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0]) * (GB_1)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] + delta[a0][n] * delta[a1][b1] * delta[a2][b0]) * (GB_2)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][b2] + delta[a0][a1] * delta[a2][b1] * delta[b0][b2] + delta[a0][a1] * delta[a2][b2] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b0][b2] + delta[a0][a2] * delta[a1][b2] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[a2][b2] + delta[a0][b0] * delta[a1][b2] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][b2] + delta[a0][b1] * delta[a1][b0] * delta[a2][b2] + delta[a0][b1] * delta[a1][b2] * delta[a2][b0] + delta[a0][b2] * delta[a1][a2] * delta[b0][b1] + delta[a0][b2] * delta[a1][b0] * delta[a2][b1] + delta[a0][b2] * delta[a1][b1] * delta[a2][b0]) * (GB_n)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b0][b1] * delta[b2][n] + delta[b0][b2] * delta[b1][n] + delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1 * GA_2)
                            + (delta[a2][b1] * delta[b2][n] + delta[a2][b2] * delta[b1][n] + delta[a2][n] * delta[b1][b2]) * (GA_0 * GA_1 * GB_0)
                            + (delta[a2][b0] * delta[b2][n] + delta[a2][b2] * delta[b0][n] + delta[a2][n] * delta[b0][b2]) * (GA_0 * GA_1 * GB_1)
                            + (delta[a2][b0] * delta[b1][n] + delta[a2][b1] * delta[b0][n] + delta[a2][n] * delta[b0][b1]) * (GA_0 * GA_1 * GB_2)
                            + (delta[a2][b0] * delta[b1][b2] + delta[a2][b1] * delta[b0][b2] + delta[a2][b2] * delta[b0][b1]) * (GA_0 * GA_1 * GB_n)
                            + (delta[a1][b1] * delta[b2][n] + delta[a1][b2] * delta[b1][n] + delta[a1][n] * delta[b1][b2]) * (GA_0 * GA_2 * GB_0)
                            + (delta[a1][b0] * delta[b2][n] + delta[a1][b2] * delta[b0][n] + delta[a1][n] * delta[b0][b2]) * (GA_0 * GA_2 * GB_1)
                            + (delta[a1][b0] * delta[b1][n] + delta[a1][b1] * delta[b0][n] + delta[a1][n] * delta[b0][b1]) * (GA_0 * GA_2 * GB_2)
                            + (delta[a1][b0] * delta[b1][b2] + delta[a1][b1] * delta[b0][b2] + delta[a1][b2] * delta[b0][b1]) * (GA_0 * GA_2 * GB_n)
                            + (delta[a1][a2] * delta[b2][n] + delta[a1][b2] * delta[a2][n] + delta[a1][n] * delta[a2][b2]) * (GA_0 * GB_0 * GB_1)
                            + (delta[a1][a2] * delta[b1][n] + delta[a1][b1] * delta[a2][n] + delta[a1][n] * delta[a2][b1]) * (GA_0 * GB_0 * GB_2)
                            + (delta[a1][a2] * delta[b1][b2] + delta[a1][b1] * delta[a2][b2] + delta[a1][b2] * delta[a2][b1]) * (GA_0 * GB_0 * GB_n)
                            + (delta[a1][a2] * delta[b0][n] + delta[a1][b0] * delta[a2][n] + delta[a1][n] * delta[a2][b0]) * (GA_0 * GB_1 * GB_2)
                            + (delta[a1][a2] * delta[b0][b2] + delta[a1][b0] * delta[a2][b2] + delta[a1][b2] * delta[a2][b0]) * (GA_0 * GB_1 * GB_n)
                            + (delta[a1][a2] * delta[b0][b1] + delta[a1][b0] * delta[a2][b1] + delta[a1][b1] * delta[a2][b0]) * (GA_0 * GB_2 * GB_n)
                            + (delta[a0][b1] * delta[b2][n] + delta[a0][b2] * delta[b1][n] + delta[a0][n] * delta[b1][b2]) * (GA_1 * GA_2 * GB_0)
                            + (delta[a0][b0] * delta[b2][n] + delta[a0][b2] * delta[b0][n] + delta[a0][n] * delta[b0][b2]) * (GA_1 * GA_2 * GB_1)
                            + (delta[a0][b0] * delta[b1][n] + delta[a0][b1] * delta[b0][n] + delta[a0][n] * delta[b0][b1]) * (GA_1 * GA_2 * GB_2)
                            + (delta[a0][b0] * delta[b1][b2] + delta[a0][b1] * delta[b0][b2] + delta[a0][b2] * delta[b0][b1]) * (GA_1 * GA_2 * GB_n)
                            + (delta[a0][a2] * delta[b2][n] + delta[a0][b2] * delta[a2][n] + delta[a0][n] * delta[a2][b2]) * (GA_1 * GB_0 * GB_1)
                            + (delta[a0][a2] * delta[b1][n] + delta[a0][b1] * delta[a2][n] + delta[a0][n] * delta[a2][b1]) * (GA_1 * GB_0 * GB_2)
                            + (delta[a0][a2] * delta[b1][b2] + delta[a0][b1] * delta[a2][b2] + delta[a0][b2] * delta[a2][b1]) * (GA_1 * GB_0 * GB_n)
                            + (delta[a0][a2] * delta[b0][n] + delta[a0][b0] * delta[a2][n] + delta[a0][n] * delta[a2][b0]) * (GA_1 * GB_1 * GB_2)
                            + (delta[a0][a2] * delta[b0][b2] + delta[a0][b0] * delta[a2][b2] + delta[a0][b2] * delta[a2][b0]) * (GA_1 * GB_1 * GB_n)
                            + (delta[a0][a2] * delta[b0][b1] + delta[a0][b0] * delta[a2][b1] + delta[a0][b1] * delta[a2][b0]) * (GA_1 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[b2][n] + delta[a0][b2] * delta[a1][n] + delta[a0][n] * delta[a1][b2]) * (GA_2 * GB_0 * GB_1)
                            + (delta[a0][a1] * delta[b1][n] + delta[a0][b1] * delta[a1][n] + delta[a0][n] * delta[a1][b1]) * (GA_2 * GB_0 * GB_2)
                            + (delta[a0][a1] * delta[b1][b2] + delta[a0][b1] * delta[a1][b2] + delta[a0][b2] * delta[a1][b1]) * (GA_2 * GB_0 * GB_n)
                            + (delta[a0][a1] * delta[b0][n] + delta[a0][b0] * delta[a1][n] + delta[a0][n] * delta[a1][b0]) * (GA_2 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b0][b2] + delta[a0][b0] * delta[a1][b2] + delta[a0][b2] * delta[a1][b0]) * (GA_2 * GB_1 * GB_n)
                            + (delta[a0][a1] * delta[b0][b1] + delta[a0][b0] * delta[a1][b1] + delta[a0][b1] * delta[a1][b0]) * (GA_2 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[a2][n] + delta[a0][a2] * delta[a1][n] + delta[a0][n] * delta[a1][a2]) * (GB_0 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][b2] + delta[a0][a2] * delta[a1][b2] + delta[a0][b2] * delta[a1][a2]) * (GB_0 * GB_1 * GB_n)
                            + (delta[a0][a1] * delta[a2][b1] + delta[a0][a2] * delta[a1][b1] + delta[a0][b1] * delta[a1][a2]) * (GB_0 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[a2][b0] + delta[a0][a2] * delta[a1][b0] + delta[a0][b0] * delta[a1][a2]) * (GB_1 * GB_2 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[b2][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1)
                            + delta[b1][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_2)
                            + delta[b1][b2] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_n)
                            + delta[b0][n] * (GA_0 * GA_1 * GA_2 * GB_1 * GB_2)
                            + delta[b0][b2] * (GA_0 * GA_1 * GA_2 * GB_1 * GB_n)
                            + delta[b0][b1] * (GA_0 * GA_1 * GA_2 * GB_2 * GB_n)
                            + delta[a2][n] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2)
                            + delta[a2][b2] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_n)
                            + delta[a2][b1] * (GA_0 * GA_1 * GB_0 * GB_2 * GB_n)
                            + delta[a2][b0] * (GA_0 * GA_1 * GB_1 * GB_2 * GB_n)
                            + delta[a1][n] * (GA_0 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a1][b2] * (GA_0 * GA_2 * GB_0 * GB_1 * GB_n)
                            + delta[a1][b1] * (GA_0 * GA_2 * GB_0 * GB_2 * GB_n)
                            + delta[a1][b0] * (GA_0 * GA_2 * GB_1 * GB_2 * GB_n)
                            + delta[a1][a2] * (GA_0 * GB_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][n] * (GA_1 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[a0][b2] * (GA_1 * GA_2 * GB_0 * GB_1 * GB_n)
                            + delta[a0][b1] * (GA_1 * GA_2 * GB_0 * GB_2 * GB_n)
                            + delta[a0][b0] * (GA_1 * GA_2 * GB_1 * GB_2 * GB_n)
                            + delta[a0][a2] * (GA_1 * GB_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][a1] * (GA_2 * GB_0 * GB_1 * GB_2 * GB_n)
                        )

                        + 2.0 * a_j * (
                            GA_0 * GA_1 * GA_2 * GB_0 * GB_1 * GB_2 * GB_n
                        )

                    )

                    + G_ij_00 * (

                        (-0.125) / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a0][a1] * delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[a2][m] * delta[b0][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a0][b0] * delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][m] * delta[a2][b2] * delta[b1][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a0][b1] * delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][m] * delta[a2][b2] * delta[b0][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a0][b2] * delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][m] * delta[a2][b1] * delta[b0][n] + delta[a0][m] * delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][m] * delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b2] * delta[a2][b1] * delta[b0][n])
                        )

                        + (-0.25) / ( (zeta + zeta_c) * (zeta + zeta_c) ) * (
                            (delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a2][m] * delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2]) * (GA_0 * GA_2)
                            + (delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b1][n]) * (GA_0 * GB_0)
                            + (delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b0][n]) * (GA_0 * GB_1)
                            + (delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a1][m] * delta[a2][b1] * delta[b0][n]) * (GA_0 * GB_2)
                            + (delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2]) * (GA_1 * GA_2)
                            + (delta[a0][a2] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b2] * delta[a2][m] * delta[b1][n] + delta[a0][m] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b1][n]) * (GA_1 * GB_0)
                            + (delta[a0][a2] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b2] * delta[a2][m] * delta[b0][n] + delta[a0][m] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b0][n]) * (GA_1 * GB_1)
                            + (delta[a0][a2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b1] * delta[a2][m] * delta[b0][n] + delta[a0][m] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a2][b1] * delta[b0][n]) * (GA_1 * GB_2)
                            + (delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n]) * (GA_2 * GB_0)
                            + (delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n]) * (GA_2 * GB_1)
                            + (delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n]) * (GA_2 * GB_2)
                            + (delta[a0][a1] * delta[a2][m] * delta[b2][n] + delta[a0][a2] * delta[a1][m] * delta[b2][n] + delta[a0][m] * delta[a1][a2] * delta[b2][n]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[a2][m] * delta[b1][n] + delta[a0][a2] * delta[a1][m] * delta[b1][n] + delta[a0][m] * delta[a1][a2] * delta[b1][n]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[a2][m] * delta[b0][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] + delta[a0][m] * delta[a1][a2] * delta[b0][n]) * (GB_1 * GB_2)
                        )

                        + (-0.5) / (zeta + zeta_c) * (
                            (delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_0)
                            + (delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_1)
                            + (delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GA_2 * GB_2)
                            + delta[a2][m] * delta[b2][n] * (GA_0 * GA_1 * GB_0 * GB_1)
                            + delta[a2][m] * delta[b1][n] * (GA_0 * GA_1 * GB_0 * GB_2)
                            + delta[a2][m] * delta[b0][n] * (GA_0 * GA_1 * GB_1 * GB_2)
                            + delta[a1][m] * delta[b2][n] * (GA_0 * GA_2 * GB_0 * GB_1)
                            + delta[a1][m] * delta[b1][n] * (GA_0 * GA_2 * GB_0 * GB_2)
                            + delta[a1][m] * delta[b0][n] * (GA_0 * GA_2 * GB_1 * GB_2)
                            + delta[a0][m] * delta[b2][n] * (GA_1 * GA_2 * GB_0 * GB_1)
                            + delta[a0][m] * delta[b1][n] * (GA_1 * GA_2 * GB_0 * GB_2)
                            + delta[a0][m] * delta[b0][n] * (GA_1 * GA_2 * GB_1 * GB_2)
                        )

                        + 0.125 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a0][a1] * delta[a2][b0] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a1] * delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a1] * delta[a2][m] * delta[b0][n] * delta[b1][b2] + delta[a0][a1] * delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[a2][n] * delta[b0][m] * delta[b1][b2] + delta[a0][a2] * delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a0][a2] * delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a0][a2] * delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a0][a2] * delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a0][a2] * delta[a1][n] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][a2] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b1] * delta[a2][b2] * delta[m][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b0] * delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[a2][b1] * delta[m][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a0][b0] * delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a0][b0] * delta[a1][m] * delta[a2][b2] * delta[b1][n] + delta[a0][b0] * delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a0][b0] * delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][n] * delta[a2][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b0] * delta[a2][b2] * delta[m][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b1] * delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[a2][b0] * delta[m][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a0][b1] * delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a0][b1] * delta[a1][m] * delta[a2][b2] * delta[b0][n] + delta[a0][b1] * delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a0][b1] * delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][n] * delta[a2][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b0] * delta[a2][b1] * delta[m][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b2] * delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[a2][b0] * delta[m][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a0][b2] * delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a0][b2] * delta[a1][m] * delta[a2][b1] * delta[b0][n] + delta[a0][b2] * delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a0][b2] * delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][n] * delta[a2][m] * delta[b0][b1] + delta[a0][m] * delta[a1][a2] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[a1][a2] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[a1][a2] * delta[b0][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b0] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b0] * delta[a2][b2] * delta[b1][n] + delta[a0][m] * delta[a1][b0] * delta[a2][n] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b1] * delta[a2][b2] * delta[b0][n] + delta[a0][m] * delta[a1][b1] * delta[a2][n] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b2] * delta[a2][b1] * delta[b0][n] + delta[a0][m] * delta[a1][b2] * delta[a2][n] * delta[b0][b1] + delta[a0][m] * delta[a1][n] * delta[a2][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][n] * delta[a2][b2] * delta[b0][b1] + delta[a0][n] * delta[a1][a2] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[a1][a2] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[a1][a2] * delta[b0][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b0] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b0] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b1] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] * delta[b0][b2] + delta[a0][n] * delta[a1][b2] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b2] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] * delta[b0][b1] + delta[a0][n] * delta[a1][m] * delta[a2][b0] * delta[b1][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b1] * delta[b0][b2] + delta[a0][n] * delta[a1][m] * delta[a2][b2] * delta[b0][b1])
                        )

                        + 0.25 / ( (zeta + zeta_c) * (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[a2][b0] * delta[b1][b2] * delta[m][n] + delta[a2][b0] * delta[b1][m] * delta[b2][n] + delta[a2][b0] * delta[b1][n] * delta[b2][m] + delta[a2][b1] * delta[b0][b2] * delta[m][n] + delta[a2][b1] * delta[b0][m] * delta[b2][n] + delta[a2][b1] * delta[b0][n] * delta[b2][m] + delta[a2][b2] * delta[b0][b1] * delta[m][n] + delta[a2][b2] * delta[b0][m] * delta[b1][n] + delta[a2][b2] * delta[b0][n] * delta[b1][m] + delta[a2][m] * delta[b0][b1] * delta[b2][n] + delta[a2][m] * delta[b0][b2] * delta[b1][n] + delta[a2][m] * delta[b0][n] * delta[b1][b2] + delta[a2][n] * delta[b0][b1] * delta[b2][m] + delta[a2][n] * delta[b0][b2] * delta[b1][m] + delta[a2][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1)
                            + (delta[a1][b0] * delta[b1][b2] * delta[m][n] + delta[a1][b0] * delta[b1][m] * delta[b2][n] + delta[a1][b0] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[b0][b2] * delta[m][n] + delta[a1][b1] * delta[b0][m] * delta[b2][n] + delta[a1][b1] * delta[b0][n] * delta[b2][m] + delta[a1][b2] * delta[b0][b1] * delta[m][n] + delta[a1][b2] * delta[b0][m] * delta[b1][n] + delta[a1][b2] * delta[b0][n] * delta[b1][m] + delta[a1][m] * delta[b0][b1] * delta[b2][n] + delta[a1][m] * delta[b0][b2] * delta[b1][n] + delta[a1][m] * delta[b0][n] * delta[b1][b2] + delta[a1][n] * delta[b0][b1] * delta[b2][m] + delta[a1][n] * delta[b0][b2] * delta[b1][m] + delta[a1][n] * delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_2)
                            + (delta[a1][a2] * delta[b1][b2] * delta[m][n] + delta[a1][a2] * delta[b1][m] * delta[b2][n] + delta[a1][a2] * delta[b1][n] * delta[b2][m] + delta[a1][b1] * delta[a2][b2] * delta[m][n] + delta[a1][b1] * delta[a2][m] * delta[b2][n] + delta[a1][b1] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][b1] * delta[m][n] + delta[a1][b2] * delta[a2][m] * delta[b1][n] + delta[a1][b2] * delta[a2][n] * delta[b1][m] + delta[a1][m] * delta[a2][b1] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b1][n] + delta[a1][m] * delta[a2][n] * delta[b1][b2] + delta[a1][n] * delta[a2][b1] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b1][m] + delta[a1][n] * delta[a2][m] * delta[b1][b2]) * (GA_0 * GB_0)
                            + (delta[a1][a2] * delta[b0][b2] * delta[m][n] + delta[a1][a2] * delta[b0][m] * delta[b2][n] + delta[a1][a2] * delta[b0][n] * delta[b2][m] + delta[a1][b0] * delta[a2][b2] * delta[m][n] + delta[a1][b0] * delta[a2][m] * delta[b2][n] + delta[a1][b0] * delta[a2][n] * delta[b2][m] + delta[a1][b2] * delta[a2][b0] * delta[m][n] + delta[a1][b2] * delta[a2][m] * delta[b0][n] + delta[a1][b2] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][b0] * delta[b2][n] + delta[a1][m] * delta[a2][b2] * delta[b0][n] + delta[a1][m] * delta[a2][n] * delta[b0][b2] + delta[a1][n] * delta[a2][b0] * delta[b2][m] + delta[a1][n] * delta[a2][b2] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b2]) * (GA_0 * GB_1)
                            + (delta[a1][a2] * delta[b0][b1] * delta[m][n] + delta[a1][a2] * delta[b0][m] * delta[b1][n] + delta[a1][a2] * delta[b0][n] * delta[b1][m] + delta[a1][b0] * delta[a2][b1] * delta[m][n] + delta[a1][b0] * delta[a2][m] * delta[b1][n] + delta[a1][b0] * delta[a2][n] * delta[b1][m] + delta[a1][b1] * delta[a2][b0] * delta[m][n] + delta[a1][b1] * delta[a2][m] * delta[b0][n] + delta[a1][b1] * delta[a2][n] * delta[b0][m] + delta[a1][m] * delta[a2][b0] * delta[b1][n] + delta[a1][m] * delta[a2][b1] * delta[b0][n] + delta[a1][m] * delta[a2][n] * delta[b0][b1] + delta[a1][n] * delta[a2][b0] * delta[b1][m] + delta[a1][n] * delta[a2][b1] * delta[b0][m] + delta[a1][n] * delta[a2][m] * delta[b0][b1]) * (GA_0 * GB_2)
                            + (delta[a1][a2] * delta[b0][b1] * delta[b2][m] + delta[a1][a2] * delta[b0][b2] * delta[b1][m] + delta[a1][a2] * delta[b0][m] * delta[b1][b2] + delta[a1][b0] * delta[a2][b1] * delta[b2][m] + delta[a1][b0] * delta[a2][b2] * delta[b1][m] + delta[a1][b0] * delta[a2][m] * delta[b1][b2] + delta[a1][b1] * delta[a2][b0] * delta[b2][m] + delta[a1][b1] * delta[a2][b2] * delta[b0][m] + delta[a1][b1] * delta[a2][m] * delta[b0][b2] + delta[a1][b2] * delta[a2][b0] * delta[b1][m] + delta[a1][b2] * delta[a2][b1] * delta[b0][m] + delta[a1][b2] * delta[a2][m] * delta[b0][b1] + delta[a1][m] * delta[a2][b0] * delta[b1][b2] + delta[a1][m] * delta[a2][b1] * delta[b0][b2] + delta[a1][m] * delta[a2][b2] * delta[b0][b1]) * (GA_0 * GB_n)
                            + (delta[a0][b0] * delta[b1][b2] * delta[m][n] + delta[a0][b0] * delta[b1][m] * delta[b2][n] + delta[a0][b0] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[b0][b2] * delta[m][n] + delta[a0][b1] * delta[b0][m] * delta[b2][n] + delta[a0][b1] * delta[b0][n] * delta[b2][m] + delta[a0][b2] * delta[b0][b1] * delta[m][n] + delta[a0][b2] * delta[b0][m] * delta[b1][n] + delta[a0][b2] * delta[b0][n] * delta[b1][m] + delta[a0][m] * delta[b0][b1] * delta[b2][n] + delta[a0][m] * delta[b0][b2] * delta[b1][n] + delta[a0][m] * delta[b0][n] * delta[b1][b2] + delta[a0][n] * delta[b0][b1] * delta[b2][m] + delta[a0][n] * delta[b0][b2] * delta[b1][m] + delta[a0][n] * delta[b0][m] * delta[b1][b2]) * (GA_1 * GA_2)
                            + (delta[a0][a2] * delta[b1][b2] * delta[m][n] + delta[a0][a2] * delta[b1][m] * delta[b2][n] + delta[a0][a2] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a2][b2] * delta[m][n] + delta[a0][b1] * delta[a2][m] * delta[b2][n] + delta[a0][b1] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][b1] * delta[m][n] + delta[a0][b2] * delta[a2][m] * delta[b1][n] + delta[a0][b2] * delta[a2][n] * delta[b1][m] + delta[a0][m] * delta[a2][b1] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b1][n] + delta[a0][m] * delta[a2][n] * delta[b1][b2] + delta[a0][n] * delta[a2][b1] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b1][m] + delta[a0][n] * delta[a2][m] * delta[b1][b2]) * (GA_1 * GB_0)
                            + (delta[a0][a2] * delta[b0][b2] * delta[m][n] + delta[a0][a2] * delta[b0][m] * delta[b2][n] + delta[a0][a2] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a2][b2] * delta[m][n] + delta[a0][b0] * delta[a2][m] * delta[b2][n] + delta[a0][b0] * delta[a2][n] * delta[b2][m] + delta[a0][b2] * delta[a2][b0] * delta[m][n] + delta[a0][b2] * delta[a2][m] * delta[b0][n] + delta[a0][b2] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][b0] * delta[b2][n] + delta[a0][m] * delta[a2][b2] * delta[b0][n] + delta[a0][m] * delta[a2][n] * delta[b0][b2] + delta[a0][n] * delta[a2][b0] * delta[b2][m] + delta[a0][n] * delta[a2][b2] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b2]) * (GA_1 * GB_1)
                            + (delta[a0][a2] * delta[b0][b1] * delta[m][n] + delta[a0][a2] * delta[b0][m] * delta[b1][n] + delta[a0][a2] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a2][b1] * delta[m][n] + delta[a0][b0] * delta[a2][m] * delta[b1][n] + delta[a0][b0] * delta[a2][n] * delta[b1][m] + delta[a0][b1] * delta[a2][b0] * delta[m][n] + delta[a0][b1] * delta[a2][m] * delta[b0][n] + delta[a0][b1] * delta[a2][n] * delta[b0][m] + delta[a0][m] * delta[a2][b0] * delta[b1][n] + delta[a0][m] * delta[a2][b1] * delta[b0][n] + delta[a0][m] * delta[a2][n] * delta[b0][b1] + delta[a0][n] * delta[a2][b0] * delta[b1][m] + delta[a0][n] * delta[a2][b1] * delta[b0][m] + delta[a0][n] * delta[a2][m] * delta[b0][b1]) * (GA_1 * GB_2)
                            + (delta[a0][a2] * delta[b0][b1] * delta[b2][m] + delta[a0][a2] * delta[b0][b2] * delta[b1][m] + delta[a0][a2] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a2][b1] * delta[b2][m] + delta[a0][b0] * delta[a2][b2] * delta[b1][m] + delta[a0][b0] * delta[a2][m] * delta[b1][b2] + delta[a0][b1] * delta[a2][b0] * delta[b2][m] + delta[a0][b1] * delta[a2][b2] * delta[b0][m] + delta[a0][b1] * delta[a2][m] * delta[b0][b2] + delta[a0][b2] * delta[a2][b0] * delta[b1][m] + delta[a0][b2] * delta[a2][b1] * delta[b0][m] + delta[a0][b2] * delta[a2][m] * delta[b0][b1] + delta[a0][m] * delta[a2][b0] * delta[b1][b2] + delta[a0][m] * delta[a2][b1] * delta[b0][b2] + delta[a0][m] * delta[a2][b2] * delta[b0][b1]) * (GA_1 * GB_n)
                            + (delta[a0][a1] * delta[b1][b2] * delta[m][n] + delta[a0][a1] * delta[b1][m] * delta[b2][n] + delta[a0][a1] * delta[b1][n] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b2][n] + delta[a0][b1] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b1] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b1][n] + delta[a0][b2] * delta[a1][n] * delta[b1][m] + delta[a0][m] * delta[a1][b1] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b1][n] + delta[a0][m] * delta[a1][n] * delta[b1][b2] + delta[a0][n] * delta[a1][b1] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b1][m] + delta[a0][n] * delta[a1][m] * delta[b1][b2]) * (GA_2 * GB_0)
                            + (delta[a0][a1] * delta[b0][b2] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b2][n] + delta[a0][a1] * delta[b0][n] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b2][n] + delta[a0][b0] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][b0] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[b0][n] + delta[a0][b2] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b2] + delta[a0][n] * delta[a1][b0] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b2]) * (GA_2 * GB_1)
                            + (delta[a0][a1] * delta[b0][b1] * delta[m][n] + delta[a0][a1] * delta[b0][m] * delta[b1][n] + delta[a0][a1] * delta[b0][n] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[b1][n] + delta[a0][b0] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][b0] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[b0][n] + delta[a0][b1] * delta[a1][n] * delta[b0][m] + delta[a0][m] * delta[a1][b0] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[b0][n] + delta[a0][m] * delta[a1][n] * delta[b0][b1] + delta[a0][n] * delta[a1][b0] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[b0][m] + delta[a0][n] * delta[a1][m] * delta[b0][b1]) * (GA_2 * GB_2)
                            + (delta[a0][a1] * delta[b0][b1] * delta[b2][m] + delta[a0][a1] * delta[b0][b2] * delta[b1][m] + delta[a0][a1] * delta[b0][m] * delta[b1][b2] + delta[a0][b0] * delta[a1][b1] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[b1][m] + delta[a0][b0] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][b0] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[b0][m] + delta[a0][b1] * delta[a1][m] * delta[b0][b2] + delta[a0][b2] * delta[a1][b0] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[b0][m] + delta[a0][b2] * delta[a1][m] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[b0][b2] + delta[a0][m] * delta[a1][b2] * delta[b0][b1]) * (GA_2 * GB_n)
                            + (delta[a0][a1] * delta[a2][b2] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b2][n] + delta[a0][a1] * delta[a2][n] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b2][n] + delta[a0][a2] * delta[a1][n] * delta[b2][m] + delta[a0][b2] * delta[a1][a2] * delta[m][n] + delta[a0][b2] * delta[a1][m] * delta[a2][n] + delta[a0][b2] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b2][n] + delta[a0][m] * delta[a1][b2] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b2] + delta[a0][n] * delta[a1][a2] * delta[b2][m] + delta[a0][n] * delta[a1][b2] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b2]) * (GB_0 * GB_1)
                            + (delta[a0][a1] * delta[a2][b1] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b1][n] + delta[a0][a1] * delta[a2][n] * delta[b1][m] + delta[a0][a2] * delta[a1][b1] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b1][n] + delta[a0][a2] * delta[a1][n] * delta[b1][m] + delta[a0][b1] * delta[a1][a2] * delta[m][n] + delta[a0][b1] * delta[a1][m] * delta[a2][n] + delta[a0][b1] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b1][n] + delta[a0][m] * delta[a1][b1] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b1] + delta[a0][n] * delta[a1][a2] * delta[b1][m] + delta[a0][n] * delta[a1][b1] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b1]) * (GB_0 * GB_2)
                            + (delta[a0][a1] * delta[a2][b1] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b1][m] + delta[a0][a1] * delta[a2][m] * delta[b1][b2] + delta[a0][a2] * delta[a1][b1] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b1][m] + delta[a0][a2] * delta[a1][m] * delta[b1][b2] + delta[a0][b1] * delta[a1][a2] * delta[b2][m] + delta[a0][b1] * delta[a1][b2] * delta[a2][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b1][m] + delta[a0][b2] * delta[a1][b1] * delta[a2][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b1] + delta[a0][m] * delta[a1][a2] * delta[b1][b2] + delta[a0][m] * delta[a1][b1] * delta[a2][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b1]) * (GB_0 * GB_n)
                            + (delta[a0][a1] * delta[a2][b0] * delta[m][n] + delta[a0][a1] * delta[a2][m] * delta[b0][n] + delta[a0][a1] * delta[a2][n] * delta[b0][m] + delta[a0][a2] * delta[a1][b0] * delta[m][n] + delta[a0][a2] * delta[a1][m] * delta[b0][n] + delta[a0][a2] * delta[a1][n] * delta[b0][m] + delta[a0][b0] * delta[a1][a2] * delta[m][n] + delta[a0][b0] * delta[a1][m] * delta[a2][n] + delta[a0][b0] * delta[a1][n] * delta[a2][m] + delta[a0][m] * delta[a1][a2] * delta[b0][n] + delta[a0][m] * delta[a1][b0] * delta[a2][n] + delta[a0][m] * delta[a1][n] * delta[a2][b0] + delta[a0][n] * delta[a1][a2] * delta[b0][m] + delta[a0][n] * delta[a1][b0] * delta[a2][m] + delta[a0][n] * delta[a1][m] * delta[a2][b0]) * (GB_1 * GB_2)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b2][m] + delta[a0][a1] * delta[a2][b2] * delta[b0][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b2] + delta[a0][a2] * delta[a1][b0] * delta[b2][m] + delta[a0][a2] * delta[a1][b2] * delta[b0][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b2] + delta[a0][b0] * delta[a1][a2] * delta[b2][m] + delta[a0][b0] * delta[a1][b2] * delta[a2][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b2] + delta[a0][b2] * delta[a1][a2] * delta[b0][m] + delta[a0][b2] * delta[a1][b0] * delta[a2][m] + delta[a0][b2] * delta[a1][m] * delta[a2][b0] + delta[a0][m] * delta[a1][a2] * delta[b0][b2] + delta[a0][m] * delta[a1][b0] * delta[a2][b2] + delta[a0][m] * delta[a1][b2] * delta[a2][b0]) * (GB_1 * GB_n)
                            + (delta[a0][a1] * delta[a2][b0] * delta[b1][m] + delta[a0][a1] * delta[a2][b1] * delta[b0][m] + delta[a0][a1] * delta[a2][m] * delta[b0][b1] + delta[a0][a2] * delta[a1][b0] * delta[b1][m] + delta[a0][a2] * delta[a1][b1] * delta[b0][m] + delta[a0][a2] * delta[a1][m] * delta[b0][b1] + delta[a0][b0] * delta[a1][a2] * delta[b1][m] + delta[a0][b0] * delta[a1][b1] * delta[a2][m] + delta[a0][b0] * delta[a1][m] * delta[a2][b1] + delta[a0][b1] * delta[a1][a2] * delta[b0][m] + delta[a0][b1] * delta[a1][b0] * delta[a2][m] + delta[a0][b1] * delta[a1][m] * delta[a2][b0] + delta[a0][m] * delta[a1][a2] * delta[b0][b1] + delta[a0][m] * delta[a1][b0] * delta[a2][b1] + delta[a0][m] * delta[a1][b1] * delta[a2][b0]) * (GB_2 * GB_n)
                        )

                        + 0.5 / ( (zeta + zeta_c) * (zeta + zeta_c) ) * a_j * (
                            (delta[b1][b2] * delta[m][n] + delta[b1][m] * delta[b2][n] + delta[b1][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_0)
                            + (delta[b0][b2] * delta[m][n] + delta[b0][m] * delta[b2][n] + delta[b0][n] * delta[b2][m]) * (GA_0 * GA_1 * GA_2 * GB_1)
                            + (delta[b0][b1] * delta[m][n] + delta[b0][m] * delta[b1][n] + delta[b0][n] * delta[b1][m]) * (GA_0 * GA_1 * GA_2 * GB_2)
                            + (delta[b0][b1] * delta[b2][m] + delta[b0][b2] * delta[b1][m] + delta[b0][m] * delta[b1][b2]) * (GA_0 * GA_1 * GA_2 * GB_n)
                            + (delta[a2][b2] * delta[m][n] + delta[a2][m] * delta[b2][n] + delta[a2][n] * delta[b2][m]) * (GA_0 * GA_1 * GB_0 * GB_1)
                            + (delta[a2][b1] * delta[m][n] + delta[a2][m] * delta[b1][n] + delta[a2][n] * delta[b1][m]) * (GA_0 * GA_1 * GB_0 * GB_2)
                            + (delta[a2][b1] * delta[b2][m] + delta[a2][b2] * delta[b1][m] + delta[a2][m] * delta[b1][b2]) * (GA_0 * GA_1 * GB_0 * GB_n)
                            + (delta[a2][b0] * delta[m][n] + delta[a2][m] * delta[b0][n] + delta[a2][n] * delta[b0][m]) * (GA_0 * GA_1 * GB_1 * GB_2)
                            + (delta[a2][b0] * delta[b2][m] + delta[a2][b2] * delta[b0][m] + delta[a2][m] * delta[b0][b2]) * (GA_0 * GA_1 * GB_1 * GB_n)
                            + (delta[a2][b0] * delta[b1][m] + delta[a2][b1] * delta[b0][m] + delta[a2][m] * delta[b0][b1]) * (GA_0 * GA_1 * GB_2 * GB_n)
                            + (delta[a1][b2] * delta[m][n] + delta[a1][m] * delta[b2][n] + delta[a1][n] * delta[b2][m]) * (GA_0 * GA_2 * GB_0 * GB_1)
                            + (delta[a1][b1] * delta[m][n] + delta[a1][m] * delta[b1][n] + delta[a1][n] * delta[b1][m]) * (GA_0 * GA_2 * GB_0 * GB_2)
                            + (delta[a1][b1] * delta[b2][m] + delta[a1][b2] * delta[b1][m] + delta[a1][m] * delta[b1][b2]) * (GA_0 * GA_2 * GB_0 * GB_n)
                            + (delta[a1][b0] * delta[m][n] + delta[a1][m] * delta[b0][n] + delta[a1][n] * delta[b0][m]) * (GA_0 * GA_2 * GB_1 * GB_2)
                            + (delta[a1][b0] * delta[b2][m] + delta[a1][b2] * delta[b0][m] + delta[a1][m] * delta[b0][b2]) * (GA_0 * GA_2 * GB_1 * GB_n)
                            + (delta[a1][b0] * delta[b1][m] + delta[a1][b1] * delta[b0][m] + delta[a1][m] * delta[b0][b1]) * (GA_0 * GA_2 * GB_2 * GB_n)
                            + (delta[a1][a2] * delta[m][n] + delta[a1][m] * delta[a2][n] + delta[a1][n] * delta[a2][m]) * (GA_0 * GB_0 * GB_1 * GB_2)
                            + (delta[a1][a2] * delta[b2][m] + delta[a1][b2] * delta[a2][m] + delta[a1][m] * delta[a2][b2]) * (GA_0 * GB_0 * GB_1 * GB_n)
                            + (delta[a1][a2] * delta[b1][m] + delta[a1][b1] * delta[a2][m] + delta[a1][m] * delta[a2][b1]) * (GA_0 * GB_0 * GB_2 * GB_n)
                            + (delta[a1][a2] * delta[b0][m] + delta[a1][b0] * delta[a2][m] + delta[a1][m] * delta[a2][b0]) * (GA_0 * GB_1 * GB_2 * GB_n)
                            + (delta[a0][b2] * delta[m][n] + delta[a0][m] * delta[b2][n] + delta[a0][n] * delta[b2][m]) * (GA_1 * GA_2 * GB_0 * GB_1)
                            + (delta[a0][b1] * delta[m][n] + delta[a0][m] * delta[b1][n] + delta[a0][n] * delta[b1][m]) * (GA_1 * GA_2 * GB_0 * GB_2)
                            + (delta[a0][b1] * delta[b2][m] + delta[a0][b2] * delta[b1][m] + delta[a0][m] * delta[b1][b2]) * (GA_1 * GA_2 * GB_0 * GB_n)
                            + (delta[a0][b0] * delta[m][n] + delta[a0][m] * delta[b0][n] + delta[a0][n] * delta[b0][m]) * (GA_1 * GA_2 * GB_1 * GB_2)
                            + (delta[a0][b0] * delta[b2][m] + delta[a0][b2] * delta[b0][m] + delta[a0][m] * delta[b0][b2]) * (GA_1 * GA_2 * GB_1 * GB_n)
                            + (delta[a0][b0] * delta[b1][m] + delta[a0][b1] * delta[b0][m] + delta[a0][m] * delta[b0][b1]) * (GA_1 * GA_2 * GB_2 * GB_n)
                            + (delta[a0][a2] * delta[m][n] + delta[a0][m] * delta[a2][n] + delta[a0][n] * delta[a2][m]) * (GA_1 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][a2] * delta[b2][m] + delta[a0][b2] * delta[a2][m] + delta[a0][m] * delta[a2][b2]) * (GA_1 * GB_0 * GB_1 * GB_n)
                            + (delta[a0][a2] * delta[b1][m] + delta[a0][b1] * delta[a2][m] + delta[a0][m] * delta[a2][b1]) * (GA_1 * GB_0 * GB_2 * GB_n)
                            + (delta[a0][a2] * delta[b0][m] + delta[a0][b0] * delta[a2][m] + delta[a0][m] * delta[a2][b0]) * (GA_1 * GB_1 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[m][n] + delta[a0][m] * delta[a1][n] + delta[a0][n] * delta[a1][m]) * (GA_2 * GB_0 * GB_1 * GB_2)
                            + (delta[a0][a1] * delta[b2][m] + delta[a0][b2] * delta[a1][m] + delta[a0][m] * delta[a1][b2]) * (GA_2 * GB_0 * GB_1 * GB_n)
                            + (delta[a0][a1] * delta[b1][m] + delta[a0][b1] * delta[a1][m] + delta[a0][m] * delta[a1][b1]) * (GA_2 * GB_0 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[b0][m] + delta[a0][b0] * delta[a1][m] + delta[a0][m] * delta[a1][b0]) * (GA_2 * GB_1 * GB_2 * GB_n)
                            + (delta[a0][a1] * delta[a2][m] + delta[a0][a2] * delta[a1][m] + delta[a0][m] * delta[a1][a2]) * (GB_0 * GB_1 * GB_2 * GB_n)
                        )

                        + 1.0 / (zeta + zeta_c) * a_j * (
                            delta[m][n] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1 * GB_2)
                            + delta[b2][m] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_1 * GB_n)
                            + delta[b1][m] * (GA_0 * GA_1 * GA_2 * GB_0 * GB_2 * GB_n)
                            + delta[b0][m] * (GA_0 * GA_1 * GA_2 * GB_1 * GB_2 * GB_n)
                            + delta[a2][m] * (GA_0 * GA_1 * GB_0 * GB_1 * GB_2 * GB_n)
                            + delta[a1][m] * (GA_0 * GA_2 * GB_0 * GB_1 * GB_2 * GB_n)
                            + delta[a0][m] * (GA_1 * GA_2 * GB_0 * GB_1 * GB_2 * GB_n)
                        )

                    )

                        );
                
                    }

                double grad_i = tco_p_n_grad_i;
                double grad_j = tco_p_n_grad_j;

                for (const auto& i_cgto_sph_ind_coef : cart_sph_f[i_cgto])
                {
                    auto i_cgto_sph = i_cgto_sph_ind_coef.first;
                    auto i_coef_sph = i_cgto_sph_ind_coef.second;

                    for (const auto& j_cgto_sph_ind_coef : cart_sph_f[j_cgto])
                    {
                        auto j_cgto_sph = j_cgto_sph_ind_coef.first;
                        auto j_coef_sph = j_cgto_sph_ind_coef.second;

                        auto coef_sph = i_coef_sph * j_coef_sph;

                        auto Dij = D[i_cgto_sph * naos + j_cgto_sph];
                        auto Dji = D[j_cgto_sph * naos + i_cgto_sph];

                        double D_sym = ((i == j) ? Dij : (Dij + Dji));

                        const auto contrib_i = grad_i * coef_sph * D_sym;
                        const auto contrib_j = grad_j * coef_sph * D_sym;

                        const auto offset = thread_id * natoms * 3;

                        ptr_grad_omp[offset + i_atom * 3 + n] += contrib_i;
                        ptr_grad_omp[offset + j_atom * 3 + n] += contrib_j;

                        // translational invariance

                        ptr_grad_omp[offset + atom_c * 3 + n] -= (contrib_i + contrib_j);
                        
                    }
                }
            }
        }
    }

    // auto-generated code ends here

    CDenseMatrix TCOP_grad(natoms, 3);
    TCOP_grad.zero();

    for (int thread_id = 0; thread_id < nthreads; thread_id++)
    {
        for (int a = 0; a < natoms; a++)
        {
            for (int d = 0; d < 3; d++)
            {
                TCOP_grad.row(a)[d] += grad_omp[thread_id * natoms * 3 + a * 3 + d];
            }
        }
    }

    return TCOP_grad;
}

}  // namespace onee
