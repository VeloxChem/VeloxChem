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

#include "ProjectedCorePotentialPrimRecSS.hpp"

#include <iostream>

namespace t2pecp { // t2pecp namespace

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
                                      const double c_norm) -> void
{
    const auto nelems = pbuffer.number_of_active_elements();

    // Set up normalization factors

    auto b_norms = factors.data(1);
    
    // Set up gamma factors
    
    auto f_gamma = factors.data(idx_gamma);
    
    // Set up I_n values
    
    auto i_vals = i_values.data((size_t)(l + m + p + q));
    
    // Set up L_n values
    
    auto l_vals = l_values.data((size_t)(l));
    
    // Set up components of auxiliary buffer : SS

    auto t_0_0 = pbuffer.data(idx_ss);

    #pragma omp simd aligned(f_gamma, i_vals, l_vals, b_norms, t_0_0 : 64)
    for (size_t i = 0; i < nelems; i++)
    {
        t_0_0[i] = a_norm * b_norms[i] * c_norm * f_gamma[i] * i_vals[i] * l_vals[i];
    }
    
    if (m > 0)
    {
        // Set up normalization factors

        auto mb = factors.data(idx_mb);
        
        for (int k = 0; k < 2 * m; k++)
        {
            #pragma omp simd aligned(mb, t_0_0 : 64)
            for (size_t i = 0; i < nelems; i++)
            {
                t_0_0[i] *= mb[i];
            }
        }
    }
    
    if (p > 0)
    {
        // set up Cartesian A coordinates

        const auto xyz = r_a.coordinates();

        const auto a_x = xyz[0];

        const auto a_y = xyz[1];

        const auto a_z = xyz[2];
        
        // compute |A|
        
        const auto ma = std::sqrt(a_x * a_x + a_y * a_y + a_z * a_z);
        
        for (int k = 0; k < 2 * p; k++)
        {
            #pragma omp simd aligned(t_0_0 : 64)
            for (size_t i = 0; i < nelems; i++)
            {
                t_0_0[i] *= ma;
            }
        }
    }
}

} // t2pecp namespace

