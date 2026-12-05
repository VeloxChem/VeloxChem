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

#ifndef SimdThreeCenterElectronRepulsionGradientRows_hpp
#define SimdThreeCenterElectronRepulsionGradientRows_hpp

#include <cstddef>

namespace simdt3cerigrad {  // simdt3cerigrad namespace

/// @brief The rows the buffer of a combination needs to differentiate the first
/// center on bra side.
/// @note The two generated tables declare one function of one name in one
/// namespace, so a unit which included both would not compile. Each is wrapped
/// in a unit of its own and named for the center it differentiates, which leaves
/// the generated files untouched and a regeneration a straight copy.
auto geom_100_buffer_rows(const int a_angular_momentum, const int b_angular_momentum, const int c_angular_momentum)
    -> size_t;

/// @brief The rows needed to differentiate the second center on bra side.
/// @note The two differ: differentiating one center or the other raises a
/// different shell by one, so the tables are not the same and the arena of a
/// driver which calls both takes the larger.
auto geom_010_buffer_rows(const int a_angular_momentum, const int b_angular_momentum, const int c_angular_momentum)
    -> size_t;

}  // namespace simdt3cerigrad

#endif /* SimdThreeCenterElectronRepulsionGradientRows_hpp */
