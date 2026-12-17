#
# This file contains derivative work of VALET and is licensed under the MIT
# License.
#
# SPDX-License-Identifier: MIT
#
# Copyright (c) 2020 Talha Bin Masood
#
# Modifications made by VeloxChem developers, 2025.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import sys

from .errorhandler import assert_msg_critical

try:
    import matplotlib.pyplot as plt
    import matplotlib.path as mpath
    import matplotlib.patches as mpatches
except ImportError:
    pass


def _valet_compute_transition_matrix(detachment_charges, attachment_charges):
    """
    Computes the transition matrix from detachment and attachment charges.

    :param detachment_charges:
        List of detachment charges per atom/fragment.
    :param attachment_charges:
        List of attachment charges per atom/fragment.

    :return:
        The transition matrix as a 2D list.
    """
    T_complete = []
    for i in range(len(detachment_charges)):
        T_complete.append([0] * len(detachment_charges))
    donors = []
    acceptors = []
    charge_diff = []
    for i in range(len(detachment_charges)):
        gs_charge = detachment_charges[i]
        es_charge = attachment_charges[i]
        if gs_charge > es_charge:
            donors.append(i)
        else:
            acceptors.append(i)
        diff = es_charge - gs_charge
        T_complete[i][i] = min(gs_charge, es_charge)
        charge_diff.append(diff)

    total_acceptor_charge = 0
    for acceptor in acceptors:
        total_acceptor_charge = total_acceptor_charge + charge_diff[acceptor]

    # heuristic
    for donor in donors:
        charge_deficit = -charge_diff[donor]
        for acceptor in acceptors:
            contrib = charge_deficit * \
                (charge_diff[acceptor]) / total_acceptor_charge
            T_complete[acceptor][donor] = contrib

    return T_complete


def _valet_get_subgroup_colors(unassigned_color, num_subgroups):
    """
    Gets one color for each subgroup.

    The first subgroup is drawn in `unassigned_color`, the remaining subgroups
    cycle through the VALET colors.

    :param unassigned_color:
        Color of the leading unassigned subgroup.
    :param num_subgroups:
        Number of subgroups, including the leading unassigned subgroup.

    :return:
        A list of colors.
    """

    colors = ["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3",
              "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3"]

    return [unassigned_color] + [colors[i % len(colors)]
                                 for i in range(1, num_subgroups)]


def _valet_plot_transition_diagram(transition_data,
                                   title=None,
                                   width=700,
                                   height=500,
                                   dpi=150):
    """
    Renders a transition diagram from pre-computed transition data.

    :param transition_data:
        A dictionary containing:
            - 'subgroup_names': List of subgroup names
            - 'subgroup_colors': List of colors for each subgroup
            - 'detachment_charges': List of detachment charges per subgroup
            - 'attachment_charges': List of attachment charges per subgroup
            - 'transition_matrix': 2D list representing charge flow
            - 'atom_to_subgroup_map': Dictionary mapping atoms to subgroups
    :param title:
        The title of the plot.
    :param width:
        Width of the plot.
    :param height:
        Height of the plot.

    :return:
        A tuple containing (fig, ax) for the matplotlib figure.
    """

    assert_msg_critical('matplotlib' in sys.modules,
                        'matplotlib is required for transition diagrams.')

    # Extract data from dictionary
    sg_names = transition_data['subgroup_names']
    sg_colors = transition_data['subgroup_colors']
    sg_detachment_charges = transition_data['detachment_charges']
    sg_attachment_charges = transition_data['attachment_charges']
    sg_matrix = transition_data['transition_matrix']

    # Skip first 'unassigned' group if it has no charge
    skip_first = (len(sg_names) > 0 and
                  sg_names[0].lower() == 'unassigned' and
                  sg_detachment_charges[0] == 0.0 and
                  sg_attachment_charges[0] == 0.0)

    if skip_first:
        sg_names = sg_names[1:]
        sg_colors = sg_colors[1:]
        sg_detachment_charges = sg_detachment_charges[1:]
        sg_attachment_charges = sg_attachment_charges[1:]
        # Remove first row and column from matrix
        sg_matrix = [row[1:] for row in sg_matrix[1:]]

    num_subgroups = len(sg_names)

    WIDTH = width
    HEIGHT = height

    # Create figure and get renderer for text measurements
    fig, ax = plt.subplots(figsize=(WIDTH/100, HEIGHT/100), dpi=dpi, constrained_layout=False)

    # Calculate actual text heights in data coordinates
    temp_text_10pt = ax.text(0, 0, "Test", family="sans-serif", size=10)
    temp_text_16pt = ax.text(0, 0, "Test", family="serif", size=16)

    bbox_10pt = temp_text_10pt.get_window_extent(renderer=fig.canvas.get_renderer())
    bbox_16pt = temp_text_16pt.get_window_extent(renderer=fig.canvas.get_renderer())

    temp_text_10pt.remove()
    temp_text_16pt.remove()

    # Convert heights from display to data coordinates (pixels)
    text_height_10pt = bbox_10pt.height
    text_height_16pt = bbox_16pt.height

    # Layout parameters
    PADDING_LEFT = 0.08
    BAR_THICKNESS = 0.04
    GAP = 0.035
    FLOW_GAP = 0.0
    SPACING = 3  # pixels between text rows
    EDGE_PADDING = 10  # pixels at very top and bottom

    # Calculate heights in pixels
    leftPadding = WIDTH * PADDING_LEFT
    barHeight = HEIGHT * BAR_THICKNESS

    # Title height (16pt text + spacing)
    titleHeight = (text_height_16pt + SPACING) if title is not None else 0

    # 2 rows of 10pt text (percentage + name) + spacing
    textHeight = 2 * text_height_10pt + 2 * SPACING

    availableWidth = (1.0 - 2 * PADDING_LEFT - (num_subgroups - 1) * GAP) * WIDTH

    # Calculate vertical positions
    # Top bar: HEIGHT - edge - title - top text - bar
    topY = HEIGHT - EDGE_PADDING - titleHeight - textHeight - barHeight

    # Bottom bar: edge + bottom text (below bar) + bar
    bottomY = EDGE_PADDING + textHeight * 2 + barHeight

    # draw ES bars (attachment at top)
    xCoordsES = [0] * num_subgroups
    total = 0.0

    if title is not None:
        plt.text(WIDTH / 2, HEIGHT - EDGE_PADDING - titleHeight/2, title,
                 ha="center", va="center", family="serif", size=16)

    for i in range(num_subgroups):
        x = leftPadding + total * availableWidth + i * GAP * WIDTH
        barWidth = sg_attachment_charges[i] * availableWidth

        percent = "%.2f%%" % (sg_attachment_charges[i] * 100)
        plt.text(x + barWidth / 2, topY + barHeight + SPACING + text_height_10pt/2,
                 sg_names[i], ha="center", va="center", family="sans-serif", size=10)
        plt.text(x + barWidth / 2, topY + barHeight + SPACING + text_height_10pt + SPACING + text_height_10pt/2,
                 percent, ha="center", va="center", family="monospace", size=10)
        rect = mpatches.Rectangle(
            [x, topY], barWidth, barHeight, facecolor=sg_colors[i], ec="black", lw=0.5)
        ax.add_patch(rect)

        xCoordsES[i] = x
        total = total + sg_attachment_charges[i]

    # draw GS bars (detachment at bottom)
    xCoordsGS = [0] * num_subgroups
    total = 0.0

    for i in range(num_subgroups):
        x = leftPadding + total * availableWidth + i * GAP * WIDTH
        barWidth = sg_detachment_charges[i] * availableWidth

        percent = "%.2f%%" % (sg_detachment_charges[i] * 100)
        plt.text(x + barWidth / 2, bottomY - barHeight - SPACING - text_height_10pt/2,
                 sg_names[i], ha="center", va="center", family="sans-serif", size=10)
        plt.text(x + barWidth / 2, bottomY - barHeight - SPACING - text_height_10pt - SPACING - text_height_10pt/2,
                 percent, ha="center", va="center", family="monospace", size=10)
        rect = mpatches.Rectangle(
            [x, bottomY - barHeight], barWidth, barHeight, facecolor=sg_colors[i], ec="black", lw=0.5)
        ax.add_patch(rect)

        xCoordsGS[i] = x
        total = total + sg_detachment_charges[i]

    # draw connectors
    propoFilledES = [0] * num_subgroups
    propoFilledGS = [0] * num_subgroups

    for i in range(num_subgroups):
        xGS = xCoordsGS[i]
        for j in range(num_subgroups):
            if sg_matrix[j][i] == 0.0:
                continue

            xES = xCoordsES[j]
            flow = sg_matrix[j][i]
            propGS = propoFilledGS[i]
            propES = propoFilledES[j]

            bottomXleft = xGS + availableWidth * propGS
            bottomXright = xGS + availableWidth * (propGS + flow)
            yb = bottomY + FLOW_GAP * HEIGHT
            topXleft = xES + availableWidth * propES
            topXright = xES + availableWidth * (propES + flow)
            yt = topY - FLOW_GAP * HEIGHT
            yMiddle = (yt + yb) / 2

            # add a path patch
            Path = mpath.Path
            path_data = [
                (Path.MOVETO, [bottomXleft, yb]),
                (Path.CURVE4, [bottomXleft, yMiddle]),
                (Path.CURVE4, [topXleft, yMiddle]),
                (Path.CURVE4, [topXleft, yt]),
                (Path.LINETO, [topXright, yt]),
                (Path.CURVE4, [topXright, yMiddle]),
                (Path.CURVE4, [bottomXright, yMiddle]),
                (Path.CURVE4, [bottomXright, yb]),
                (Path.CLOSEPOLY, [bottomXleft, yb])
            ]
            codes, verts = zip(*path_data)
            path = mpath.Path(verts, codes)
            patch = mpatches.PathPatch(
                path, facecolor=sg_colors[i], alpha=0.4, ec="none")
            ax.add_patch(patch)

            if flow > 0.05:
                percent = "%.2f%%" % (flow * 100)
                plt.text((topXleft + topXright + bottomXleft + bottomXright) / 4,
                         yMiddle, percent, ha="center", family="monospace", size=8)

            propoFilledGS[i] = propoFilledGS[i] + flow
            propoFilledES[j] = propoFilledES[j] + flow

    ax.set_xlim(0, WIDTH)
    ax.set_ylim(0, HEIGHT)
    plt.axis('off')

    return fig, ax
