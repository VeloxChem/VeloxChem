#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright 2018-2025 VeloxChem developers
#
#  Redistribution and use in source and binary forms, with or without modification,
#  are permitted provided that the following conditions are met:
#
#  1. Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#  2. Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#  3. Neither the name of the copyright holder nor the names of its contributors
#     may be used to endorse or promote products derived from this software without
#     specific prior written permission.
#
#  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
#  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
#  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
#  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
from mpi4py import MPI
import numpy as np

from .veloxchemlib import (mpi_master, bohr_in_angstrom,
                           chemical_element_identifier, FikaClassicalSystem,
                           FikaForceField, FikaResidue)
from .fikapotfilesource import parse_potfile_source


class FikaPotfileReader:
    """
    Reads a potential file with an ``@environment`` section into a fika
    classical system.

    The environment lists the atoms as

        element x y z residue_name residue_index atom_name

    and may be followed by ``@charges`` and ``@polarizabilities`` sections
    holding one template per residue name. A residue name ending in ``_pe``
    is polarizable, one ending in ``_npe`` is nonpolarizable; without these
    suffixes, the presence of a polarizability template decides. The
    residue index groups the atoms into residues: consecutive lines with the
    same index form one residue, and each residue needs its own index.
    Coordinates are in the unit given by the ``units`` entry (angstrom by
    default) and are converted to bohr.

    A charge template lists every atom of the residue, in order, as

        element q residue_name

    A polarizability line is

        element xx xy xz yy yz zz residue_name [atom_index]

    Without the atom index, the template lists every atom of the residue in
    order. With the 1-based atom index, which every line of the template
    must then give, the template lists a subset in increasing order; the
    element must match that atom, and the atoms not listed are not
    polarizable. Polarizabilities must be isotropic (equal diagonal and zero
    off-diagonal components); an anisotropic tensor is an error.

    :param comm:
        The MPI communicator: the master rank reads the file and broadcasts
        its contents.

    Instance variables
        - comm: The MPI communicator.
        - rank: The rank of this process.
    """

    def __init__(self, comm=None):
        """
        Initializes the potential-file reader.
        """

        if comm is None:
            comm = MPI.COMM_WORLD

        self.comm = comm
        self.rank = comm.Get_rank()

    def read_data(self, potfile):
        """Read and broadcast parsed data from a file or inline source."""

        data = None
        source = None
        error = None
        if self.rank == mpi_master():
            try:
                data, source = parse_potfile_source(potfile)
            except Exception as exc:
                error = (type(exc).__name__, str(exc))
        data, source, error = self.comm.bcast(
            (data, source, error), root=mpi_master())
        if error is not None:
            error_type, message = error
            if error_type == 'FileNotFoundError':
                raise FileNotFoundError(message)
            if error_type == 'TypeError':
                raise TypeError(message)
            raise ValueError(message)
        return data, source

    def read(self, potfile):
        """
        Reads a potential file.

        :param potfile:
            A legacy file path or a potfile descriptor dictionary. Explicit
            descriptors have ``type`` equal to ``file`` (with ``path``) or
            ``string`` (with inline ``text``).

        :return:
            The FikaClassicalSystem of the environment.
        """

        data, source = self.read_data(potfile)
        return self._build(data, source)

    def _build(self, data, source):

        environment = data.get('environment')
        if not isinstance(environment, dict) or 'xyz' not in environment:
            raise ValueError(
                f'{source}: missing @environment section with xyz')

        units = str(environment.get('units', 'angstrom')).lower()
        if len(units) >= 3 and units == 'angstrom'[:len(units)]:
            scale = 1.0 / bohr_in_angstrom()
        elif units in ('au', 'bohr'):
            scale = 1.0
        else:
            raise ValueError(f'{source}: unknown units {units}')

        xyz = environment['xyz']
        if isinstance(xyz, str):
            xyz = [xyz]

        residues = {'order': [], 'names': []}
        last_key = None
        for number, line in enumerate(xyz, start=1):
            fields = line.split()
            if len(fields) not in (6, 7):
                raise ValueError(
                    f'{source}: xyz line {number}: needs element, three ' +
                    'coordinates, residue name, residue index and atom name')
            element = chemical_element_identifier(fields[0].upper())
            if element <= 0:
                raise ValueError(
                    f'{source}: xyz line {number}: unknown element ' +
                    f"'{fields[0]}'")
            try:
                coordinates = [float(x) for x in fields[1:4]]
            except ValueError:
                raise ValueError(
                    f'{source}: xyz line {number}: invalid coordinates')
            if not all(np.isfinite(coordinates)):
                raise ValueError(
                    f'{source}: xyz line {number}: invalid coordinates')
            try:
                key = int(fields[5])
            except ValueError:
                raise ValueError(
                    f'{source}: xyz line {number}: invalid residue index ' +
                    f"'{fields[5]}'")
            name = fields[4]
            if key not in residues:
                residues[key] = {
                    'name': name,
                    'elements': [],
                    'coordinates': [],
                }
                residues['order'].append(key)
                if name not in residues['names']:
                    residues['names'].append(name)
            elif last_key != key:
                raise ValueError(
                    f'{source}: xyz line {number}: duplicate residue index ' +
                    f'{key} ({name}); each residue needs its own index, ' +
                    'on consecutive lines')
            residues[key]['elements'].append(element)
            residues[key]['coordinates'].append(
                [x * scale for x in coordinates])
            last_key = key

        for key in residues['order']:
            residues[key]['coordinates'] = np.array(
                residues[key]['coordinates'])

        charges = self._parse_charges(data.get('charges', []), source)
        polarizabilities = self._parse_polarizabilities(
            data.get('polarizabilities', []), source)

        fields = {}
        for name in residues['names']:
            first = next(key for key in residues['order']
                         if residues[key]['name'] == name)
            count = len(residues[first]['elements'])
            q = charges.get(name)
            if q is None:
                q = [0.0] * count
            elif len(q) != count:
                raise ValueError(
                    f'{source}: residue {name} has {count} atoms, but ' +
                    f'{len(q)} charges')
            if name.endswith('_npe'):
                polarizable = False
            elif name.endswith('_pe'):
                polarizable = True
            else:
                polarizable = name in polarizabilities
            alphas = None
            if polarizable:
                pol = polarizabilities.get(name)
                if pol is None:
                    raise ValueError(
                        f'{source}: polarizable residue {name} has no ' +
                        'polarizabilities')
                alphas = self._template_alphas(name, pol,
                                               residues[first]['elements'],
                                               source)
            fields[name] = (f'potfile_{len(fields)}', polarizable, q, alphas)

        system = FikaClassicalSystem()
        for name, (label, _, q, alphas) in fields.items():
            system.add_force_field(FikaForceField(label, name, q, alphas))

        index_of = {}
        for key in residues['order']:
            residue = residues[key]
            name = residue['name']
            label, polarizable, q, _ = fields[name]
            if len(residue['elements']) != len(q):
                raise ValueError(
                    f'{source}: residue {name} {key} has ' +
                    f'{len(residue["elements"])} atoms, but {len(q)} charges')
            index = index_of.get(name, 0)
            index_of[name] = index + 1
            system.add_residue(
                FikaResidue(name, index, label, residue['elements'],
                            residue['coordinates'], polarizable))

        return system

    def _parse_charges(self, lines, source):

        charges = {}
        for number, line in enumerate(lines, start=1):
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(
                    f'{source}: charge line {number}: needs element, ' +
                    'charge and residue')
            try:
                charge = float(fields[1])
            except ValueError:
                raise ValueError(
                    f'{source}: charge line {number}: invalid charge ' +
                    f"'{fields[1]}'")
            if not np.isfinite(charge):
                raise ValueError(
                    f'{source}: charge line {number}: invalid charge ' +
                    f"'{fields[1]}'")
            charges.setdefault(fields[2], []).append(charge)
        return charges

    def _parse_polarizabilities(self, lines, source):

        polarizabilities = {}
        for number, line in enumerate(lines, start=1):
            fields = line.split()
            if len(fields) not in (8, 9):
                raise ValueError(
                    f'{source}: polarizability line {number}: needs ' +
                    'element, six tensor components and residue, ' +
                    'optionally followed by the atom index')
            atom = None
            element = None
            if len(fields) == 9:
                try:
                    atom = int(fields[8])
                except ValueError:
                    raise ValueError(
                        f'{source}: polarizability line {number}: invalid ' +
                        f"atom index '{fields[8]}'")
                element = chemical_element_identifier(fields[0].upper())
                if element <= 0:
                    raise ValueError(
                        f'{source}: polarizability line {number}: unknown ' +
                        f"element '{fields[0]}'")
            try:
                values = [float(x) for x in fields[1:7]]
            except ValueError:
                raise ValueError(
                    f'{source}: polarizability line {number}: invalid ' +
                    'polarizability')
            if not all(np.isfinite(values)):
                raise ValueError(
                    f'{source}: polarizability line {number}: invalid ' +
                    'polarizability')
            # The components are xx, xy, xz, yy, yz, zz. Differences up to
            # 1.0e-6 times the largest component are accepted, so that
            # isotropic tensors whose components were rounded separately
            # pass.
            xx, xy, xz, yy, yz, zz = values
            deviation = max(abs(xy), abs(xz), abs(yz), abs(xx - yy),
                            abs(xx - zz), abs(yy - zz))
            if deviation > 1.0e-6 * max(abs(x) for x in values):
                raise ValueError(
                    f'{source}: polarizability line {number}: anisotropic ' +
                    f'polarizability of {fields[0]} in residue {fields[7]}; ' +
                    'the fika embedding needs isotropic polarizabilities ' +
                    '(xx = yy = zz, xy = xz = yz = 0)')
            polarizabilities.setdefault(fields[7], []).append({
                'number': number,
                'symbol': fields[0],
                'element': element,
                'atom': atom,
                'alpha': (xx + yy + zz) / 3.0,
            })
        return polarizabilities

    def _template_alphas(self, name, lines, elements, source):
        """
        Returns the polarizabilities of a residue template as
        {0-based atom: isotropic alpha}.

        :param name:
            The residue name.
        :param lines:
            The parsed polarizability lines of the residue name.
        :param elements:
            The elements of the first residue with this name.
        :param source:
            The name of the potential file, for error messages.
        """

        count = len(elements)
        indexed = [line['atom'] is not None for line in lines]

        if not any(indexed):
            if len(lines) != count:
                raise ValueError(
                    f'{source}: residue {name} has {count} atoms, but ' +
                    f'{len(lines)} polarizabilities; list every atom, or ' +
                    'give the atom index (1-based) after the residue name')
            return {i: line['alpha'] for i, line in enumerate(lines)}

        if not all(indexed):
            raise ValueError(
                f'{source}: residue {name}: either all or none of its ' +
                'polarizability lines give an atom index')

        alphas = {}
        previous = 0
        for line in lines:
            atom = line['atom']
            prefix = f'{source}: polarizability line {line["number"]}: '
            if atom < 1 or atom > count:
                raise ValueError(
                    prefix + f'atom index {atom} outside 1..{count} of ' +
                    f'residue {name}')
            if atom <= previous:
                raise ValueError(
                    prefix + f'atom indices of residue {name} must ' +
                    'increase')
            if line['element'] != elements[atom - 1]:
                raise ValueError(
                    prefix + f'atom {atom} of residue {name} is not ' +
                    f'{line["symbol"]}')
            alphas[atom - 1] = line['alpha']
            previous = atom
        return alphas
