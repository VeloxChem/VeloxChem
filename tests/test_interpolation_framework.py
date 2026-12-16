import numpy as np
import pytest

from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.interpolationdatapoint import InterpolationDatapoint
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.scfgradientdriver import ScfGradientDriver
from veloxchem.scfhessiandriver import ScfHessianDriver


class TestInterpolationSetup:

    @pytest.mark.timeconsuming
    def test_b_b2_matrix(self):

        def compute_numerical_b2_matrix(structure, z_matrix, delta=1e-4):

            b0 = compute_numerical_B_matrix(structure, z_matrix, delta)
            n_internal, n_cart = b0.shape
            n_atoms = structure.shape[0]

            b2 = np.zeros((n_internal, n_cart, n_cart))

            for atom in range(n_atoms):
                for coord in range(3):
                    k = atom * 3 + coord

                    structure_forward = structure.copy()
                    structure_backward = structure.copy()
                    structure_forward[atom, coord] += delta
                    structure_backward[atom, coord] -= delta

                    b_forward = compute_numerical_B_matrix(structure_forward, z_matrix, delta)
                    b_backward = compute_numerical_B_matrix(structure_backward, z_matrix, delta)

                    db_dx = (b_forward - b_backward) / (2 * delta)

                    b2[:, :, k] = db_dx

            return b2

        def compute_numerical_B_matrix(structure, z_matrix, delta=1e-4):

            interpolation_datapoint = InterpolationDatapoint(z_matrix)
            interpolation_datapoint.reset_coordinates(structure)

            q0 = interpolation_datapoint.internal_coordinates_values
            n_q = len(q0)
            n_atoms = structure.shape[0]
            ordered_z_matrix = InterpolationDatapoint.flatten_z_matrix(z_matrix)

            b = np.zeros((n_q, n_atoms * 3))

            for atom in range(n_atoms):
                for coord in range(3):

                    structure_forward = structure.copy()
                    structure_backward = structure.copy()

                    structure_forward[atom, coord] += delta
                    structure_backward[atom, coord] -= delta

                    interpolation_datapoint.reset_coordinates(structure_forward)
                    q_forward = interpolation_datapoint.internal_coordinates_values
                    interpolation_datapoint.reset_coordinates(structure_backward)
                    q_backward = interpolation_datapoint.internal_coordinates_values

                    derivative = (q_forward - q_backward) / (2 * delta)
                    for i, elem in enumerate(ordered_z_matrix):
                        if len(elem) == 4:
                            derivative[i] = (derivative[i] + np.pi) % (2 * np.pi) - np.pi

                    col_index = atom * 3 + coord
                    b[:, col_index] = derivative

            return b

        molecule_xyz = '''7

        C             -0.666468000000        -2.187340000000        -0.571285000000
        C              0.777456000000        -2.504713000000        -0.361732000000
        O              1.429604000000        -1.880916000000         0.459616000000
        H             -0.774975000000        -1.132031000000        -0.898359000000
        H             -1.225231000000        -2.339168000000         0.375900000000
        H             -1.088468000000        -2.854107000000        -1.352043000000
        H              1.251710000000        -3.291432000000        -0.939414000000'''

        molecule = Molecule.from_xyz_string(molecule_xyz)
        flat_z_matrix = [(0, 1), (0, 3), (0, 4), (0, 5), (1, 2), (1, 6), (1, 0, 3), (1, 0, 4), (1, 0, 5), (3, 0, 4), (3, 0, 5), (4, 0, 5), (0, 1, 2), (0, 1, 6), (2, 1, 6), (3, 0, 1, 2), (3, 0, 1, 6), (4, 0, 1, 2), (4, 0, 1, 6), (5, 0, 1, 2), (5, 0, 1, 6)]
        z_matrix = {
            "bonds": [z for z in flat_z_matrix if len(z) == 2],
            "angles": [z for z in flat_z_matrix if len(z) == 3],
            # The legacy flat list has no improper metadata; keep all 4-tuples
            # as dihedrals to preserve the original test behavior.
            "dihedrals": [z for z in flat_z_matrix if len(z) == 4],
            "impropers": [],
        }

        num_b = compute_numerical_B_matrix(molecule.get_coordinates_in_bohr(), z_matrix)
        num_b2 = compute_numerical_b2_matrix(molecule.get_coordinates_in_bohr(), z_matrix)

        interpolation_datapoint = InterpolationDatapoint(z_matrix)
        interpolation_datapoint.reset_coordinates(molecule.get_coordinates_in_bohr())

        b_matrix = interpolation_datapoint.b_matrix
        b2_matrix = interpolation_datapoint.b2_matrix

        # Check if the B- and B2-Matrix are correctly determined by comparing to the numerical versions

        assert np.max(np.abs(num_b - b_matrix)) < 1.0e-5
        assert np.max(np.abs(num_b2 - b2_matrix)) < 1.0e-5

    @pytest.mark.parametrize('ri', [False, True])
    @pytest.mark.timeconsuming
    def test_internal_transformation(self, ri):

        molecule_xyz = '''7

        C             -0.666468000000        -2.187340000000        -0.571285000000
        C              0.777456000000        -2.504713000000        -0.361732000000
        O              1.429604000000        -1.880916000000         0.459616000000
        H             -0.774975000000        -1.132031000000        -0.898359000000
        H             -1.225231000000        -2.339168000000         0.375900000000
        H             -1.088468000000        -2.854107000000        -1.352043000000
        H              1.251710000000        -3.291432000000        -0.939414000000'''
        molecule = Molecule.from_xyz_string(molecule_xyz)
        flat_z_matrix = [(0, 1), (0, 3), (0, 4), (0, 5), (1, 2), (1, 6), (1, 0, 3), (1, 0, 4), (1, 0, 5), (3, 0, 4), (3, 0, 5), (4, 0, 5), (0, 1, 2), (0, 1, 6), (2, 1, 6), (3, 0, 1, 2), (3, 0, 1, 6), (4, 0, 1, 2), (4, 0, 1, 6), (5, 0, 1, 2), (5, 0, 1, 6)]
        z_matrix = {
            "bonds": [z for z in flat_z_matrix if len(z) == 2],
            "angles": [z for z in flat_z_matrix if len(z) == 3],
            # The legacy flat list has no improper metadata; keep all 4-tuples
            # as dihedrals to preserve the original test behavior.
            "dihedrals": [z for z in flat_z_matrix if len(z) == 4],
            "impropers": [],
        }
        interpolation_datapoint = InterpolationDatapoint(z_matrix)
        interpolation_datapoint.cartesian_coordinates = molecule.get_coordinates_in_bohr()
        qm_driver = ScfRestrictedDriver()
        qm_driver.ri = ri
        basis = MolecularBasis.read(molecule, 'def2-svp')
        qm_driver.ostream.mute()
        scf_results = qm_driver.compute(molecule, basis)
        if ri:
            assert qm_driver._uses_ri_jk() or qm_driver._uses_ri_coulomb()
        qm_energy = qm_driver.scf_energy

        qm_grad_driver = ScfGradientDriver(qm_driver)
        qm_grad_driver.compute(molecule, basis, scf_results)
        qm_gradient = qm_grad_driver.gradient

        qm_hess_driver = ScfHessianDriver(qm_driver)
        qm_hess_driver.compute(molecule, basis)
        qm_hessian = qm_hess_driver.hessian

        interpolation_datapoint.energy = qm_energy
        interpolation_datapoint.gradient = qm_gradient
        interpolation_datapoint.hessian = qm_hessian

        interpolation_datapoint.transform_gradient_and_hessian()

        cartesian_gradient = interpolation_datapoint.backtransform_internal_gradient_to_cartesian_coordinates()
        cartesian_hessian = interpolation_datapoint.backtransform_internal_hessian_to_cartesian_coordinates()

        # Check that the if the QM Gradient is being transformed and backtransformed correclty between
        # internal and Cartesian coordinates

        assert np.max(np.abs(qm_gradient - cartesian_gradient)) < 1.0e-5
        assert np.max(np.abs(qm_hessian - cartesian_hessian)) < 1.0e-5
