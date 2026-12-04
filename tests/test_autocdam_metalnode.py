from pathlib import Path
import json

import numpy as np
import pytest
import veloxchem as vlx

from veloxchem.autocdam import AutoCDAM, CDAMCandidate, MetalNode
from veloxchem.autocdam.multisystem import build_systems, expand_system_objects
from veloxchem.autocdam.models import coerce_targets
from veloxchem.errorhandler import VeloxChemError

DATA = Path(__file__).parent / "data"
XYZ = DATA / "autocdam_al_node_fragment.xyz"
CHARGES = json.loads(
    (DATA / "autocdam_al_node_fragment_charges.json").read_text())["charges_e"]


def al_node(**kwargs):
    return MetalNode.read_xyz_file(XYZ, charge=-1, **kwargs)


def two_al_node():
    """Two copies of the fragment, 9 A apart: two Al of the same element."""
    atoms = XYZ.read_text().splitlines()[2:]
    rows = atoms + [
        f"{e} {float(x) + 9.0} {y} {z}"
        for e, x, y, z in (line.split() for line in atoms)
    ]
    molecule = vlx.Molecule.read_xyz_string(f"{len(rows)}\n\n" +
                                            "\n".join(rows))
    return MetalNode(molecule, charge=-2)


def ammine_node():
    """The fragment with one water replaced by NH3 (not typed automatically)."""
    lines = XYZ.read_text().splitlines()
    atoms = lines[2:]
    atoms[13:16] = [
        "N     0.00000    0.00000    2.00000",
        "H     0.94000    0.00000    2.38000",
        "H    -0.47000    0.81400    2.38000",
        "H    -0.47000   -0.81400    2.38000",
    ]
    text = f"{len(atoms)}\n\n" + "\n".join(atoms)
    molecule = vlx.Molecule.read_xyz_string(text)
    return MetalNode(molecule, charge=-1)


def zinc_tetrakis_azole(protonated=False):
    """Zn with four imidazolates (or imidazoles, N-H) at the tetrahedron."""
    radius = 1.36 / (2 * np.sin(np.radians(36)))
    ring = ["N", "C", "N", "C", "C"]
    rows = ["Zn 0.0 0.0 0.0"]
    for d in ([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]):
        d = np.array(d, float) / np.sqrt(3)
        p = np.cross(d, [1.0, 0.0, 0.0])
        p /= np.linalg.norm(p)
        centre = (2.0 + radius) * d
        for k, element in enumerate(ring):
            t = np.radians(72 * k)
            u = -np.cos(t) * d + np.sin(t) * p
            rows.append(f"{element} " + " ".join(map(str, centre + radius * u)))
            if element == "C" or (k == 2 and protonated):
                h = centre + (radius + (1.08 if element == "C" else 1.01)) * u
                rows.append("H " + " ".join(map(str, h)))
    molecule = vlx.Molecule.read_xyz_string(f"{len(rows)}\n\n" +
                                            "\n".join(rows))
    return MetalNode(molecule, charge=2 if protonated else -2)


class TestMetalNodeResidues:

    def test_residues_are_typed_with_charges_and_donors(self):
        node = al_node()
        kinds = [(r.kind, r.formula, r.charge) for r in node.residues]
        assert kinds == [("hydroxide", "HO", -1), ("hydroxide", "HO", -1),
                         ("carboxylate", "CHO2", -1),
                         ("carboxylate", "CHO2", -1), ("water", "H2O", 0),
                         ("water", "H2O", 0)]
        donors = [node.labels[d] for r in node.residues for d in r.donors]
        assert donors == ["O1", "O2", "O3", "O5", "O7", "O8"]
        assert all(r.bridging == 0 for r in node.residues)
        assert node._metal_charges() == {0: 3.0}
        node.check()

    def test_residue_table_prints_types_and_caps(self, capsys):
        al_node().print_residues()
        out = capsys.readouterr().out
        assert "carboxylate (formate)" in out and "hydroxide" in out
        assert "Unrecognized" not in out

    def test_unrecognized_residue_stops_until_the_user_sets_it(self):
        node = ammine_node()
        unknown = [r for r in node.residues if r.kind is None]
        assert len(unknown) == 1 and unknown[0].formula == "H3N"
        with pytest.raises(VeloxChemError, match="set_residue_type"):
            node.check()
        with pytest.raises(VeloxChemError, match="formal charge"):
            node.set_residue_type(unknown[0].number, "ammine")
        node.set_residue_type(unknown[0].number, "ammine", charge=0)
        node.check()
        assert unknown[0].label == "ammine"

    def test_azolate_rings_are_typed_but_azoles_are_not(self):
        node = zinc_tetrakis_azole()
        assert [(r.kind, r.formula, r.charge) for r in node.residues] == [
            ("azolate", "C3H3N2", -1)] * 4
        assert all(len(r.donors) == 1 and node.elements[r.donors[0]] == "N"
                   for r in node.residues)
        assert node._metal_charges() == {0: 2.0}
        node.check()
        neutral = zinc_tetrakis_azole(protonated=True)
        assert [(r.kind, r.formula, r.charge) for r in neutral.residues] == [
            ("azole", "C3H4N2", 0)] * 4
        assert neutral._metal_charges() == {0: 2.0}

    def test_phenolate_and_salicylate_but_not_a_ring_ketone(self):
        # Zn chelated by a 2-oxidobenzoate (salicylate, -2) through the
        # phenolate O and one carboxylate O; a (flat) cyclohexanone far away
        # must not count as a phenolate
        centre, r = np.array([4.0, 0.0, 0.0]), 1.39
        ring = [centre + r * np.array([np.cos(t), np.sin(t), 0.0])
                for t in np.radians([180, 120, 60, 0, -60, -120])]
        atoms = [("Zn", np.array([0.9, 3.1, 0.0]))]
        atoms += [("C", c) for c in ring]
        atoms += [("O", ring[1] + 1.30 * (ring[1] - centre) / r),
                  ("C", ring[0] + 1.48 * (ring[0] - centre) / r),
                  ("O", np.array([0.5, 1.07, 0.0])),
                  ("O", np.array([0.5, -1.07, 0.0]))]
        atoms += [("H", ring[k] + 1.08 * (ring[k] - centre) / r)
                  for k in (2, 3, 4, 5)]
        base = np.array([0.0, 0.0, -8.0])
        ketone = [base + 1.53 * np.array([np.cos(t), np.sin(t), 0.0])
                  for t in np.radians(range(0, 360, 60))]
        atoms += [("C", c) for c in ketone]
        atoms.append(("O", ketone[0] + np.array([1.22, 0.0, 0.0])))
        for c in ketone[1:]:
            radial = (c - base) / 1.53
            for dz in (0.9, -0.9):
                atoms.append(("H", c + 0.6 * radial + np.array([0, 0, dz])))
        rows = [f"{e} {x:.4f} {y:.4f} {z:.4f}" for e, (x, y, z) in atoms]
        molecule = vlx.Molecule.read_xyz_string(f"{len(rows)}\n\n" +
                                                "\n".join(rows))
        node = MetalNode(molecule, charge=0)
        kinds = {r.formula: (r.kind, r.charge) for r in node.residues}
        assert kinds["C7H4O3"] == ("carboxylate-phenolate", -2)
        assert kinds["C6H10O"] == (None, None)

    def test_charges_that_do_not_add_up_are_refused(self):
        node = al_node(metal_charges={"Al": 2})
        with pytest.raises(VeloxChemError, match="add up"):
            node.check()


class TestMetalNodeTargets:

    def test_grouped_distances_and_cis_trans_angle_rmsds(self):
        targets = al_node().targets("Al in MOF", {"weight": 2.0})
        assert sorted(targets) == [
            "Al in MOF: Al-O(carboxylate)", "Al in MOF: Al-O(hydroxide)",
            "Al in MOF: Al-O(water) [bound water, monitor]",
            "Al in MOF: cis O-Al-O RMSD", "Al in MOF: trans O-Al-O RMSD"
        ]
        hydroxide = targets["Al in MOF: Al-O(hydroxide)"]
        assert hydroxide["atoms"] == [["Al", "O1"], ["Al", "O2"]]
        assert hydroxide["value"] == pytest.approx(1.9)
        assert hydroxide["tolerance"] == 0.05 and hydroxide["weight"] == 2.0
        # bound water is tracked, never fitted, and not in the angles
        water = targets["Al in MOF: Al-O(water) [bound water, monitor]"]
        assert (water["role"], water["weight"], water["evaluate"]) == (
            "monitor", 0.0, "always")
        assert len(targets["Al in MOF: cis O-Al-O RMSD"]["atoms"]) == 4
        assert len(targets["Al in MOF: trans O-Al-O RMSD"]["atoms"]) == 2
        waters = {"O7", "O8"}
        assert not any(set(t) & waters for kind in ("cis", "trans")
                       for t in targets[f"Al in MOF: {kind} O-Al-O RMSD"]["atoms"])
        assert targets["Al in MOF: cis O-Al-O RMSD"]["value"] == 0.0

    def test_targets_cover_every_metal_of_the_fitted_element(self):
        node = two_al_node()
        assert node.metal == 0 and node.fitted == (0, 19)
        targets = node.targets("node", {})
        hydroxide = targets["node: Al-O(hydroxide)"]
        assert hydroxide["atoms"] == [["Al1", "O1"], ["Al1", "O2"],
                                      ["Al2", "O9"], ["Al2", "O10"]]
        assert hydroxide["value"] == pytest.approx(1.9)
        cis = targets["node: cis O-Al-O RMSD"]["atoms"]
        assert len(cis) == 8 and {t[1] for t in cis} == {"Al1", "Al2"}
        assert len(targets["node: trans O-Al-O RMSD"]["atoms"]) == 4

    def test_reference_by_residue_type_and_tolerances(self):
        targets = al_node().targets(
            "node", {
                "reference": {"hydroxide": 1.87, "carboxylate": 1.93},
                "tolerance": {"distance": 0.02, "angle": 5.0},
                "role": "required"
            })
        assert targets["node: Al-O(hydroxide)"]["value"] == 1.87
        assert targets["node: Al-O(carboxylate)"]["value"] == 1.93
        water = targets["node: Al-O(water) [bound water, monitor]"]
        assert water["value"] == pytest.approx(1.9)
        assert targets["node: cis O-Al-O RMSD"]["tolerance"] == 5.0
        assert all(t["role"] == "required" for k, t in targets.items()
                   if "bound water" not in k)
        assert water["role"] == "monitor"

    def test_type_tolerance_heavy_rmsd_and_weights_by_kind(self):
        targets = al_node().targets(
            "node", {"tolerance": {"hydroxide": 0.15, "heavy_rmsd": 0.3},
                     "weight": {"angle": 3.0, "heavy_rmsd": 5.0}})
        assert targets["node: Al-O(hydroxide)"]["tolerance"] == 0.15
        assert targets["node: Al-O(carboxylate)"]["tolerance"] == 0.05
        assert "weight" not in targets["node: Al-O(carboxylate)"]
        assert targets["node: cis O-Al-O RMSD"]["weight"] == 3.0
        heavy = targets["node: heavy-atom RMSD"]
        assert heavy["property"] == "heavy_rmsd" and heavy["weight"] == 5.0
        assert heavy["tolerance"] == 0.3 and heavy["value"] == 0.0
        # Al, 4 hydroxide/carboxylate O + 2 formate O' + 2 C; no water O
        assert len(heavy["atoms"]) == 9 and not {"O7", "O8"} & set(heavy["atoms"])
        assert "node: heavy-atom RMSD" not in al_node().targets("node", {})

    @pytest.mark.parametrize("values, message", [
        ({"reference": {"oxo": 1.8}}, "no donor of type"),
        ({"atoms": ["Al", "O1"]}, "unsupported keys"),
        ({"tolerance": {"oxo": 0.15}}, "tolerance keys"),
        ({"weight": {"bond": 2.0}}, "weight keys"),
    ])
    def test_bad_node_settings_are_reported(self, values, message):
        with pytest.raises(VeloxChemError, match=message):
            al_node().targets("node", values)


class TestMetalNodeInStudy:

    def test_expansion_gives_a_framework_system_and_ordinary_targets(self):
        node = al_node(charges=CHARGES)
        properties = {
            "IOD": {"value": 1.9, "tolerance": 0.05, "role": "required"},
            "Al in MOF": {"system": node, "weight": 1.0},
        }
        expanded, systems = expand_system_objects(properties, None, "tip3p")
        assert systems["water"] == {"type": "aqueous"}
        spec = systems["node"]
        assert spec["representation"] == "cdam" and spec["target_metal"] == "Al"
        assert spec["charges"] == CHARGES and "metal_charges" not in spec
        assert "IOD" in expanded and "Al in MOF" not in expanded
        targets = coerce_targets(expanded)
        assert all(t.metadata.get("system") in (None, "node") for t in targets)

    def test_group_scheme_and_charge_file(self, tmp_path):
        spec = al_node().system(water_model="TIP3P")
        assert spec["charges"] == "groups" and spec["water_model"] == "tip3p"
        assert spec["metal_charges"] == {"Al": 3.0}
        assert spec["group_charges"] == {"O1": -1, "O2": -1, "O3": -1, "O5": -1}
        charge_file = tmp_path / "charges.json"
        charge_file.write_text(json.dumps({
            "charges_e": CHARGES, "metal_charges": {"Al": 3},
            "group_charges": {"O1": -1}, "water_model": "spce"}))
        spec = al_node(charges=str(charge_file)).system(water_model="tip3p")
        assert spec["charges"] == CHARGES and spec["water_model"] == "spce"
        assert spec["group_charges"] == {"O1": -1}

    def test_waters_need_a_supported_water_model(self):
        with pytest.raises(VeloxChemError, match="water residues"):
            al_node().system(water_model="tip4pew")

    def test_node_targets_are_measured_on_the_minimized_framework(self):
        node = al_node(charges=CHARGES)
        properties = {"Al in MOF": {"system": node}}
        expanded, systems = expand_system_objects(properties, None, "spce")
        assert "water" not in systems
        targets = coerce_targets(expanded)
        router = build_systems(systems, targets, None, None)
        framework = router.systems["node"]
        result = framework.calculate(
            CDAMCandidate("Al", 3, metal_lj_sigma=2.0, metal_lj_epsilon=0.2,
                          dummy_charge=0.5, bond_force_constant=3000.0),
            targets)
        assert not result.failed, result.failure_reason
        values = result.values
        for name in ("Al-O(hydroxide)", "Al-O(carboxylate)",
                     "Al-O(water) [bound water, monitor]"):
            assert 1.5 < values[f"Al in MOF: {name}"] < 3.0
        assert 0.0 <= values["Al in MOF: cis O-Al-O RMSD"] < 45.0
        assert result.metadata["Al in MOF: cis O-Al-O RMSD"]["unit"] == "degree"

    def test_driver_setup_registers_the_node(self):
        fit = AutoCDAM()
        fit.update_settings({"cheap_first": False})
        fit.setup(CDAMCandidate("Al", 3, water_model="spce"), {
            "IOD": {"value": 1.9, "tolerance": 0.05, "role": "required"},
            "Al in MOF": {"system": al_node(charges=CHARGES)},
        })
        names = [t.name for t in fit.targets]
        assert "IOD" in names and "Al in MOF: Al-O(hydroxide)" in names
        assert set(fit.system_router.systems) == {"water", "node"}
