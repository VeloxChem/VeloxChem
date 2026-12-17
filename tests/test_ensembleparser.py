import pytest
import numpy as np
import sys

import veloxchem.trajectoryparserbase as trajectoryparserbase_module
from veloxchem.embeddingparser import EmbeddingParser
from veloxchem.embeddingpotfilewriter import EmbeddingPotfileWriter
from veloxchem.ensembleparser import EnsembleParser
from veloxchem.fikaembedding import fika_embedding_sanity_check
from veloxchem.fikapotfilereader import FikaPotfileReader
from veloxchem.inputparser import InputParser

pytest.importorskip("MDAnalysis")


def make_simple_tip3_pdb(tmp_path):
    """Writes a simple PDB containing one QM atom and one TIP3 water."""

    pdb_path = tmp_path / "simple_tip3.pdb"
    pdb_lines = [
        _make_pdb_record(1, "C1", "LIG", "A", 1, 0.0, 0.0, 0.0, "C", record_name="HETATM"),
        _make_pdb_record(2, "OH2", "TIP3", "A", 2, 2.0, 0.0, 0.0, "O", record_name="HETATM"),
        _make_pdb_record(3, "H1", "TIP3", "A", 2, 2.7, 0.0, 0.0, "H", record_name="HETATM"),
        _make_pdb_record(4, "H2", "TIP3", "A", 2, 1.7, 0.7, 0.0, "H", record_name="HETATM"),
        "END",
    ]
    pdb_path.write_text("\n".join(pdb_lines) + "\n")
    return pdb_path


def make_reused_resid_pdb(tmp_path):
    """
    Writes a PDB with one QM atom and three TIP3 waters: resid 2 of chain W,
    resid 3 of chain W and resid 2 of chain X, in this order.
    """

    pdb_path = tmp_path / "reused_resid.pdb"
    records = [
        _make_pdb_record(1, "C1", "LIG", "A", 1, 0.0, 0.0, 0.0, "C",
                         record_name="HETATM"),
    ]
    serial = 2
    for chain, resid, x in (("W", 2, 3.0), ("W", 3, -3.0), ("X", 2, 0.0)):
        y = 3.0 if chain == "X" else 0.0
        for name, dx, dy, element in (("OH2", 0.0, 0.0, "O"),
                                      ("H1", 0.7, 0.0, "H"),
                                      ("H2", -0.3, 0.7, "H")):
            records.append(
                _make_pdb_record(serial, name, "TIP3", chain, resid, x + dx,
                                 y + dy, 0.0, element, record_name="HETATM"))
            serial += 1
    pdb_path.write_text("\n".join(records + ["END"]) + "\n")
    return pdb_path


def _make_pdb_record(serial, atom_name, residue_name, chain, resid, x, y, z, element,
                     record_name="ATOM"):
    """Format a single ATOM/HETATM record for a PDB file."""
    return (
        f"{record_name:<6s}{serial:5d} "
        f"{atom_name:^4s} "
        f"{residue_name:>4s}"
        f"{chain:1s}{resid:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}"
        f"{1.00:6.2f}{0.00:6.2f}          "
        f"{element:>2s}"
    )


class TestEnsembleParser:

    @pytest.mark.parametrize(
        ("mda_version", "expected_kwargs"),
        [
            ("2.7.9", {"guess_bonds": True}),
            (
                "2.8.0",
                {"to_guess": ("bonds", "angles", "dihedrals")},
            ),
        ],
    )
    def test_mdanalysis_pdb_version_options(
        self, monkeypatch, tmp_path, mda_version, expected_kwargs
    ):
        class UniverseCalled(Exception):
            pass

        universe_kwargs = {}

        # A real file is needed because structures() checks for CONECT
        # records before creating the (mocked) Universe. This file has none,
        # so the version-dependent bond-guessing options are exercised.
        pdb_path = make_simple_tip3_pdb(tmp_path)

        def fake_version(distribution_name):
            assert distribution_name == "MDAnalysis"
            return mda_version

        def fake_universe(*args, **kwargs):
            universe_kwargs.update(kwargs)
            raise UniverseCalled

        monkeypatch.setattr(trajectoryparserbase_module, "version",
                            fake_version)
        monkeypatch.setattr(
            trajectoryparserbase_module.mda,
            "Universe",
            fake_universe,
        )

        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()

        with pytest.raises(UniverseCalled):
            ens_parser.structures(
                pdb_file=pdb_path,
                qm_region="resname LIG",
            )

        assert universe_kwargs == expected_kwargs

    def test_pdb_file_and_tip3_pe_pot_files(self, tmp_path):
        from veloxchem.veloxchemlib import mpi_master

        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()

        snapshots = ens_parser.structures(
            pdb_file=simple_tip3_pdb,
            qm_region="resname LIG",
            pe_cutoff=3.0,
        )

        assert len(snapshots) == 1
        assert snapshots[0]["qm_atom_names"].tolist() == ["C1"]
        assert snapshots[0]["pe_atom_names"].tolist() == ["OH2", "H1", "H2"]
        assert snapshots[0]["pe_resnames"].tolist() == ["TIP3"] * 3

        tip3p_snapshot = dict(snapshots[0])
        tip3p_snapshot["frame"] = 1
        tip3p_snapshot["pe_resnames"] = np.array(["TIP3P"] * 3, dtype=object)

        writer = EmbeddingPotfileWriter()
        writer.ostream.mute()
        writer.set_env_models(pe_model="SEP")
        writer.write_pot_files(
            [snapshots[0], tip3p_snapshot],
            outdir=tmp_path,
        )

        if writer.rank == mpi_master():
            for frame, resname in ((0, "TIP3"), (1, "TIP3P")):
                pot_text = (
                    tmp_path / f"pe_frame_{frame:06d}.pot"
                ).read_text()
                charge_lines = pot_text.split(
                    "@charges\n", 1
                )[1].split("@end", 1)[0].splitlines()

                assert [line.split() for line in charge_lines] == [
                    ["O", "-0.67444000", f"{resname}_pe"],
                    ["H", "0.33722000", f"{resname}_pe"],
                    ["H", "0.33722000", f"{resname}_pe"],
                ]
                assert "@polarizabilities\n" in pot_text

    def test_pspc_pe_potfile_round_trip(self, tmp_path):
        from veloxchem.veloxchemlib import (bohr_in_angstrom,
                                            fika_classical_charges,
                                            fika_polarizable_sites)

        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()
        snapshot = ens_parser.structures(
            pdb_file=make_simple_tip3_pdb(tmp_path),
            qm_region="resname LIG",
            pe_cutoff=3.0,
        )[0]

        writer = EmbeddingPotfileWriter()
        writer.ostream.mute()
        writer.set_env_models(pe_model="PSPC")
        text = writer.render_potfile(snapshot)

        system = FikaPotfileReader().read({"type": "string", "text": text})
        assert system.number_of_residues(True) == 1
        assert fika_classical_charges(system)[0] == [-0.669, 0.3345, 0.3345]

        # The hydrogens are written with zero polarizabilities, so the
        # oxygen is the only polarizable site.
        positions, alphas, owners = fika_polarizable_sites(system)
        assert np.allclose(positions,
                           np.array([[2.0, 0.0, 0.0]]) / bohr_in_angstrom())
        assert alphas == pytest.approx([9.718])
        assert owners == [0]

    def test_tip3_npe_only_pot_files(self, tmp_path):
        from veloxchem.veloxchemlib import mpi_master

        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()

        snapshots = ens_parser.structures(
            pdb_file=simple_tip3_pdb,
            qm_region="resname LIG",
            npe_cutoff=3.0,
        )

        tip3p_snapshot = dict(snapshots[0])
        tip3p_snapshot["frame"] = 1
        tip3p_snapshot["npe_resnames"] = np.array(["TIP3P"] * 3, dtype=object)

        writer = EmbeddingPotfileWriter()
        writer.ostream.mute()
        writer.set_env_models(pe_model="SEP", npe_model="tip3p")
        writer.write_pot_files(
            [snapshots[0], tip3p_snapshot],
            outdir=tmp_path,
        )

        if writer.rank == mpi_master():
            for frame, resname in ((0, "TIP3"), (1, "TIP3P")):
                pot_text = (
                    tmp_path / f"pe_frame_{frame:06d}.pot"
                ).read_text()
                charge_lines = pot_text.split(
                    "@charges\n", 1
                )[1].split("@end", 1)[0].splitlines()

                assert [line.split() for line in charge_lines] == [
                    ["O", "-0.83400000", f"{resname}_npe"],
                    ["H", "0.41700000", f"{resname}_npe"],
                    ["H", "0.41700000", f"{resname}_npe"],
                ]
                assert "@polarizabilities\n" not in pot_text

    def test_embedding_parser_writes_explicit_potfile(self, tmp_path):
        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        parser = EmbeddingParser()
        parser.ostream.mute()

        snapshot = parser.parse(
            pdb_file=simple_tip3_pdb,
            qm_region="resname LIG",
            pe_cutoff=3.0,
        )
        potfile = parser.write_pot_file(
            snapshot,
            tmp_path / "embedding.pot",
            pe_model="SEP",
        )

        if parser.rank == trajectoryparserbase_module.mpi_master():
            assert potfile == tmp_path / "embedding.pot"
            assert potfile.is_file()
            assert "@polarizabilities\n" in potfile.read_text()

    def test_embedding_parser_reads_pdb_with_embedding(self, tmp_path):
        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        potfile = tmp_path / "embedding.pot"
        parser = EmbeddingParser()
        parser.ostream.mute()

        molecule, embedding = parser.read_pdb(
            simple_tip3_pdb,
            output_potfile=potfile,
            qm_region="resname LIG",
            qm_charge=0,
            qm_multiplicity=1,
            pe_cutoff=3.0,
            embedding_settings={"switching": None},
        )

        assert molecule.number_of_atoms() == 1
        assert molecule.get_labels() == ["C"]
        assert molecule.get_charge() == 0
        assert molecule.get_multiplicity() == 1
        assert embedding == {
            "settings": {
                "embedding_method": "fika",
                "switching": None,
            },
            "inputs": {
                "potfile": {
                    "type": "file",
                    "path": str(potfile),
                },
            },
        }
        fika_embedding_sanity_check(embedding)
        if parser.rank == trajectoryparserbase_module.mpi_master():
            assert potfile.is_file()
            source = InputParser(potfile).input_dict["source"]
            assert source["pdb_file"] == str(simple_tip3_pdb)
            assert source["qm_region"] == "resname LIG"
            assert source["pe_cutoff_angstrom"] == "3.0"
            assert source["pe_models"] == "CP3, SEP"

    def test_embedding_parser_reads_pdb_with_inline_embedding(self, tmp_path):
        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        parser = EmbeddingParser()
        parser.ostream.mute()

        molecule, embedding = parser.read_pdb(
            simple_tip3_pdb,
            qm_region="resname LIG",
            pe_cutoff=3.0,
        )

        assert molecule.number_of_atoms() == 1
        potfile = embedding["inputs"]["potfile"]
        assert potfile["type"] == "string"
        assert "@environment\n" in potfile["text"]
        source = InputParser.from_string(potfile["text"]).input_dict["source"]
        assert source["pdb_file"] == str(simple_tip3_pdb)
        assert source["frame"] == "0"
        assert source["qm_charge"] == "0"
        classical_system = FikaPotfileReader().read(potfile)
        assert classical_system.number_of_residues(True) == 1
        fika_embedding_sanity_check(embedding)

    def test_potfile_keeps_residues_with_reused_resid(self, tmp_path):

        parser = EmbeddingParser()
        parser.ostream.mute()
        _, embedding = parser.read_pdb(
            make_reused_resid_pdb(tmp_path),
            qm_region="resname LIG",
            pe_cutoff=5.0,
        )

        # the reader groups atoms by the resid column; the PDB resid 2
        # of chains W and X must stay two residues
        classical_system = FikaPotfileReader().read(
            embedding["inputs"]["potfile"])
        assert classical_system.number_of_residues(True) == 3

    def test_potfile_writer_errors_name_source_resid(self, tmp_path):

        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()
        snapshot = ens_parser.structures(
            pdb_file=make_reused_resid_pdb(tmp_path),
            qm_region="resname LIG",
            pe_cutoff=5.0,
        )[0]
        assert snapshot["pe_resids"].tolist() == [2, 2, 2, 3, 3, 3, 2, 2, 2]
        assert snapshot["pe_resindices"].tolist() == [1, 1, 1, 2, 2, 2,
                                                      3, 3, 3]

        writer = EmbeddingPotfileWriter()
        writer.ostream.mute()
        writer.set_env_models(pe_model="SEP")

        changed = dict(snapshot)
        changed["pe_atom_names"] = np.array(
            ["OH2", "H1", "H2"] * 2 + ["OH2", "H2", "H1"], dtype=object)
        with pytest.raises(ValueError,
                           match=(r"Residue index 2 \(source resid 2\) has "
                                  r"pattern .*, while residue index 4 "
                                  r"\(source resid 2\) has pattern")):
            writer.validate_snapshot(changed)

        shared = {
            "pe_coords": np.zeros((3, 3)),
            "npe_coords": np.zeros((1, 3)),
            "pe_resids": np.array([2, 2, 2]),
            "pe_resindices": np.array([3, 3, 3]),
            "npe_resids": np.array([2]),
            "npe_resindices": np.array([3]),
        }
        with pytest.raises(ValueError,
                           match=(r"shared residue indices: "
                                  r"4 \(source resid 2\)")):
            writer.validate_partition(shared)

    def test_potfile_writer_needs_resindices(self, tmp_path):

        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()
        snapshot = ens_parser.structures(
            pdb_file=make_reused_resid_pdb(tmp_path),
            qm_region="resname LIG",
            pe_cutoff=5.0,
        )[0]

        writer = EmbeddingPotfileWriter()
        writer.ostream.mute()
        writer.set_env_models(pe_model="SEP")

        # the source resids do not stand in for missing residue indices
        missing = dict(snapshot)
        del missing["pe_resindices"]
        for check in (writer.validate_snapshot, writer.validate_partition):
            with pytest.raises(ValueError,
                               match=(r"pe_resindices is missing or wrong "
                                      r"length in snapshots \(0 for 9 "
                                      r"atoms\)")):
                check(missing)

    def test_potfile_reader_rejects_duplicate_resid(self):

        lines = []
        for x, resid in ((0.0, 1), (3.0, 2), (6.0, 1)):
            lines.extend([
                f"O  {x:.3f}  0.000  0.000  HOH_pe  {resid}  O",
                f"H  {x + 0.757:.3f}  0.000  0.586  HOH_pe  {resid}  H1",
                f"H  {x - 0.757:.3f}  0.000  0.586  HOH_pe  {resid}  H2",
            ])
        text = "\n".join(["@environment", "units: angstrom", "xyz:"] +
                         lines + ["@end"]) + "\n"
        with pytest.raises(ValueError,
                           match=(r"xyz line 7: duplicate residue index 1 "
                                  r"\(HOH_pe\)")):
            FikaPotfileReader().read({"type": "string", "text": text})

    def test_embedding_parser_read_pdb_rejects_other_extensions(self,
                                                                tmp_path):
        parser = EmbeddingParser()
        with pytest.raises(
                ValueError,
                match=r"EmbeddingParser\.read_pdb requires a \.pdb file"):
            parser.read_pdb(
                tmp_path / "structure.xyz",
                output_potfile=tmp_path / "embedding.pot",
                pe_cutoff=3.0,
            )

    def test_embedding_parser_shows_potfile_environment(self, tmp_path,
                                                        monkeypatch):
        simple_tip3_pdb = make_simple_tip3_pdb(tmp_path)
        parser = EmbeddingParser()
        parser.ostream.mute()
        molecule, embedding = parser.read_pdb(
            simple_tip3_pdb,
            qm_region="resname LIG",
            pe_cutoff=3.0,
        )

        class FakeViewer:

            def __init__(self, width, height):
                self.width = width
                self.height = height
                self.models = []
                self.styles = []
                self.shown = False

            def setViewStyle(self, style):
                self.view_style = style

            def addModel(self, model):
                self.models.append(model)

            def setStyle(self, selector, style):
                self.styles.append((selector, style))

            def zoomTo(self):
                self.zoomed = True

            def show(self):
                self.shown = True

        class FakePy3Dmol:

            viewer = None

            @staticmethod
            def view(width, height):
                FakePy3Dmol.viewer = FakeViewer(width, height)
                return FakePy3Dmol.viewer

        monkeypatch.setitem(sys.modules, "py3Dmol", FakePy3Dmol)
        result = parser.show_embedding(
            molecule,
            embedding=embedding,
            width=320,
            height=240,
            mm_opacity=0.5,
        )

        viewer = FakePy3Dmol.viewer
        assert result is None
        assert viewer.width == 320
        assert viewer.height == 240
        assert viewer.shown
        assert len(viewer.models) == 2
        environment_lines = viewer.models[1].splitlines()
        assert environment_lines[0] == "3"
        assert environment_lines[2].split() == [
            "O", "2.0000000000", "0.0000000000", "0.0000000000"
        ]
        assert viewer.styles[1][1]["sphere"]["opacity"] == 0.5

    # _histidine_resname_from_atoms (static method)

    @pytest.mark.parametrize(
        ("resname", "atom_names", "expected"),
        [
            # delta-protonated (HD1 only)
            ("HIS", {"HD1"}, "HSD"),
            ("HIS", {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HD1"}, "HSD"),
            # epsilon-protonated (HE2 only)
            ("HIS", {"HE2"}, "HSE"),
            ("HIS", {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HE2"}, "HSE"),
            # epsilon-protonated with alternative HNE2 name
            ("HIS", {"HNE2"}, "HSE"),
            ("HIS", {"HD1", "HNE2"}, "HSP"),
            # doubly protonated (both HD1 and HE2)
            ("HIS", {"HD1", "HE2"}, "HSP"),
            ("HIS", {"N", "CA", "C", "O", "HD1", "HE2"}, "HSP"),
            # ambiguous (neither HD1 nor HE2)
            ("HIS", {"N", "CA", "C", "O"}, None),
            ("HIS", set(), None),
            # N-terminal prefixed
            ("NHIS", {"HD1"}, "NHSD"),
            ("NHIS", {"HE2"}, "NHSE"),
            ("NHIS", {"HD1", "HE2"}, "NHSP"),
            ("NHIS", {"N", "CA", "C"}, None),
            # C-terminal prefixed
            ("CHIS", {"HD1"}, "CHSD"),
            ("CHIS", {"HE2"}, "CHSE"),
            ("CHIS", {"HD1", "HE2"}, "CHSP"),
            # non-HIS residues (should not be renamed)
            ("GLU", {"HD1"}, None),
            ("ASP", {"HE2"}, None),
            ("CYS", {"HD1", "HE2"}, None),
            ("ALA", {"HD1"}, None),
            # already-specific CHARMM names (core != "HIS")
            ("HSD", {"HD1"}, None),
            ("HSE", {"HE2"}, None),
            ("HSP", {"HD1", "HE2"}, None),
            # defensive: non-string resname
            ("HIS", frozenset(["HD1"]), "HSD"),
        ],
    )
    def test_histidine_resname_from_atoms(self, resname, atom_names, expected):
        """Static method infers HSD/HSE/HSP from atom names."""
        result = EnsembleParser._histidine_resname_from_atoms(resname, atom_names)
        assert result == expected

    # _protonation_resname_map with a multi-residue PDB

    @staticmethod
    def _make_protonation_pdb(tmp_path):
        """Write a PDB covering protonation-state residue renaming."""

        records = []
        serial = 0
        residue_atom_counts = {}

        def atom(name, resname, resid, element="C"):
            nonlocal serial
            serial += 1
            atom_index = residue_atom_counts.get(resid, 0)
            residue_atom_counts[resid] = atom_index + 1
            # Use residue-separated offsets to keep generated atoms distinct.
            x = float(resid) * 20.0 + float(atom_index) * 1.2
            records.append(_make_pdb_record(serial, name, resname, "A", resid, x, 0.0, 0.0, element))

        # Residue 1: HIS with HD1 -> HSD
        atom("N", "HIS", 1, "N")
        atom("CA", "HIS", 1, "C")
        atom("HD1", "HIS", 1, "H")

        # Residue 2: HIS with HE2 -> HSE
        atom("N", "HIS", 2, "N")
        atom("CA", "HIS", 2, "C")
        atom("HE2", "HIS", 2, "H")

        # Residue 3: HIS with HNE2 (alternative name) -> HSE
        atom("N", "HIS", 3, "N")
        atom("CA", "HIS", 3, "C")
        atom("HNE2", "HIS", 3, "H")

        # Residue 4: HIS with both HD1 and HE2 -> HSP
        atom("N", "HIS", 4, "N")
        atom("HD1", "HIS", 4, "H")
        atom("HE2", "HIS", 4, "H")

        # Residue 5: HIS without HD1/HE2 -> unmapped
        atom("N", "HIS", 5, "N")
        atom("CA", "HIS", 5, "C")

        # Residue 6: GLU with HE1/HE2 -> GLH
        atom("N", "GLU", 6, "N")
        atom("HE1", "GLU", 6, "H")
        atom("HE2", "GLU", 6, "H")

        # Residue 7: ASP with HD2 -> ASH
        atom("N", "ASP", 7, "N")
        atom("HD2", "ASP", 7, "H")

        # Residue 8: CYS without HG/HG1 -> CYX
        atom("N", "CYS", 8, "N")
        atom("SG", "CYS", 8, "S")

        # Residue 9: CYS with HG -> normal CYS (unmapped)
        atom("N", "CYS", 9, "N")
        atom("HG", "CYS", 9, "H")

        records.append("END")
        pdb_path = tmp_path / "protonation.pdb"
        pdb_path.write_text("\n".join(records) + "\n")
        return pdb_path

    def test_protonation_resname_map(self, tmp_path):
        """Full _protonation_resname_map integration covering HIS/GLU/ASP/CYS."""
        import MDAnalysis as mda

        pdb_path = self._make_protonation_pdb(tmp_path)
        u = mda.Universe(str(pdb_path))
        env_atoms = u.select_atoms("all")

        ens_parser = EnsembleParser()
        prot_map = ens_parser._protonation_resname_map(env_atoms)

        assert prot_map[0] == "HSD"
        assert prot_map[1] == "HSE"
        assert prot_map[2] == "HSE"   # HNE2 → HSE
        assert prot_map[3] == "HSP"
        # Residue 4 (resindex=4): HIS without HD1/HE2 → not in map
        assert 4 not in prot_map
        # Existing rules still work
        assert prot_map[5] == "GLH"
        assert prot_map[6] == "ASH"
        assert prot_map[7] == "CYX"
        # CYS with HG stays unmapped
        assert 8 not in prot_map

        # No unexpected entries
        assert len(prot_map) == 7

    # _prefixed_resname composition with protonation-corrected names

    def test_prefixed_resname_with_protonation_names(self):
        """_prefixed_resname composes terminal prefixes with protonation names."""
        ens_parser = EnsembleParser()

        # N-terminal prefix + protonation-corrected names
        assert ens_parser._prefixed_resname("HSD", "N") == "NHSD"
        assert ens_parser._prefixed_resname("HSE", "N") == "NHSE"
        assert ens_parser._prefixed_resname("HSP", "N") == "NHSP"

        # C-terminal prefix + protonation-corrected names
        assert ens_parser._prefixed_resname("HSD", "C") == "CHSD"
        assert ens_parser._prefixed_resname("HSE", "C") == "CHSE"
        assert ens_parser._prefixed_resname("HSP", "C") == "CHSP"

        # Already-prefixed names are returned unchanged (idempotent)
        assert ens_parser._prefixed_resname("NHSD", "N") == "NHSD"
        assert ens_parser._prefixed_resname("CHSE", "C") == "CHSE"
        assert ens_parser._prefixed_resname("NHSP", "C") == "NHSP"

        # Other protonatable residues also compose correctly
        assert ens_parser._prefixed_resname("GLH", "N") == "NGLH"
        assert ens_parser._prefixed_resname("ASH", "C") == "CASH"
        assert ens_parser._prefixed_resname("CYX", "N") == "NCYX"

    # Terminal + protonation composition via PDB

    @staticmethod
    def _make_terminal_protonation_pdb(tmp_path):
        """Write a PDB covering combined terminal and protonation renaming."""

        records = []
        serial = 0
        chain_atom_counts = {}

        def atom(name, resname, chain, resid, element="C"):
            nonlocal serial
            serial += 1
            atom_index = chain_atom_counts.get(chain, 0)
            chain_atom_counts[chain] = atom_index + 1
            # Use floating-point offsets to keep generated atoms distinct by chain.
            x = float(ord(chain) - ord("A")) * 20.0 + float(atom_index) * 1.2
            records.append(_make_pdb_record(serial, name, resname, chain, resid, x, 0.0, 0.0, element))

        # Chain A: N-terminal HIS (H1,H2,H3) + HD1  and  ALA spacer
        atom("N", "HIS", "A", 1, "N")
        atom("H1", "HIS", "A", 1, "H")
        atom("H2", "HIS", "A", 1, "H")
        atom("H3", "HIS", "A", 1, "H")
        atom("CA", "HIS", "A", 1, "C")
        atom("HD1", "HIS", "A", 1, "H")
        atom("N", "ALA", "A", 2, "N")
        atom("CA", "ALA", "A", 2, "C")

        # Chain B: C-terminal HIS (OT1) + HE2  and  ALA spacer
        atom("N", "ALA", "B", 1, "N")
        atom("CA", "ALA", "B", 1, "C")
        atom("N", "HIS", "B", 2, "N")
        atom("CA", "HIS", "B", 2, "C")
        atom("C", "HIS", "B", 2, "C")
        atom("O", "HIS", "B", 2, "O")
        atom("OT1", "HIS", "B", 2, "O")
        atom("HE2", "HIS", "B", 2, "H")

        # Chain C: N-terminal HIS with both HD1+HE2  and  ALA spacer
        atom("N", "HIS", "C", 1, "N")
        atom("H1", "HIS", "C", 1, "H")
        atom("H2", "HIS", "C", 1, "H")
        atom("H3", "HIS", "C", 1, "H")
        atom("CA", "HIS", "C", 1, "C")
        atom("HD1", "HIS", "C", 1, "H")
        atom("HE2", "HIS", "C", 1, "H")
        atom("N", "ALA", "C", 2, "N")
        atom("CA", "ALA", "C", 2, "C")

        # Chain D: N-terminal HIS without HD1/HE2  and  ALA spacer
        atom("N", "HIS", "D", 1, "N")
        atom("H1", "HIS", "D", 1, "H")
        atom("H2", "HIS", "D", 1, "H")
        atom("H3", "HIS", "D", 1, "H")
        atom("CA", "HIS", "D", 1, "C")
        atom("N", "ALA", "D", 2, "N")
        atom("CA", "ALA", "D", 2, "C")

        # Chain E: N-terminal GLU with HE1/HE2  and  ALA spacer
        atom("N", "GLU", "E", 1, "N")
        atom("H1", "GLU", "E", 1, "H")
        atom("H2", "GLU", "E", 1, "H")
        atom("H3", "GLU", "E", 1, "H")
        atom("CA", "GLU", "E", 1, "C")
        atom("HE1", "GLU", "E", 1, "H")
        atom("HE2", "GLU", "E", 1, "H")
        atom("N", "ALA", "E", 2, "N")
        atom("CA", "ALA", "E", 2, "C")

        # Chain F: C-terminal ASP (OT1) + HD2  and  ALA spacer
        atom("N", "ALA", "F", 1, "N")
        atom("CA", "ALA", "F", 1, "C")
        atom("N", "ASP", "F", 2, "N")
        atom("CA", "ASP", "F", 2, "C")
        atom("C", "ASP", "F", 2, "C")
        atom("O", "ASP", "F", 2, "O")
        atom("OT1", "ASP", "F", 2, "O")
        atom("HD2", "ASP", "F", 2, "H")

        # Chain G: N-terminal CYS without HG/HG1  and  ALA spacer
        atom("N", "CYS", "G", 1, "N")
        atom("H1", "CYS", "G", 1, "H")
        atom("H2", "CYS", "G", 1, "H")
        atom("H3", "CYS", "G", 1, "H")
        atom("CA", "CYS", "G", 1, "C")
        atom("SG", "CYS", "G", 1, "S")
        atom("N", "ALA", "G", 2, "N")
        atom("CA", "ALA", "G", 2, "C")

        for name, x, y, z, element in (
            ("OH2", 0.0, 5.0, 0.0, "O"),
            ("H1", 0.7, 5.0, 0.0, "H"),
            ("H2", -0.3, 5.7, 0.0, "H"),
        ):
            serial += 1
            records.append(_make_pdb_record(
                serial, name, "TIP3", "Z", 999, x, y, z, element,
                record_name="HETATM"))

        records.append("END")
        pdb_path = tmp_path / "terminal_protonation.pdb"
        pdb_path.write_text("\n".join(records) + "\n")
        return pdb_path

    def test_terminal_and_protonation_composition(self, tmp_path):
        """Terminal prefix and protonation-state renaming compose correctly."""
        import MDAnalysis as mda

        pdb_path = self._make_terminal_protonation_pdb(tmp_path)
        u = mda.Universe(str(pdb_path))
        env_atoms = u.select_atoms("all")

        ens_parser = EnsembleParser()
        term_map = ens_parser._terminal_resname_map(u)
        prot_map = ens_parser._protonation_resname_map(env_atoms)

        # Chain A: N-terminal HIS (resindex 0) + HD1 → term_map should give NHIS
        # and prot_map should give HSD
        assert term_map[0] == "NHIS"
        assert prot_map[0] == "HSD"
        composed = ens_parser._prefixed_resname(prot_map[0], str(term_map[0])[0])
        assert composed == "NHSD"

        # Chain B: C-terminal HIS (should be last residue) + HE2
        # resindex 2 = ALA, resindex 3 = HIS (C-term via fallback OT1)
        assert term_map[3] == "CHIS"
        assert prot_map[3] == "HSE"
        composed = ens_parser._prefixed_resname(prot_map[3], str(term_map[3])[0])
        assert composed == "CHSE"

        # Chain C: N-terminal HIS (resindex 4) + both HD1/HE2 → NHSP
        assert term_map[4] == "NHIS"
        assert prot_map[4] == "HSP"
        composed = ens_parser._prefixed_resname(prot_map[4], str(term_map[4])[0])
        assert composed == "NHSP"

        # Chain D: N-terminal HIS (resindex 6) without HD1/HE2
        assert term_map[6] == "NHIS"
        assert 6 not in prot_map

        # Chain E: N-terminal GLU (resindex 8) + HE1/HE2 → NGLH
        assert term_map[8] == "NGLU"
        assert prot_map[8] == "GLH"
        composed = ens_parser._prefixed_resname(prot_map[8], str(term_map[8])[0])
        assert composed == "NGLH"

        # Chain F: C-terminal ASP (resindex 11) + HD2 → CASH
        assert term_map[11] == "CASP"
        assert prot_map[11] == "ASH"
        composed = ens_parser._prefixed_resname(prot_map[11], str(term_map[11])[0])
        assert composed == "CASH"

        # Chain G: N-terminal CYS (resindex 12) without HG → NCYX
        assert term_map[12] == "NCYS"
        assert prot_map[12] == "CYX"
        composed = ens_parser._prefixed_resname(prot_map[12], str(term_map[12])[0])
        assert composed == "NCYX"

        # The TIP3 water residue is present in the PDB but is neither terminal
        # protein nor a supported protonation-state residue.
        assert 14 not in term_map
        assert 14 not in prot_map

    def test_structures_applies_terminal_protonation_to_pe_resnames(self,
                                                                    tmp_path):
        """structures() emits composed terminal/protonation residue names."""

        pdb_path = self._make_terminal_protonation_pdb(tmp_path)
        ens_parser = EnsembleParser()
        ens_parser.ostream.mute()

        snapshots = ens_parser.structures(
            pdb_file=pdb_path,
            qm_region="resname TIP3",
            pe_cutoff=150.0,
        )

        assert len(snapshots) == 1
        assert snapshots[0]["qm_atom_names"].tolist() == ["OH2", "H1", "H2"]
        pe_resnames = np.asarray(snapshots[0]["pe_resnames"], dtype=object)
        pe_resindices = np.asarray(snapshots[0]["pe_resindices"], dtype=int)
        resnames_by_resindex = {
            int(resindex): {
                str(resname)
                for resname in pe_resnames[pe_resindices == resindex]
            }
            for resindex in np.unique(pe_resindices)
        }

        assert resnames_by_resindex == {
            0: {"NHSD"},
            1: {"CALA"},
            2: {"NALA"},
            3: {"CHSE"},
            4: {"NHSP"},
            5: {"CALA"},
            6: {"NHIS"},
            7: {"CALA"},
            8: {"NGLH"},
            9: {"CALA"},
            10: {"NALA"},
            11: {"CASH"},
            12: {"NCYX"},
            13: {"CALA"},
        }
