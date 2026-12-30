"""Tests for CHARMM parameter assignment."""

import math

import common
import pytest

from pdb2pqr import io, pdb
from pdb2pqr.forcefield import Forcefield
from pdb2pqr.structures import Atom


class _Residue:
    """Minimal residue stub for CHARMM parameter lookup tests."""

    def __init__(self, name, atomnames):
        self.name = name
        self.type = 1
        self.is_n_term = 0
        self.is_c_term = 0
        self.map = dict.fromkeys(atomnames)

    def get_atom(self, atomname):
        return None


@pytest.mark.parametrize("ffout", [False, True], ids=["ff", "ffout"])
def test_rna_2prime_hydrogens(ffout, tmp_path):
    """The O2' and C2' hydrogens of RNA get their own CHARMM charges (#496).

    CHARMM names the O2' hydrogen H2' and the C2' hydrogen H2'', the
    opposite of the NA.xml names, so the charges were swapped.
    """
    args = "--ff=CHARMM --whitespace" + (" --ffout=CHARMM" if ffout else "")
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=common.DATA_DIR / "1AQO_3nt_noH.pdb",
        output_pqr="rna.pqr",
        tmp_path=tmp_path,
    )
    atoms = {}
    with open(tmp_path / "rna.pqr", encoding="utf-8") as pqr_file:
        for line in pqr_file:
            if line.startswith("ATOM"):
                fields = line.split()
                coords = tuple(map(float, fields[-5:-2]))
                atoms[(fields[-6], fields[2])] = (coords, float(fields[-2]))
    hydrogens = [
        (resid, name) for resid, name in atoms if name in ("H2'", "H2''")
    ]
    assert len(hydrogens) == 6
    for resid, name in hydrogens:
        coords, charge = atoms[(resid, name)]
        to_o2 = math.dist(coords, atoms[(resid, "O2'")][0])
        to_c2 = math.dist(coords, atoms[(resid, "C2'")][0])
        expected = 0.43 if to_o2 < to_c2 else 0.09
        assert charge == pytest.approx(expected), (resid, name)


@pytest.mark.parametrize("ff", ["CHARMM", "AMBER"])
@pytest.mark.parametrize("whitespace", [False, True], ids=["default", "ws"])
def test_charmm_protonated_and_disulfide_residue_names(
    ff, whitespace, tmp_path
):
    """Protonated ASP/GLU and disulfide CYS keep consistent CHARMM names.

    Regression test for #425 (and #358): with --ffout=CHARMM, atoms within
    one protonated GLU, protonated ASP, or disulfide-bonded CYS must share
    a single residue name and use whitespace-delimited CB/SG CYS names.
    """
    ws_flag = " --whitespace" if whitespace else ""
    args = (
        f"--ff={ff} --ffout=CHARMM --titration-state-method=propka "
        f"--with-ph=2 --drop-water{ws_flag}"
    )
    output_name = f"1ajj_{ff}_{whitespace}.pqr"
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr=output_name,
        tmp_path=tmp_path,
    )
    residues = {}
    with (tmp_path / output_name).open(encoding="utf-8") as pqr_file:
        for line in pqr_file:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            fields = line.split()
            assert len(fields) == 10, line
            atom = Atom.from_pqr_line(line)
            assert atom is not None
            residues.setdefault(atom.res_seq, []).append(atom)

    for res_seq in (5, 12, 17, 24, 30, 39):
        atoms = residues[res_seq]
        assert {atom.res_name for atom in atoms} == {"CYS"}, res_seq
        by_name = {atom.name: atom for atom in atoms}
        assert "CB" in by_name
        assert "SG" in by_name
        assert "1CB" not in by_name
        assert "1SG" not in by_name
        if ff == "CHARMM":
            assert by_name["CB"].charge == pytest.approx(-0.10)
            assert by_name["CB"].radius == pytest.approx(2.175)
            assert by_name["SG"].charge == pytest.approx(-0.08)
            assert by_name["SG"].radius == pytest.approx(1.975)
            assert sum(atom.charge for atom in atoms) == pytest.approx(
                0.0, abs=1e-6
            )

    protonated_glu = [
        res_seq
        for res_seq, atoms in residues.items()
        if any(atom.name == "OE1" for atom in atoms)
        and any(atom.name in ("HE1", "HE2") for atom in atoms)
    ]
    assert {9, 16, 36, 37} <= set(protonated_glu)
    for res_seq in protonated_glu:
        atoms = residues[res_seq]
        assert {atom.res_name for atom in atoms} == {"GLUP"}, res_seq
        if ff == "CHARMM":
            assert sum(atom.charge for atom in atoms) == pytest.approx(
                0.0, abs=1e-6
            )

    protonated_asp = [
        res_seq
        for res_seq, atoms in residues.items()
        if any(atom.name == "OD1" for atom in atoms)
        and any(atom.name in ("HD1", "HD2") for atom in atoms)
    ]
    assert {25, 29, 32} <= set(protonated_asp)
    for res_seq in protonated_asp:
        atoms = residues[res_seq]
        assert {atom.res_name for atom in atoms} == {"ASPP"}, res_seq
        if ff == "CHARMM":
            assert sum(atom.charge for atom in atoms) == pytest.approx(
                0.0, abs=1e-6
            )

    assert {atom.res_name for atom in residues[35]} == {"ASP"}


def test_charmm_forcefield_maps_whole_residues():
    """CHARMM residue maps keep consistent names and disulfide parameters."""
    charmm = Forcefield("CHARMM", io.get_definitions(), None)
    charmm.name = "charmm"

    ash = charmm.get_residue("ASH")
    assert {atom.resname for atom in ash.atoms.values()} == {"ASPP"}
    assert charmm.get_names("ASH", "HB3") == ("ASPP", "HB1")
    assert charmm.get_names("ASH", "H") == ("ASPP", "HN")

    glh = charmm.get_residue("GLH")
    assert {atom.resname for atom in glh.atoms.values()} == {"GLUP"}
    assert charmm.get_names("GLH", "HG3") == ("GLUP", "HG1")
    assert charmm.get_names("GLH", "HB3") == ("GLUP", "HB1")
    assert charmm.get_names("GLH", "H") == ("GLUP", "HN")

    for resname in ("CYX", "NCYX", "CCYX"):
        assert charmm.get_names(resname, "CB") == ("CYS", "CB")
        assert charmm.get_names(resname, "SG") == ("CYS", "SG")
        cyx = charmm.get_residue(resname)
        assert "DISU" not in {atom.resname for atom in cyx.atoms.values()}
        assert charmm.get_params(resname, "CB") == pytest.approx(
            (-0.10, 2.175)
        )
        assert charmm.get_params(resname, "SG") == pytest.approx(
            (-0.08, 1.975)
        )

    assert charmm.get_params("CYS", "CB") == pytest.approx((-0.11, 2.175))
    assert charmm.get_params("CYS", "SG") == pytest.approx((-0.23, 2.000))

    disulfide_cys = _Residue("CYS", ["N", "CA", "CB", "SG", "C", "O"])
    assert charmm.get_params1(disulfide_cys, "CB") == pytest.approx(
        (-0.10, 2.175)
    )
    assert charmm.get_params1(disulfide_cys, "SG") == pytest.approx(
        (-0.08, 1.975)
    )

    protonated_glu = _Residue("GLH", ["N", "CA", "CB", "CG", "CD", "HE2"])
    assert charmm.get_params1(protonated_glu, "CA") == pytest.approx(
        (0.07, 2.275)
    )

    protonated_asp = _Residue("ASH", ["N", "CA", "CB", "CG", "HD2"])
    assert charmm.get_params1(protonated_asp, "CA") == pytest.approx(
        (0.07, 2.275)
    )


def test_charmm_parameters_do_not_depend_on_names(tmp_path):
    """A names file without CYX, ASH, and GLH leaves the parameters alone."""
    names = tmp_path / "minimal.names"
    names.write_text("<charmm></charmm>", encoding="utf-8")
    definition = io.get_definitions()
    bundled = Forcefield("charmm", definition, None)
    custom = Forcefield("charmm", definition, None, usernames=str(names))
    disulfide = _Residue("CYS", ["N", "CA", "CB", "SG", "C", "O"])
    assert custom.get_params1(disulfide, "CB") == pytest.approx((-0.10, 2.175))
    assert custom.get_params1(disulfide, "SG") == pytest.approx((-0.08, 1.975))
    for name, atomnames in (
        ("CYS", ["N", "CA", "CB", "SG", "C", "O"]),
        ("ASP", ["N", "CA", "CB", "CG", "OD1", "OD2", "HD2", "C", "O"]),
        ("GLU", ["N", "CA", "CB", "CG", "CD", "OE1", "OE2", "HE2", "C", "O"]),
    ):
        residue = _Residue(name, atomnames)
        for atomname in atomnames:
            params = custom.get_params1(residue, atomname)
            assert None not in params, (name, atomname)
            assert params == bundled.get_params1(residue, atomname)


def test_charmm_names_in_pdb_output(tmp_path):
    """Names with four characters do not fit into a PDB file."""
    pdb_path = tmp_path / "converted.pdb"
    common.run_pdb2pqr_for_tests(
        args=(
            "--ff=CHARMM --ffout=CHARMM --titration-state-method=propka "
            f"--with-ph=2 --pdb-output={pdb_path}"
        ),
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr="1ajj.pqr",
        tmp_path=tmp_path,
    )
    with pdb_path.open(encoding="utf-8") as pdb_file:
        records, errors = pdb.read_pdb(pdb_file)
    assert not errors
    names = {}
    for record in records:
        if isinstance(record, (pdb.ATOM, pdb.HETATM)):
            assert record.alt_loc == "", record
            names.setdefault(record.res_seq, set()).add(record.res_name)
    assert all(len(res_names) == 1 for res_names in names.values()), names
    # GLUP, ASPP, the C-terminal CTER, and the water TP3M in the PQR file
    assert [names[res_seq] for res_seq in (9, 16, 36, 37)] == [{"GLU"}] * 4
    assert [names[res_seq] for res_seq in (25, 29, 32)] == [{"ASP"}] * 3
    assert (names[40], names[42]) == ({"ALA"}, {"HOH"})


def test_charmm_userff_and_usernames_preserve_disulfide_parameters(tmp_path):
    """Passing CHARMM.DAT and CHARMM.names via --userff/--usernames works."""
    output_name = "1ajj_userff.pqr"
    common.run_pdb2pqr_for_tests(
        args=(
            "--userff=pdb2pqr/dat/CHARMM.DAT "
            "--usernames=pdb2pqr/dat/CHARMM.names --drop-water"
        ),
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr=output_name,
        tmp_path=tmp_path,
    )
    residues = {}
    with (tmp_path / output_name).open(encoding="utf-8") as pqr_file:
        for line in pqr_file:
            atom = Atom.from_pqr_line(line)
            if atom is not None:
                residues.setdefault(atom.res_seq, []).append(atom)

    total = sum(atom.charge for atoms in residues.values() for atom in atoms)
    assert total == pytest.approx(round(total), abs=1e-6)
    for res_seq in (5, 12, 17, 24, 30, 39):
        atoms = residues[res_seq]
        by_name = {atom.name: atom for atom in atoms}
        assert by_name["CB"].charge == pytest.approx(-0.10)
        assert by_name["CB"].radius == pytest.approx(2.175)
        assert by_name["SG"].charge == pytest.approx(-0.08)
        assert by_name["SG"].radius == pytest.approx(1.975)
        assert sum(atom.charge for atom in atoms) == pytest.approx(
            0.0, abs=1e-6
        )


def test_charmm_custom_usernames_not_overwritten(tmp_path):
    """Custom --usernames CYX mappings remain intact without --userff."""
    custom_names = tmp_path / "custom_charmm.names"
    custom_names.write_text(
        """<?xml version='1.0'?>
<charmm>
    <residue>
        <name>CYX</name>
        <useresname>CYS</useresname>
    </residue>
    <residue>
        <name>CYX</name>
        <useresname>DISU</useresname>
        <atom>
            <name>CB</name>
            <useatomname>1CB</useatomname>
        </atom>
        <atom>
            <name>SG</name>
            <useatomname>1SG</useatomname>
        </atom>
    </residue>
    <residue>
        <name>N(...)$</name>
        <useresname>$group</useresname>
    </residue>
    <residue>
        <name>C(...)$</name>
        <useresname>$group</useresname>
    </residue>
</charmm>
""",
        encoding="utf-8",
    )
    charmm = Forcefield(
        "CHARMM", io.get_definitions(), None, usernames=str(custom_names)
    )
    for resname in ("CYX", "NCYX", "CCYX"):
        assert charmm.get_names(resname, "CB") == ("DISU", "1CB")
        assert charmm.get_names(resname, "SG") == ("DISU", "1SG")
