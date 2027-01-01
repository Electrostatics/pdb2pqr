"""Tests for PROPKA functionality."""

from pathlib import Path

import common
import pytest

from pdb2pqr import io


@pytest.mark.parametrize(
    "input_pdb", ["1K1I", "1AFS", "1FAS", "5DV8", "5D8V"], ids=str
)
def test_propka_apo(input_pdb, tmp_path):
    """PROPKA non-regression tests on biomolecules without ligands."""
    args = (
        "--log-level=INFO --ff=AMBER --drop-water "
        "--titration-state-method=propka"
    )
    output_pqr = Path(input_pdb).stem + ".pqr"
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=input_pdb,
        output_pqr=output_pqr,
        tmp_path=tmp_path,
    )


@pytest.mark.parametrize(
    "input_pdb", ["1K1I", "1AFS", "1FAS", "5DV8", "5D8V"], ids=str
)
def test_propka_pka(input_pdb):
    """PROPKA non-regression tests for pKa values on biomolecules without ligands."""
    output_csv = Path("tests/data") / f"{input_pdb}_pka.csv"
    common.run_propka_for_tests(
        input_pdb=input_pdb, compare_file=output_csv, pH=7.4
    )


@pytest.mark.parametrize(
    "ph, n_charge, c_charge", [(1, 1, 0), (7, 1, -1), (13, 0, -1)]
)
def test_propka_termini_parse(ph, n_charge, c_charge, tmp_path):
    """PARSE termini are neutralized according to their PROPKA pKa values."""
    output_pqr = tmp_path / "1BX8.pqr"
    common.run_pdb2pqr_for_tests(
        args=(
            "--ff=PARSE --drop-water --titration-state-method=propka "
            f"--with-ph={ph}"
        ),
        input_pdb=common.DATA_DIR / "1BX8.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )
    with output_pqr.open() as pqr_file:
        atoms = io.read_pqr(pqr_file)
    charges = [
        sum(atom.charge for atom in atoms if atom.res_seq == res_seq)
        for res_seq in (atoms[0].res_seq, atoms[-1].res_seq)
    ]
    assert charges == pytest.approx([n_charge, c_charge])


def test_propka_c_terminal_pro(tmp_path, caplog):
    """A C-terminal PRO without a neutral form stays charged with a warning."""
    input_pdb = tmp_path / "cut.pdb"
    lines = (
        (common.DATA_DIR / "1BX8.pdb").read_text().splitlines(keepends=True)
    )
    input_pdb.write_text(
        "".join(
            line
            for line in lines
            if line.startswith("ATOM") and int(line[22:26]) <= 47
        )
    )
    output_pqr = tmp_path / "cut.pqr"
    common.run_pdb2pqr_for_tests(
        args="--ff=PARSE --titration-state-method=propka --with-ph=1",
        input_pdb=input_pdb,
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )
    with output_pqr.open() as pqr_file:
        atoms = io.read_pqr(pqr_file)
    pro = [atom for atom in atoms if atom.res_seq == 47]
    assert pro[0].res_name == "PRO"
    assert sum(atom.charge for atom in pro) == pytest.approx(-1)
    assert (
        "PROPKA predicted a neutral C-terminus for PRO 47 A, "
        "but PDB2PQR kept it charged"
    ) in caplog.text


@pytest.mark.parametrize(
    "ph, terminus",
    [(1, "C-terminus for ALA 53"), (13, "N-terminus for THR 5")],
)
def test_propka_termini_charmm(ph, terminus, tmp_path, caplog):
    """CHARMM termini stay charged, and a warning names the predicted state."""
    output_pqr = tmp_path / "1BX8.pqr"
    common.run_pdb2pqr_for_tests(
        args=(
            "--ff=CHARMM --drop-water --titration-state-method=propka "
            f"--with-ph={ph}"
        ),
        input_pdb=common.DATA_DIR / "1BX8.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )
    with output_pqr.open() as pqr_file:
        atoms = io.read_pqr(pqr_file)
    charges = [
        sum(atom.charge for atom in atoms if atom.res_seq == res_seq)
        for res_seq in (atoms[0].res_seq, atoms[-1].res_seq)
    ]
    assert charges == pytest.approx([1, -1])
    assert (
        f"PROPKA predicted a neutral {terminus} A, but PDB2PQR kept it charged"
    ) in caplog.text


@pytest.mark.parametrize("ph", [3, 8.5])
def test_propka_termini_userff(ph, tmp_path):
    """A user force field without neutral termini keeps charged termini."""
    output_pqr = tmp_path / "1BX8.pqr"
    dat_dir = Path(io.__file__).parent / "dat"
    common.run_pdb2pqr_for_tests(
        args=(
            f"--userff={dat_dir / 'AMBER.DAT'} "
            f"--usernames={dat_dir / 'AMBER.names'} "
            f"--drop-water --titration-state-method=propka --with-ph={ph}"
        ),
        input_pdb=common.DATA_DIR / "1BX8.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )
    with output_pqr.open() as pqr_file:
        atoms = io.read_pqr(pqr_file)
    ends = (atoms[0].res_seq, atoms[-1].res_seq)
    charges = [
        sum(atom.charge for atom in atoms if atom.res_seq == res_seq)
        for res_seq in ends
    ]
    assert ends == (5, 53)
    assert charges == pytest.approx([1, -1])


@pytest.mark.parametrize(
    "ff, res_name, position, charge",
    [
        ("AMBER", "CYS", "N", 1),
        ("AMBER", "CYS", "C", -1),
        ("AMBER", "CYS", "internal", -1),
        ("AMBER", "LYS", "N", 2),
        ("AMBER", "LYS", "C", 0),
        ("AMBER", "LYS", "internal", 0),
        ("SWANSON", "CYS", "N", 1),
        ("SWANSON", "CYS", "C", -1),
        ("SWANSON", "LYS", "N", 2),
        ("TYL06", "CYS", "N", 1),
        ("TYL06", "CYS", "C", -1),
        ("TYL06", "LYS", "N", 2),
        ("PEOEPB", "CYS", "N", 1),
        ("PEOEPB", "CYS", "C", -1),
        ("PEOEPB", "CYS", "internal", 0),
        ("PEOEPB", "LYS", "N", 2),
        ("PEOEPB", "LYS", "C", 0),
        ("PEOEPB", "LYS", "internal", 1),
        ("PARSE", "CYS", "internal", -1),
        ("PARSE", "LYS", "internal", 0),
    ],
)
def test_propka_deprotonated_cys_lys(
    ff, res_name, position, charge, tmp_path, caplog
):
    """CYS and LYS are never dropped for lack of deprotonated parameters.

    If the force field has no deprotonated form for the residue at this
    position in the chain, then the residue keeps its standard state, and a
    warning distinguishes that state from the one PROPKA predicted.
    """
    res_seq = {"CYS": 98, "LYS": 84}[res_name]
    first = res_seq if position == "N" else res_seq - 3
    last = res_seq if position == "C" else res_seq + 3
    input_pdb = tmp_path / "cut.pdb"
    lines = (
        (common.DATA_DIR / "1AFS.pdb").read_text().splitlines(keepends=True)
    )
    input_pdb.write_text(
        "".join(
            line
            for line in lines
            if line.startswith("ATOM")
            and line[21] == "A"
            and first <= int(line[22:26]) <= last
        )
    )
    output_pqr = tmp_path / "cut.pqr"
    common.run_pdb2pqr_for_tests(
        args=f"--ff={ff} --titration-state-method=propka --with-ph=12",
        input_pdb=input_pdb,
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )
    with output_pqr.open() as pqr_file:
        atoms = io.read_pqr(pqr_file)
    residue = [atom for atom in atoms if atom.res_seq == res_seq]
    assert {"N", "CA", "C", "O", "CB"} <= {atom.name for atom in residue}
    assert sum(atom.charge for atom in residue) == pytest.approx(
        charge, abs=2e-3
    )
    predicted, kept = {
        "CYS": ("negative", "neutral"),
        "LYS": ("neutral", "charged"),
    }[res_name]
    warning = (
        f"PROPKA predicted a {predicted} side chain for {res_name} "
        f"{res_seq} A, but PDB2PQR kept the side chain {kept}"
    )
    fallback = ff == "PEOEPB" or position != "internal"
    assert (warning in caplog.text) == fallback
