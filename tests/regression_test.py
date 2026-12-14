"""Regression tests for PDB2PQR behavior."""

import logging

import common
import pytest

from pdb2pqr.structures import Atom

_LOGGER = logging.getLogger(__name__)

#: The pH-2 PEOEPB configuration that exposes the acid protonation states.
PEOEPB_PH2_ARGS = (
    "--log-level=INFO --whitespace --drop-water --ff=PEOEPB "
    "--ffout=PEOEPB --with-ph=2 --titration-state-method=propka"
)

#: Each acid proton and the carboxylate oxygen it is bonded to, mapped to
#: the protonated and the bare oxygen of that carboxylate group.
ACID_OXYGENS = {
    "HD1": ("OD1", "OD2"),
    "HD2": ("OD2", "OD1"),
    "HE1": ("OE1", "OE2"),
    "HE2": ("OE2", "OE1"),
}


def _read_charges(pqr_path):
    """Return atom charges grouped by (residue name, residue number).

    :param pqr_path:  path to the PQR file to read
    :type pqr_path:  Path
    :return:  (residue charges, total charge)
    :rtype:  (dict, float)
    """
    residues = {}
    total = 0.0
    with pqr_path.open(encoding="utf-8") as pqr_file:
        for line in pqr_file:
            atom = Atom.from_pqr_line(line)
            if atom is None:
                continue
            total += atom.charge
            residues.setdefault((atom.res_name, atom.res_seq), {})[
                atom.name
            ] = atom.charge
    return residues, total


#: Acid residue names whose carboxylate protonation is site dependent.
ACID_RESIDUES = {"ASH", "CASH", "NASH", "GLH", "CGLH", "NGLH"}


def _check_acid_charges(res_name, charges):
    """Check the acid charges of one residue, return its proton name.

    The oxygen that carries the proton must carry the more negative charge.

    :param res_name:  residue name
    :type res_name:  str
    :param charges:  atom charges of the residue
    :type charges:  dict
    :return:  name of the acid proton, or None if this is not an acid
    :rtype:  str
    """
    if res_name not in ACID_RESIDUES:
        return None
    for proton, (protonated, bare) in ACID_OXYGENS.items():
        if proton in charges:
            assert charges[protonated] == pytest.approx(-0.556, abs=2e-3)
            assert charges[bare] == pytest.approx(-0.300, abs=2e-3)
            assert charges[protonated] < charges[bare]
            return proton
    return None


def _write_fragment(source, destination, low, high):
    """Write a PDB containing only residues ``low`` through ``high``.

    :param source:  source PDB file
    :type source:  Path
    :param destination:  destination PDB file
    :type destination:  Path
    :param low:  first residue number to keep
    :type low:  int
    :param high:  last residue number to keep
    :type high:  int
    """
    lines = []
    with source.open(encoding="utf-8") as source_file:
        for line in source_file:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if low <= int(line[22:26]) <= high:
                lines.append(line.rstrip("\n"))
    lines.append("END")
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.mark.parametrize(
    "args, input_pdb, output_pqr, expected_pqr",
    [
        pytest.param(
            "--log-level=INFO --ff=AMBER",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_ff=AMBER.pqr",
            id="1AFS basic local",
        ),
        pytest.param(
            "--log-level=INFO --ff=AMBER",
            "1AFS",
            "output.pqr",
            common.DATA_DIR / "1AFS_ff=AMBER.pqr",
            id="1AFS basic remote",
        ),
    ],
)
def test_basic(args, input_pdb, output_pqr, expected_pqr, tmp_path):
    """Basic code to run 1AFS."""
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=input_pdb,
        output_pqr=output_pqr,
        expected_pqr=expected_pqr,
        tmp_path=tmp_path,
    )


@pytest.mark.parametrize(
    "args, input_pdb, output_pqr, expected_pqr",
    [
        pytest.param(
            "--log-level=INFO --whitespace --ff=AMBER",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=AMBER.pqr",
            id="1AFS whitespace AMBER",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --ff=CHARMM",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=CHARMM.pqr",
            id="1AFS whitespace CHARMM",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --ff=PARSE",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=PARSE.pqr",
            id="1AFS whitespace PARSE",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --ff=PEOEPB",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=PEOEPB.pqr",
            id="1AFS whitespace PEOEPB",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --ff=SWANSON",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=SWANSON.pqr",
            id="1AFS whitespace SWANSON",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --ff=TYL06",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_whitespace_ff=TYL06.pqr",
            id="1AFS whitespace TYL06",
        ),
    ],
)
def test_forcefields(args, input_pdb, output_pqr, expected_pqr, tmp_path):
    """Basic code to run 1AFS with --whitespace for different forcefields."""
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=input_pdb,
        output_pqr=output_pqr,
        expected_pqr=expected_pqr,
        tmp_path=tmp_path,
    )


@pytest.mark.parametrize(
    "args, input_pdb, output_pqr, expected_pqr",
    [
        pytest.param(
            "--log-level=INFO --whitespace --clean",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_clean_whitespace.pqr",
            id="1AFS whitespace clean",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --assign-only --ff=AMBER",
            common.DATA_DIR / "1A1P.pdb",
            "output.pqr",
            common.DATA_DIR / "1A1P_assign-only_whitespace_ff=AMBER.pqr",
            id="1A1P assign-only whitespace AMBER",
        ),
        pytest.param(
            "--log-level=INFO --whitespace --nodebump --noopt --ff=AMBER",
            common.DATA_DIR / "1A1P.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_nodebump_noopt_whitespace_ff=AMBER.pqr",
            id="1A1P nodebump noopt whitespace AMBER",
        ),
        pytest.param(
            "--ff=AMBER --keep-chain --whitespace",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_chain_whitespace_ff=AMBER.pqr",
            id="1AFS chain whitespace AMBER",
        ),
        pytest.param(
            "--ff=PARSE --neutraln --neutralc --whitespace",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_neutralc_neutraln_whitespace_ff=PARSE.pqr",
            id="1AFS neutralc neutraln PARSE",
        ),
        pytest.param(
            "--ff=AMBER --drop-water",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_drop-water_ff=AMBER.pqr",
            id="1AFS drop-water AMBER",
        ),
        pytest.param(
            f"--userff={common.DATA_DIR / 'custom-ff.dat'} "
            f"--usernames={common.DATA_DIR / 'custom.names'} --whitespace",
            common.DATA_DIR / "1AFS.pdb",
            "output.pqr",
            common.DATA_DIR / "1AFS_userff_usernames_whitespace.pqr",
            id="1AFS userff usernames whitespace",
        ),
    ],
)
def test_other_options(args, input_pdb, output_pqr, expected_pqr, tmp_path):
    """Basic code to run 1AFS with --whitespace."""
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=input_pdb,
        output_pqr=output_pqr,
        expected_pqr=expected_pqr,
        tmp_path=tmp_path,
    )


# @pytest.mark.parametrize(
#   "args, input_pdb, output_pqr, expected_pqr",
#   pytest.param(
#   "--ff=AMBER --apbs-input --whitespace --include-header",
#   common.DATA_DIR/"1AFS.pdb",
#   "output.pqr",
#   common.DATA_DIR/'1AFS_apbs-input_include-header_whitespace_ff=AMBER.pqr',
#     id="1AFS apbs-input include-header whitespace AMBER"
#   ),
_LOGGER.error(
    "Need to reinstate the --apbs-input test with a temporary directory "
    "as path"
)


def test_peoepb_pka_states_have_integral_charges(tmp_path):
    """PROPKA-protonated acids keep integral charges with PEOEPB (#381).

    At pH 2 the hydrogen optimizer protonates glutamates on OE2, so PEOEPB
    must parameterize the HE2 site or the whole run aborts with a
    non-integer total charge.  The oxygen charges must also follow the
    proton: the protonated oxygen carries the more negative charge.
    """
    output_pqr = tmp_path / "1AJJ_pH2_PEOEPB.pqr"
    common.run_pdb2pqr_for_tests(
        args=PEOEPB_PH2_ARGS,
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )

    residues, total = _read_charges(output_pqr)
    assert total == pytest.approx(round(total), abs=1e-6)
    for key, charges in residues.items():
        residue_charge = sum(charges.values())
        assert residue_charge == pytest.approx(
            round(residue_charge), abs=1e-6
        ), key

    # GLH 9 is protonated on OE2, away from the reference parameterization's
    # OE1 site, so its oxygen charges must be swapped.
    glh9 = residues[("GLH", 9)]
    assert glh9["HE2"] == pytest.approx(0.470)
    assert glh9["OE2"] == pytest.approx(-0.556)
    assert glh9["OE1"] == pytest.approx(-0.301)
    assert glh9["OE2"] < glh9["OE1"]

    protons = [
        proton
        for key, charges in residues.items()
        for proton in [_check_acid_charges(key[0], charges)]
        if proton is not None
    ]
    assert "HE2" in protons
    assert "HD2" in protons


@pytest.mark.parametrize(
    "low, high, res_name, res_seq, proton, protonated, bare",
    [
        pytest.param(
            9, 40, "GLH", 9, "HE2", "OE2", "OE1", id="N-terminal GLU"
        ),
        pytest.param(
            25, 40, "ASH", 25, "HD2", "OD2", "OD1", id="N-terminal ASP"
        ),
    ],
)
def test_peoepb_terminal_acid_charges(
    tmp_path, low, high, res_name, res_seq, proton, protonated, bare
):
    """Terminal acid residues keep integral charges with PEOEPB (#381).

    The N-terminal variants of ASH and GLH select the same protonation sites
    as the internal residues, so their charges must follow the proton too.
    """
    fragment = tmp_path / "fragment.pdb"
    _write_fragment(common.DATA_DIR / "1AJJ.pdb", fragment, low, high)
    output_pqr = tmp_path / "fragment.pqr"
    common.run_pdb2pqr_for_tests(
        args=PEOEPB_PH2_ARGS,
        input_pdb=fragment,
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )

    residues, total = _read_charges(output_pqr)
    assert total == pytest.approx(round(total), abs=1e-6)
    charges = residues[(res_name, res_seq)]
    assert charges[proton] == pytest.approx(0.470)
    assert charges[protonated] == pytest.approx(-0.556)
    assert charges[bare] == pytest.approx(-0.300, abs=2e-3)
    assert charges[protonated] < charges[bare]
    residue_charge = sum(charges.values())
    assert residue_charge == pytest.approx(round(residue_charge), abs=1e-6)


def test_peoepb_userff_keeps_custom_parameters(tmp_path):
    """A --userff override is not remapped by the built-in PEOEPB fix.

    The protonation-site mapping only applies to the bundled PEOEPB
    parameters; custom parameter files must keep their own atom names,
    charges and radii.
    """
    output_pqr = tmp_path / "1AJJ_userff.pqr"
    common.run_pdb2pqr_for_tests(
        args=(
            "--log-level=INFO --whitespace --drop-water --ff=PEOEPB "
            "--userff=pdb2pqr/dat/AMBER.DAT "
            "--usernames=pdb2pqr/dat/AMBER.names --with-ph=2 "
            "--titration-state-method=propka"
        ),
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )

    total = 0.0
    residue = {}
    with output_pqr.open(encoding="utf-8") as pqr_file:
        for line in pqr_file:
            atom = Atom.from_pqr_line(line)
            if atom is None:
                continue
            total += atom.charge
            if atom.res_seq == 9:
                residue[atom.name] = (atom.charge, atom.radius)

    assert total == pytest.approx(4.0, abs=1e-6)
    # AMBER's GLH parameters, looked up directly (no PEOEPB site mapping).
    he2_charge, he2_radius = residue["HE2"]
    assert he2_charge == pytest.approx(0.4641)
    assert he2_radius == pytest.approx(0.0)
    oe1_charge, oe1_radius = residue["OE1"]
    assert oe1_charge == pytest.approx(-0.5838)
    assert oe1_radius == pytest.approx(1.6612)
    oe2_charge, oe2_radius = residue["OE2"]
    assert oe2_charge == pytest.approx(-0.6511)
    assert oe2_radius == pytest.approx(1.7210)
