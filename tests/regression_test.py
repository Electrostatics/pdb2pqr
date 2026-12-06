"""Regression tests for PDB2PQR behavior."""

import logging

import common
import pytest

from pdb2pqr.structures import Atom

_LOGGER = logging.getLogger(__name__)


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
    non-integer total charge.
    """
    output_pqr = tmp_path / "1AJJ_pH2_PEOEPB.pqr"
    common.run_pdb2pqr_for_tests(
        args=(
            "--log-level=INFO --whitespace --drop-water --ff=PEOEPB "
            "--ffout=PEOEPB --with-ph=2 --titration-state-method=propka"
        ),
        input_pdb=common.DATA_DIR / "1AJJ.pdb",
        output_pqr=output_pqr.name,
        tmp_path=tmp_path,
    )

    residues = {}
    total = 0.0
    with output_pqr.open(encoding="utf-8") as pqr_file:
        for line in pqr_file:
            atom = Atom.from_pqr_line(line)
            if atom is None:
                continue
            total += atom.charge
            residues.setdefault((atom.res_name, atom.res_seq), {})[
                atom.name
            ] = atom.charge

    assert total == pytest.approx(round(total), abs=1e-6)
    for key, charges in residues.items():
        residue_charge = sum(charges.values())
        assert residue_charge == pytest.approx(
            round(residue_charge), abs=1e-6
        ), key
    assert residues[("GLH", 9)]["HE2"] == pytest.approx(0.470)
