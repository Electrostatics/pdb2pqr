"""Tests of I/O functions."""

import logging
from argparse import Namespace
from difflib import Differ
from io import StringIO
from pathlib import Path

import pytest

from pdb2pqr import main, pdb
from pdb2pqr.io import read_dx, read_pqr, read_qcd, write_cube
from pdb2pqr.structures import Atom

_LOGGER = logging.getLogger(__name__)
DATA_DIR = Path("tests/data")
PQR_LIST = list(DATA_DIR.glob("**/*.pqr"))


def _make_atom(serial=1, chain_id="A", res_seq=1, x=0.0):
    atom = Atom(type_="ATOM")
    atom.serial = serial
    atom.name = "N"
    atom.res_name = "GLY"
    atom.chain_id = chain_id
    atom.res_seq = res_seq
    atom.ins_code = ""
    atom.x = x
    atom.y = atom.z = 0.0
    atom.occupancy = 1.0
    atom.temp_factor = 0.0
    atom.seg_id = ""
    atom.element = "N"
    atom.charge = ""
    return atom


@pytest.mark.parametrize(
    "atoms, reason",
    [
        ([_make_atom(chain_id="AA")], "chain"),
        ([_make_atom(res_seq=10000)], "residue"),
        ([_make_atom(res_seq=-1000)], "residue"),
        ([_make_atom()] * 100000, "count"),
        ([_make_atom(x=10000.0)], "coordinate"),
        ([_make_atom(x=-1000.0)], "coordinate"),
        ([_make_atom(x=float("inf"))], "coordinate"),
    ],
)
def test_print_pdb_rejects_unrepresentable_atoms(tmp_path, atoms, reason):
    """PDB output fails before creating a file when fields would overflow."""
    output = tmp_path / "output.pdb"
    args = Namespace(pdb_output=output, keep_chain=True)

    with pytest.raises(RuntimeError, match=reason):
        main.print_pdb(
            args=args,
            atomlist=atoms,
            header_lines="",
            missing_lines=[],
            is_cif=False,
        )

    assert not output.exists()


@pytest.mark.parametrize(
    ("name", "res_name"),
    [
        ("N", "GLU"),
        ("CA", "GLU"),
        ("OE1", "GLU"),
        ("N", "GLUP"),
        ("CG", "GLUP"),
        ("OE1", "GLUP"),
        ("1CB", "DISU"),
        ("H5''", "5TER"),
    ],
)
def test_pqr_output_keeps_standard_columns_for_four_character_residues(
    name, res_name
):
    """Four-character residue names stay in columns 18-21 when chain is omitted."""
    atom = _make_atom(serial=855, chain_id="P", res_seq=54, x=12.441)
    atom.name = name
    atom.res_name = res_name
    atom.y = 4.942
    atom.z = -21.757
    atom.ffcharge = -0.55
    atom.radius = 1.7

    line = atom.get_pqr_string()

    assert len(line) == 69
    assert line[0:6] == "ATOM  "
    assert line[6:11] == "  855"
    assert line[11] == " "
    expected_name = (
        name.ljust(4)[:4] if len(name) == 4 else " " + name.ljust(3)[:3]
    )
    assert line[12:16] == expected_name
    assert line[16] == " "
    assert line[17:21] == res_name.ljust(4)[:4]
    assert line[21] == " "
    assert line[22:26] == "  54"
    assert line[26:30] == "    "
    assert line[30:38] == "  12.441"
    assert line[38:46] == "   4.942"
    assert line[46:54] == " -21.757"
    assert line[54:62] == " -0.5500"
    assert line[62:69] == " 1.7000"


@pytest.mark.parametrize(
    ("name", "res_name"),
    [
        ("N", "GLUP"),
        ("CG", "GLUP"),
        ("OE1", "GLUP"),
        ("1CB", "DISU"),
        ("H5''", "5TER"),
    ],
)
def test_pqr_output_round_trips_chain_after_four_character_residue(
    name, res_name
):
    """A chain ID stays a separate token after a four-character residue name."""
    atom = _make_atom(serial=855, chain_id="P", res_seq=54, x=12.441)
    atom.name = name
    atom.res_name = res_name
    atom.y = 4.942
    atom.z = -21.757
    atom.ffcharge = -0.55
    atom.radius = 1.7

    line = atom.get_pqr_string(chainflag=True)

    assert len(line) == 69
    expected_name = (
        name.ljust(4)[:4] if len(name) == 4 else " " + name.ljust(3)[:3]
    )
    assert line[12:16] == expected_name
    assert line[16] == " "
    assert line[17:21] == res_name.ljust(4)[:4]
    assert line[21] == " "
    assert line[22] == "P"
    assert line[23:27] == "  54"
    assert line[27:30] == "   "
    assert line[30:38] == "  12.441"
    assert line[54:62] == " -0.5500"
    assert line[62:69] == " 1.7000"
    assert line.split()[2:6] == [name, res_name, "P", "54"]

    parsed = Atom.from_pqr_line(line)
    assert parsed.name == name
    assert parsed.res_name == res_name
    assert parsed.chain_id == "P"
    assert parsed.res_seq == 54
    assert parsed.x == pytest.approx(12.441)
    assert parsed.y == pytest.approx(4.942)
    assert parsed.z == pytest.approx(-21.757)
    assert parsed.charge == pytest.approx(-0.55)
    assert parsed.radius == pytest.approx(1.7)


def test_print_pdb_writes_representable_atoms(tmp_path):
    """Representable atoms continue to use fixed-column PDB output."""
    output = tmp_path / "output.pdb"
    args = Namespace(pdb_output=output, keep_chain=True)

    main.print_pdb(
        args=args,
        atomlist=[_make_atom(x=9999.999), _make_atom(x=-999.999)],
        header_lines="",
        missing_lines=[],
        is_cif=False,
    )

    assert output.read_text().startswith("ATOM      1  N   GLY A   1")


def test_print_pdb_renumbers_input_serials(tmp_path):
    """Large input serials are safe because output atoms are reserialized."""
    output = tmp_path / "output.pdb"
    args = Namespace(pdb_output=output, keep_chain=True)

    main.print_pdb(
        args=args,
        atomlist=[_make_atom(serial=100000)],
        header_lines="",
        missing_lines=[],
        is_cif=False,
    )

    assert output.read_text().startswith("ATOM      1")


@pytest.mark.parametrize("input_pqr", PQR_LIST, ids=str)
def test_read_pqr(input_pqr):
    """Test that :func:`read_pqr` doesn't raise an error.

    Doesn't test functionality since that is implicit in several other tests
    that parse generated PQR output.

    :param input_pqr:  path to PQR file to test
    :type input_pqr:  str
    """
    with open(input_pqr) as pqr_file:
        read_pqr(pqr_file)


def test_read_qcd():
    """Test that :func:`read_pqr` doesn't raise an error.

    Doesn't test functionality.
    """
    qcd_path = DATA_DIR / "dummy.qcd"
    with open(qcd_path) as qcd_file:
        read_qcd(qcd_file)


def test_dx2cube(tmp_path):
    """Test conversion of OpenDX files to Cube files."""
    pqr_path = DATA_DIR / "dx2cube.pqr"
    dx_path = DATA_DIR / "dx2cube.dx"
    cube_gen = tmp_path / "test.cube"
    cube_test = DATA_DIR / "dx2cube.cube"
    _LOGGER.info(f"Reading PQR from {pqr_path}...")
    with open(pqr_path) as pqr_file:
        atom_list = read_pqr(pqr_file)
    _LOGGER.info(f"Reading DX from {dx_path}...")
    with open(dx_path) as dx_file:
        dx_dict = read_dx(dx_file)
    _LOGGER.info(f"Writing Cube to {cube_gen}...")
    with open(cube_gen, "w") as cube_file:
        write_cube(cube_file, dx_dict, atom_list)
    _LOGGER.info(f"Reading this cube from {cube_gen}...")
    this_lines = [line.strip() for line in open(cube_gen)]
    _LOGGER.info(f"Reading test cube from {cube_test}...")
    test_lines = [line.strip() for line in open(cube_test)]
    differ = Differ()
    differences = [
        line
        for line in differ.compare(this_lines, test_lines)
        if line[0] != " "
    ]

    if differences:
        for diff in differences:
            _LOGGER.error(f"Found difference:  {diff}")
        raise ValueError
    _LOGGER.info("No differences found in output")


@pytest.mark.parametrize(
    "line, seq_num",
    [
        ("HET    AP5  A 215      64", 215),
        ("HET    HEM  A1154      43", 1154),
        (
            "SEQADV 1ABC GLY A 1001  UNP  P69441    ALA   999 ENGINEERED MUTATION",
            1001,
        ),
        (
            "SEQADV 1ABC MET A -100  UNP  P69441              EXPRESSION TAG",
            -100,
        ),
    ],
)
def test_read_pdb_sequence_number_columns(line, seq_num):
    records, errors = pdb.read_pdb(StringIO(line + "\n"))
    assert errors == []
    assert records[0].seq_num == seq_num


@pytest.mark.parametrize("blank", ["\n", "   \n", "\r\n"])
@pytest.mark.parametrize("position", [0, 1, 2])
def test_read_pdb_skips_blank_lines(blank, position):
    lines = [
        "ATOM      1  N   GLY A   1      11.104   6.134  -6.504\n",
        "ATOM      2  CA  GLY A   1      11.639   6.071  -5.147\n",
        "END\n",
    ]
    lines.insert(position, blank)
    records, errors = pdb.read_pdb(StringIO("".join(lines)))
    assert errors == []
    assert [type(record) for record in records] == [
        pdb.ATOM,
        pdb.ATOM,
        pdb.END,
    ]


def test_read_pdb_obslte_last_replacement_id():
    line = "OBSLTE     31-JAN-94 1ABC      " + " ".join(
        f"2AB{i}" for i in range(1, 9)
    )
    records, errors = pdb.read_pdb(StringIO(line + "\n"))
    assert errors == []
    assert records[0].replace_id_codes == [f"2AB{i}" for i in range(1, 9)]


@pytest.mark.parametrize(
    "text, remark",
    [
        ("RESOLUTION.    2.50 ANGSTROMS.", {"resolution": 2.5}),
        ("RESOLUTION.    1.75 ANGSTROMS.", {"resolution": 1.75}),
        ("RESOLUTION.   12.35 ANGSTROMS.", {"resolution": 12.35}),
        (
            "RESOLUTION. NOT APPLICABLE.",
            {"comment": "RESOLUTION. NOT APPLICABLE."},
        ),
    ],
)
def test_read_pdb_remark_2_resolution(text, remark):
    records, errors = pdb.read_pdb(StringIO(f"REMARK   2 {text}\n"))
    assert errors == []
    assert records[0].remark_dict == remark


@pytest.mark.parametrize(
    "line, asterisk, text",
    [
        ("FORMUL   7  HOH   *58(H2 O)", "*", "58(H2 O)"),
        (
            "FORMUL   3  NAP    2(C21 H28 N7 O17 P3)",
            "",
            "2(C21 H28 N7 O17 P3)",
        ),
    ],
)
def test_read_pdb_formul_asterisk(line, asterisk, text):
    records, errors = pdb.read_pdb(StringIO(line + "\n"))
    assert errors == []
    assert records[0].asterisk == asterisk
    assert records[0].text == text
