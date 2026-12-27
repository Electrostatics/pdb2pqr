"""Tests for ligand functionality."""

import logging
from io import StringIO
from math import isclose
from pathlib import Path

import common
import pandas as pd
import pytest
from ligand_results import (
    CHARGES_1HPX,
    FORMAL_CHARGE_RESULTS,
    PARAMETER_RESULTS,
    RING_RESULTS,
    TORSION_RESULTS,
)
from numpy.testing import assert_almost_equal

from pdb2pqr.ligand.mol2 import Mol2Molecule

_LOGGER = logging.getLogger(__name__)


ALL_LIGANDS = set(TORSION_RESULTS) | set(RING_RESULTS)
ALL_LIGANDS |= {
    "1HPX-ligand.mol2",
    "1QBS-ligand.mol2",
    "1US0-ligand.mol2",
    "adp.mol2",
    "acetate.mol2",
}
ALL_LIGANDS = sorted(ALL_LIGANDS)


def test_peoe_charges():
    """Specifically test PEOE charges."""
    ligand = Mol2Molecule()
    mol2_path = Path("tests/data/1HPX-ligand.mol2")
    with open(mol2_path) as mol2_file:
        ligand.read(mol2_file)
    # WARNING: Nathan? The old_total_charge is never used
    # old_total_charge = sum(
    #    atom.formal_charge for atom in ligand.atoms.values()
    # )
    ligand.assign_parameters()
    new_total_charge = 0
    test_charges = []
    for atom in ligand.atoms.values():
        new_total_charge += atom.charge
        test_charges.append(atom.charge)
    assert_almost_equal(test_charges, CHARGES_1HPX, verbose=True)


def amidine_charges(carbon, groups):
    """Get the charges of the N atoms and of all atoms of a small amidine.

    Each group is a N atom with its type, the type of its bond to the central
    carbon atom, and its number of H atoms.
    """
    types, bonds = [carbon], []
    if len(groups) == 2:
        types.append("H")
        bonds.append("1 2 1")
    for atom_type, bond_type, num_hydrogen in groups:
        types.append(atom_type)
        center = len(types)
        bonds.append(f"1 {center} {bond_type}")
        for _ in range(num_hydrogen):
            types.append("H")
            bonds.append(f"{center} {len(types)} 1")
    lines = ["@<TRIPOS>ATOM"]
    lines += [f"{i} X{i} {i} 0 0 {t} 1 LIG 0" for i, t in enumerate(types, 1)]
    lines.append("@<TRIPOS>BOND")
    lines += [f"{i} {bond}" for i, bond in enumerate(bonds, 1)]
    ligand = Mol2Molecule()
    ligand.read(StringIO("\n".join(lines)))
    ligand.assign_parameters()
    atoms = ligand.atoms.values()
    nitrogens = [atom.charge for atom in atoms if atom.element == "N"]
    return nitrogens, [atom.charge for atom in atoms]


@pytest.mark.parametrize(
    "carbon, size",
    [("C.cat", 3), ("C.2", 3), ("C.2", 2)],
    ids=["guanidinium", "guanidinium C.2", "formamidinium"],
)
def test_amidinium_charges(carbon, size):
    """The charges do not depend on the N atom with the double bond."""
    _, expected = amidine_charges(carbon, [("N.pl3", "ar", 2)] * size)
    assert sum(expected) == pytest.approx(1)
    for position in range(size):
        for atom_type in ["N.2", "N.pl3"]:
            groups = [("N.pl3", "1", 2)] * size
            groups[position] = (atom_type, "2", 2)
            nitrogens, charges = amidine_charges(carbon, groups)
            assert nitrogens == pytest.approx([nitrogens[0]] * size)
            assert charges == pytest.approx(expected)


@pytest.mark.parametrize("carbon, size", [("C.cat", 3), ("C.2", 2)])
def test_neutral_amidine_charge(carbon, size):
    """Neutral guanidine and formamidine have the total charge 0."""
    groups = [("N.2", "2", 1)] + [("N.pl3", "1", 2)] * (size - 1)
    _, charges = amidine_charges(carbon, groups)
    assert sum(charges) == pytest.approx(0)


@pytest.mark.parametrize("input_mol2", ALL_LIGANDS)
def test_assign_parameters(input_mol2):
    """Tests to break basic ligand functionality."""
    ligand = Mol2Molecule()
    mol2_path = Path("tests/data") / input_mol2
    with open(mol2_path) as mol2_file:
        ligand.read(mol2_file)
    old_total_charge = sum(
        atom.formal_charge for atom in ligand.atoms.values()
    )
    ligand.assign_parameters()
    new_total_charge = 0
    test_results = []
    for atom in ligand.atoms.values():
        test_row = {
            "name": atom.name,
            "type": atom.type,
            "charge": atom.charge,
            "radius": atom.radius,
        }
        test_results.append(test_row)
        new_total_charge += atom.charge
    _LOGGER.debug(f"Test results: {test_results}")
    test_results = pd.DataFrame(test_results)
    test_results = test_results.set_index("name")
    # _LOGGER.debug(f"Test results:\n{test_results.to_string()}")
    _LOGGER.info(
        f"Total charge: {old_total_charge:5.2f} -> {new_total_charge:5.2f}"
    )
    expected_results = pd.DataFrame(PARAMETER_RESULTS[input_mol2])
    expected_results = expected_results.set_index("name")
    assert_almost_equal(
        test_results["charge"].to_numpy(),
        expected_results["charge"].to_numpy(),
    )
    assert_almost_equal(
        test_results["radius"].to_numpy(),
        expected_results["radius"].to_numpy(),
        verbose=True,
    )


@pytest.mark.parametrize("input_mol2", ALL_LIGANDS)
def test_formal_charge(input_mol2):
    """Testing formal charge calculation."""
    ligand = Mol2Molecule()
    mol2_path = Path("tests/data") / input_mol2
    with open(mol2_path) as mol2_file:
        ligand.read(mol2_file)
    expected_results = FORMAL_CHARGE_RESULTS[input_mol2]
    errors = []
    for iatom, atom in enumerate(ligand.atoms.values()):
        try:
            expected_charge = expected_results[iatom]
        except IndexError as e:
            err = f"Missing result for {atom.name}, {atom.type}, "
            err += f"{atom.formal_charge}"
            raise IndexError(err) from e
        if not isclose(atom.formal_charge, expected_charge):
            err = (
                f"Atom {atom.name} {atom.type} with bond order "
                f"{atom.bond_order}: expected {expected_charge}, "
                f"got {atom.formal_charge}"
            )
            errors.append(err)
    if errors:
        err = "Errors in test values:\n"
        err += "\n".join(errors)
        raise ValueError(err)


def test_atoms_without_charge_column():
    """The charge column of a MOL2 atom record is optional."""
    text = Path("tests/data/acetate.mol2").read_text()
    head, rest = text.split("@<TRIPOS>ATOM\n")
    atoms, bonds = rest.split("@<TRIPOS>BOND\n")
    atoms = "".join(
        " ".join(line.split()[:8]) + "\n" for line in atoms.splitlines()
    )
    ligand = Mol2Molecule()
    ligand.read(
        StringIO(f"{head}@<TRIPOS>ATOM\n{atoms}@<TRIPOS>BOND\n{bonds}")
    )
    ligand.assign_parameters()
    expected = [row["charge"] for row in PARAMETER_RESULTS["acetate.mol2"]]
    assert_almost_equal([a.charge for a in ligand.atoms.values()], expected)


@pytest.mark.parametrize("input_mol2", TORSION_RESULTS)
def test_torsions(input_mol2):
    """Test assignment of torsion angles."""
    ligand = Mol2Molecule()
    mol2_path = Path("tests/data") / input_mol2
    with open(mol2_path) as mol2_file:
        ligand.read(mol2_file)
    test = set()
    # Only test heavy-atom torsions
    for torsion in ligand.torsions:
        has_hydrogen = any(atom.startswith("H") for atom in torsion)
        if not has_hydrogen:
            test.add(torsion)
    try:
        expected = TORSION_RESULTS[input_mol2]
        diff = test ^ expected
        if len(diff) > 0:
            err = (
                f"Torsion test failed for {input_mol2}:\n"
                f"Got: {sorted(test)}\n"
                f"Expected: {sorted(expected)}\n"
                f"Difference: {sorted(diff)}"
            )
            raise ValueError(err)
    except KeyError as e:
        err = f"No results for {input_mol2}: {sorted(ligand.torsions)}"
        raise KeyError(err) from e


@pytest.mark.parametrize(
    "old, new",
    [
        ("BOND", "UNITY_ATOM_ATTR\n1 1\ncharge -1\n@<TRIPOS>BOND"),
        ("SUBSTRUCTURE", "SET"),
        ("SUBSTRUCTURE", "CRYSIN"),
    ],
)
def test_other_sections(old, new):
    """Sections between the atoms and bonds or after the bonds are skipped."""
    text = Path("tests/data/acetate.mol2").read_text()
    ligand = Mol2Molecule()
    ligand.read(StringIO(text.replace(f"@<TRIPOS>{old}", f"@<TRIPOS>{new}")))
    assert (len(ligand.atoms), len(ligand.bonds)) == (7, 6)


@pytest.mark.parametrize("section", ["", "SUBSTRUCTURE", "SET"])
def test_second_molecule(section):
    """A second molecule is an error and is not dropped silently."""
    text = Path("tests/data/acetate.mol2").read_text()
    text = text[text.index("@<TRIPOS>MOLECULE") :]
    first = text[: text.index("@<TRIPOS>SUBSTRUCTURE")]
    if section:
        first += f"@<TRIPOS>{section}\n"
    with pytest.raises(ValueError, match="more than one molecule"):
        Mol2Molecule().read(StringIO(first + text))


@pytest.mark.parametrize(
    "section", ["", "@<TRIPOS>UNITY_ATOM_ATTR\n1 1\ncharge -1\n"]
)
def test_missing_bonds(section):
    """Missing bonds are an error unless the file declares zero bonds."""
    text = Path("tests/data/acetate.mol2").read_text()
    text = text[: text.index("@<TRIPOS>BOND")] + section
    with pytest.raises(ValueError, match="declares 6 bonds"):
        Mol2Molecule().read(StringIO(text))
    ligand = Mol2Molecule()
    ligand.read(StringIO(text.replace("7    6    1", "7    0    1")))
    assert (len(ligand.atoms), len(ligand.bonds)) == (7, 0)


@pytest.mark.parametrize("section", ["", "@<TRIPOS>SET\n"])
def test_number_of_bonds(section):
    """The number of bonds must match a number in the header."""
    text = Path("tests/data/acetate.mol2").read_text()
    atoms, _, bonds = text.partition("@<TRIPOS>BOND\n")
    first_bond = f"{bonds.splitlines()[0]}\n"
    partial = f"{atoms}@<TRIPOS>BOND\n{first_bond}{section}"
    with pytest.raises(ValueError, match="declares 6 bonds but has 1"):
        Mol2Molecule().read(StringIO(partial))
    with pytest.raises(ValueError, match="declares 5 bonds but has 6"):
        Mol2Molecule().read(
            StringIO(text.replace("7    6    1", "7    5    1"))
        )
    # The number is optional in the format.
    ligand = Mol2Molecule()
    ligand.read(StringIO(partial.replace("7    6    1", "7")))
    assert (len(ligand.atoms), len(ligand.bonds)) == (7, 1)


@pytest.mark.parametrize("input_mol2", ALL_LIGANDS)
def test_rings(input_mol2):
    """Test assignment of torsion angles."""
    ligand = Mol2Molecule()
    mol2_path = Path("tests/data") / input_mol2
    with open(mol2_path) as mol2_file:
        ligand.read(mol2_file)
    test = ligand.rings
    try:
        benchmark = RING_RESULTS[input_mol2]
    except KeyError as e:
        err = f"Missing expected results for {input_mol2}: {test}"
        raise KeyError(err) from e
    diff = test ^ benchmark
    if len(diff) > 0:
        err = (
            f"Ring test failed for {input_mol2}:\n"
            f"Got: {sorted(test)}\n"
            f"Expected: {sorted(benchmark)}\n"
            f"Difference: {sorted(diff)}"
        )
        raise ValueError(err)
    for atom_name in ligand.atoms:
        atom = ligand.atoms[atom_name]
        if atom.num_rings > 0:
            str_ = f"{atom.num_rings} rings: {atom}"
            _LOGGER.debug(str_)


def test_rings_linearly_fused():
    """Find the seven six-membered rings of heptacene."""
    columns = 15  # carbon atoms in each of the two parallel chains
    lines = ["@<TRIPOS>ATOM"]
    for row in range(2):
        for col in range(columns):
            num = row * columns + col + 1
            lines.append(f"{num} C{num} {col} {row} 0 C.ar 1 LIG 0")
    bonds = [(i, i + 1) for i in range(1, 2 * columns) if i != columns]
    bonds += [(i, i + columns) for i in range(1, columns + 1, 2)]
    lines.append("@<TRIPOS>BOND")
    lines += [f"{n} {a} {b} ar" for n, (a, b) in enumerate(bonds, 1)]
    ligand = Mol2Molecule()
    ligand.read(StringIO("\n".join(lines)))
    assert [len(ring) for ring in ligand.rings] == [6] * 7


@pytest.mark.parametrize(
    "ring, expected",
    [
        ("O CH CH CH CH", 0),  # furan
        ("S CH CH CH CH", 0),  # thiophene
        ("O CH N CH CH", 0),  # oxazole
        ("O CH CH CO CH CH", 0),  # 4-pyranone
        ("O CH CH CH CH CH", 1),  # pyrylium
        ("S CH CH CH CH CH", 1),  # thiopyrylium
        ("S CH S CH CH", 0.5),  # 1,3-dithiolylium with the total charge +1
    ],
)
def test_formal_charge_heteroaromatic(ring, expected):
    """Formal charges of O and S in rings with aromatic bonds."""
    ring = ring.split()
    names = {"C": "C.ar", "N": "N.ar", "O": "O.2", "S": "S.2", "H": "H"}
    types = [names[atom[0]] for atom in ring]
    bonds = [f"{i} {i % len(ring) + 1} ar" for i in range(1, len(ring) + 1)]
    for i, atom in enumerate(ring, 1):
        for substituent in atom[1:]:
            types.append(names[substituent])
            bonds.append(f"{i} {len(types)} {1 if substituent == 'H' else 2}")
    lines = ["@<TRIPOS>ATOM"]
    lines += [f"{i} X{i} {i} 0 0 {t} 1 LIG 0" for i, t in enumerate(types, 1)]
    lines.append("@<TRIPOS>BOND")
    lines += [f"{i} {bond}" for i, bond in enumerate(bonds, 1)]
    ligand = Mol2Molecule()
    ligand.read(StringIO("\n".join(lines)))
    atoms = list(ligand.atoms.values())
    ring_charges = [atom.formal_charge for atom in atoms[: len(ring)]]
    assert ring_charges == [
        expected if atom in ["O", "S"] else 0 for atom in ring
    ]


@pytest.mark.parametrize("input_pdb", ["1HPX"], ids=str)
def test_ligand_biomolecule(input_pdb, tmp_path):
    """PROPKA non-regression tests on biomolecules without ligands."""
    input_pdb = Path(input_pdb)
    ligand = Path("tests/data") / f"{input_pdb.stem}-ligand.mol2"
    args = f"--log-level=INFO --ff=AMBER --drop-water --ligand={ligand}"
    output_pqr = Path(input_pdb).stem + ".pqr"
    _LOGGER.debug(f"Running test in {tmp_path}")
    common.run_pdb2pqr_for_tests(
        args=args,
        input_pdb=input_pdb,
        output_pqr=output_pqr,
        tmp_path=tmp_path,
    )
