"""Tests for biomolecule behavior."""

import logging
from pathlib import Path

import pytest

from pdb2pqr import aa, biomolecule, main

DATA_DIR = Path(__file__).resolve().parent / "data"


def _extra_hydrogen_pdb(tmp_path):
    """Return a copy of ``1A1P.pdb`` with a protonated-ASP hydrogen added.

    ``1A1P`` is an NMR-style input that already carries its hydrogens and is
    complete, so the preparation path never enters ``repair_heavy``.  Adding
    ``HD2`` to ``ASP A 6`` reproduces #300 exactly: the deprotonated residue
    name with a hydrogen of its protonated variant.  ``ASP``'s topology has no
    ``HD2``, so the atom arrives without a reference object or bonds.
    """
    lines = (DATA_DIR / "1A1P.pdb").read_text(encoding="utf-8").splitlines()
    out = []
    added = False
    for line in lines:
        out.append(line)
        if added or not line.startswith("ATOM"):
            continue
        if line[17:20].strip() != "ASP" or line[12:16].strip() != "OD2":
            continue
        # Reuse the OD2 record's columns so the field layout stays valid.
        hd2 = list(line)
        hd2[6:11] = list(f"{9999:5d}")
        hd2[12:16] = list(" HD2")
        x = float(line[30:38]) + 0.96
        y = float(line[38:46])
        z = float(line[46:54])
        hd2[30:38] = list(f"{x:8.3f}")
        hd2[38:46] = list(f"{y:8.3f}")
        hd2[46:54] = list(f"{z:8.3f}")
        hd2[76:78] = list(" H")
        out.append("".join(hd2))
        added = True
    assert added, "1A1P.pdb no longer contains an ASP OD2 atom"
    path = tmp_path / "1A1P_hd2.pdb"
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return path


def test_preparation_drops_input_hydrogens_missing_from_topology(
    tmp_path, caplog
):
    """An input hydrogen absent from the residue topology is dropped (#300)."""
    pdb_path = _extra_hydrogen_pdb(tmp_path)
    pqr_path = tmp_path / "out.pqr"
    with caplog.at_level(logging.WARNING, logger="pdb2pqr.biomolecule"):
        main.run_pdb2pqr(["--ff=PARSE", pdb_path, pqr_path])
    assert "not part of the residue topology" in caplog.text
    assert ":HD2" in caplog.text
    lines = pqr_path.read_text(encoding="utf-8").splitlines()
    stray = [
        line
        for line in lines
        if line[12:16].strip() == "HD2" and line[17:20].strip() == "ASP"
    ]
    assert not stray
    assert any(line[17:20].strip() == "ASP" for line in lines)


def test_bondless_input_atom_still_raises_gap(tmp_path):
    """Control: the gap check keeps firing for atoms outside the topology."""
    pdblist, _ = biomolecule.io.get_molecule(
        str(_extra_hydrogen_pdb(tmp_path))
    )
    definition = biomolecule.io.get_definitions()
    mol = biomolecule.Biomolecule(pdblist, definition)
    mol.set_termini()
    mol.update_bonds()
    with pytest.raises(ValueError, match="Found gap in biomolecule structure"):
        mol.set_reference_distance()


def _make_asp(ins_code):
    residue = object.__new__(aa.ASP)
    residue.name = "ASP"
    residue.res_seq = 100
    residue.ins_code = ins_code
    residue.chain_id = "A"
    residue.is_n_term = False
    residue.is_c_term = False
    return residue


def test_set_reference_distance_matches_shortest_path():
    """Intra-residue bonds are symmetric and CA BFS matches shortest_path."""
    defn = biomolecule.io.get_definitions()
    for res in defn.map.values():
        if "CA" in res.map:
            for name, atom in res.map.items():
                for bond in atom.bonds:
                    if bond in res.map:
                        assert name in res.map[bond].bonds

    pdb_path = biomolecule.io.Path(__file__).resolve().parent / "data/1AFS.pdb"
    pdblist, _ = biomolecule.io.get_molecule(pdb_path)
    mol = biomolecule.Biomolecule(pdblist, defn)
    mol.set_termini()
    mol.update_bonds()
    mol.add_hydrogens()
    mol.set_reference_distance()
    for residue in mol.residues:
        if not isinstance(residue, aa.Amino):
            continue
        caatom = residue.get_atom("CA")
        map_ = {atom: atom.bonds for atom in residue.atoms}
        for atom in residue.atoms:
            for nbr in atom.bonds:
                assert atom in nbr.bonds
            if atom.is_backbone or (residue.is_c_term and atom.name == "HO"):
                continue
            if residue.is_n_term and atom.name in ("H3", "H2"):
                continue
            path = biomolecule.util.shortest_path(map_, atom, caatom)
            assert path is not None
            assert atom.refdistance == len(path) - 1

    target_atom = next(
        atom
        for residue in mol.residues
        if isinstance(residue, aa.Amino)
        for atom in residue.atoms
        if not atom.is_backbone
        and not (residue.is_c_term and atom.name == "HO")
        and not (residue.is_n_term and atom.name in ("H3", "H2"))
    )
    for nbr in list(target_atom.bonds):
        nbr.bonds.remove(target_atom)
    target_atom.bonds.clear()
    with pytest.raises(ValueError, match="Found gap in biomolecule structure"):
        mol.set_reference_distance()


def test_apply_pka_values_distinguishes_insertion_codes():
    """Residues differing only by insertion code receive distinct pKas."""
    plain = _make_asp("")
    inserted = _make_asp("A")
    molecule = object.__new__(biomolecule.Biomolecule)
    molecule.residues = [plain, inserted]
    applied = []
    molecule.apply_patch = lambda patchname, residue: applied.append(
        (patchname, residue.ins_code)
    )
    pka_values = {
        biomolecule.pka_key("ASP", 100, "A", ""): 6.0,
        biomolecule.pka_key("ASP", 100, "A", "A"): 8.0,
    }

    molecule.apply_pka_values("parse", 7.0, pka_values)

    assert applied == [("ASH", "A")]
    assert pka_values == {}


def test_pka_key_preserves_legacy_format_without_insertion_code():
    """Blank and CIF-null insertion codes keep the historical key format."""
    expected = "ASP 100 A"
    assert biomolecule.pka_key("ASP", 100, "A") == expected
    assert biomolecule.pka_key("ASP", 100, "A", " ") == expected
    assert biomolecule.pka_key("ASP", 100, "A", ".") == expected
    assert biomolecule.pka_key("ASP", 100, "A", "?") == expected
