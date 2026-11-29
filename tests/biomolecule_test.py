"""Tests for biomolecule behavior."""

import logging

import pytest

from pdb2pqr import aa, biomolecule, main
from pdb2pqr import utilities as util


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


def test_add_hydrogens_inverted_ca_chirality_propka(tmp_path, caplog):
    """Inverted CA chirality (issue #466) places HA opposite CB, not on it."""
    glu_pdb = tmp_path / "glu-a60.pdb"
    out_pqr = tmp_path / "out.pqr"
    glu_pdb.write_text(
        "ATOM      1  N   GLU A  60       4.888  27.949  13.123  1.00  0.00           N\n"
        "ATOM      2  CA  GLU A  60       5.310  28.908  12.096  1.00  0.00           C\n"
        "ATOM      3  C   GLU A  60       5.883  30.290  12.511  1.00  0.00           C\n"
        "ATOM      4  O   GLU A  60       7.074  30.325  12.608  1.00  0.00           O\n"
        "ATOM      5  CB  GLU A  60       5.530  28.361  10.657  1.00  0.00           C\n"
        "ATOM      6  CG  GLU A  60       6.954  27.827  10.334  1.00  0.00           C\n"
        "ATOM      7  CD  GLU A  60       7.065  26.533   9.471  1.00  0.00           C\n"
        "ATOM      8  OE1 GLU A  60       8.215  25.977   9.392  1.00  0.00           O\n"
        "ATOM      9  OE2 GLU A  60       6.072  26.036   8.862  1.00  0.00           O\n"
        "ATOM     10  HA  GLU A  60       4.460  29.347  11.936  1.00  0.00           H\n"
        "TER\n"
        "END\n"
    )
    parser = main.build_main_parser()
    args = parser.parse_args(
        [
            "--with-ph",
            "5.0",
            "--titration-state-method",
            "propka",
            str(glu_pdb),
            str(out_pqr),
        ]
    )
    with caplog.at_level(logging.WARNING):
        main.main_driver(args)

    coords = {}
    for line in out_pqr.read_text().splitlines():
        if line.startswith("ATOM"):
            parts = line.split()
            coords[parts[2]] = [float(x) for x in parts[5:8]]

    ha_ca = util.distance(coords["HA"], coords["CA"])
    ha_cb = util.distance(coords["HA"], coords["CB"])
    assert 0.95 < ha_ca < 1.15
    assert ha_cb > 1.8
    assert "Unable to debump" not in caplog.text


def test_add_hydrogens_d_amino_acid_places_ha_opposite_cb(tmp_path):
    """A mirrored (D-chirality) residue places HA opposite CB at tetrahedral geometry."""
    defn = biomolecule.io.get_definitions()
    glu_ref = defn.map["GLU"]
    heavy_names = ("N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2")
    lines = []
    for serial, name in enumerate(heavy_names, start=1):
        x, y, z = glu_ref.map[name].coords
        lines.append(
            f"ATOM  {serial:5d}  {name:<3s} GLU A   1    "
            f"{x:8.3f}{y:8.3f}{-z:8.3f}  1.00  0.00           {name[0]}\n"
        )
    lines.extend(["TER\n", "END\n"])
    d_glu_pdb = tmp_path / "d-glu.pdb"
    d_glu_pdb.write_text("".join(lines))

    pdblist, _ = biomolecule.io.get_molecule(d_glu_pdb)
    mol = biomolecule.Biomolecule(pdblist, defn)
    mol.set_termini()
    mol.update_bonds()
    mol.add_hydrogens()
    res = mol.residues[0]
    ha_ca = util.distance(res.get_atom("HA").coords, res.get_atom("CA").coords)
    ha_cb = util.distance(res.get_atom("HA").coords, res.get_atom("CB").coords)
    assert 0.95 < ha_ca < 1.15
    assert ha_cb > 1.8
