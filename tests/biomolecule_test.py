"""Tests for biomolecule behavior."""

import logging
from pathlib import Path

import pytest

from pdb2pqr import aa, biomolecule, cells, debump, main
from pdb2pqr import utilities as util
from pdb2pqr.config import CELL_SIZE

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


def _atom_line(serial, name, resname, res_seq, x, y, z, charge=""):
    """Format one fixed-width ATOM record for a generated fixture."""
    return (
        f"ATOM  {serial:5d} {f' {name:<3s}'[:4]} {resname:>3s} A{res_seq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{0.00:6.2f}          "
        f"{name[0]:>2s}{charge:>2s}\n"
    )


def _biomolecule_from(path):
    """Load a biomolecule from a PDB path using the shipped definitions."""
    pdblist, _ = biomolecule.io.get_molecule(str(path))
    return biomolecule.Biomolecule(pdblist, biomolecule.io.get_definitions())


def _generated_biomolecule(tmp_path, residues, filename="input.pdb"):
    """Build a biomolecule from a minimal PDB written at test time.

    ``residues`` is a list of ``(resname, res_seq, [(name, x, y, z), ...])``.
    """
    lines = []
    serial = 1
    for resname, res_seq, atoms in residues:
        for atomname, x, y, z in atoms:
            lines.append(
                _atom_line(serial, atomname, resname, res_seq, x, y, z)
            )
            serial += 1
    path = tmp_path / filename
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return _biomolecule_from(path)


def _translated(atoms, dx, dy, dz):
    """Return ``atoms`` shifted by ``(dx, dy, dz)``."""
    return [(name, x + dx, y + dy, z + dz) for name, x, y, z in atoms]


NTERM_HT1_COORDS = (0.930, -0.800, 0.000)

#: Backbone atoms in a local frame, so residues can be laid out along a chain.
BACKBONE_LOCAL = [
    ("N", 0.000, 0.000, 0.000),
    ("CA", 1.458, 0.000, 0.000),
    ("C", 2.009, 1.420, 0.000),
    ("O", 1.251, 2.380, 0.000),
    ("CB", 1.988, -0.780, 1.200),
]


def test_cleanup_keeps_nterm_alias_after_termini_patch(tmp_path, caplog):
    """A terminal ``HT1`` renamed to ``H`` by ``NTERM`` survives cleanup.

    This guards the ordering requirement: the removal step has to run after
    :meth:`Biomolecule.set_termini`, otherwise the alias is still unknown and
    is dropped before the patch can claim it.
    """
    ala = _translated(BACKBONE_LOCAL, 0.0, 0.0, 0.0) + [
        ("HT1", *NTERM_HT1_COORDS)
    ]
    ala2 = _translated(BACKBONE_LOCAL, 3.350, 2.000, 0.0)
    mol = _generated_biomolecule(tmp_path, [("ALA", 1, ala), ("ALA", 2, ala2)])
    mol.set_termini()
    mol.update_bonds()
    residue = next(r for r in mol.residues if r.res_seq == 1)
    assert residue.is_n_term
    hydrogen = residue.get_atom("H")
    assert hydrogen is not None
    assert hydrogen.has_reference
    assert hydrogen.reference is not None
    assert hydrogen.reference.name == "H"
    assert not residue.has_atom("HT1")
    assert hydrogen.coords == pytest.approx(NTERM_HT1_COORDS)
    with caplog.at_level(logging.WARNING, logger="pdb2pqr.biomolecule"):
        removed = mol.remove_unknown_hydrogens()
    assert removed == []
    assert "not part of the residue topology" not in caplog.text
    # The preserved atom must keep the N bond the patch gave it, or debumping
    # would still report a gap for an atom the input legitimately contains.
    assert residue.get_atom("N") in hydrogen.bonds
    mol.set_reference_distance()


def _variant_sidechain(resname, hname):
    """Sidechain atoms for the protonated variant, in the local frame."""
    if resname in ("ASH", "ASP"):
        return [
            ("CG", 3.400, -0.800, 1.200),
            ("OD1", 4.100, -1.800, 1.200),
            ("OD2", 4.100, 0.300, 1.200),
            (hname, 4.900, 0.300, 1.200),
        ]
    return [
        ("CG", 3.400, -0.800, 1.200),
        ("CD", 4.000, -2.100, 1.200),
        ("OE1", 3.300, -3.100, 1.200),
        ("OE2", 5.300, -2.300, 1.200),
        (hname, 6.100, -2.300, 1.200),
    ]


VARIANT_CASES = [
    ("ASH", "HD2", True),
    ("GLH", "HE2", True),
    ("ASP", "HD2", False),
    ("GLU", "HE2", False),
]


@pytest.mark.parametrize("resname, hname, keep", VARIANT_CASES)
def test_cleanup_respects_protonation_variant(
    tmp_path, caplog, resname, hname, keep
):
    """``ASP``/``HD2`` is stray, ``ASH``/``HD2`` is legitimate and survives."""
    ala = _translated(BACKBONE_LOCAL, 0.0, 0.0, 0.0)
    variant = _translated(
        BACKBONE_LOCAL + _variant_sidechain(resname, hname), 3.350, 2.000, 0.0
    )
    cterm = _translated(BACKBONE_LOCAL, 6.700, 4.000, 0.0)
    mol = _generated_biomolecule(
        tmp_path,
        [("ALA", 1, ala), (resname, 2, variant), ("ALA", 3, cterm)],
    )
    mol.set_termini()
    mol.update_bonds()
    residue = next(r for r in mol.residues if r.res_seq == 2)
    hydrogen = residue.get_atom(hname)
    assert hydrogen is not None
    coords = hydrogen.coords
    if keep:
        assert hydrogen.has_reference
    with caplog.at_level(logging.WARNING, logger="pdb2pqr.biomolecule"):
        removed = mol.remove_unknown_hydrogens()
    label = f"{resname} A 2:{hname}"
    if keep:
        assert removed == []
        assert residue.get_atom(hname) is not None
        assert residue.get_atom(hname).reference is not None
        assert residue.get_atom(hname).coords == pytest.approx(coords)
        assert label not in caplog.text
        # The bond to the parent oxygen must survive, so debumping can move it.
        mol.set_reference_distance()
    else:
        assert removed == [label]
        assert not residue.has_atom(hname)
        assert label in caplog.text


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


@pytest.mark.parametrize("resname", ["GLU", "THR"])
def test_add_hydrogens_l_residue_preserves_hydrogen_coordinates(
    tmp_path, monkeypatch, resname
):
    """Matching-handedness L-amino-acid templates retain existing H coords."""
    defn = biomolecule.io.get_definitions()
    ref = defn.map[resname]
    heavy_atoms = [
        (name, *atom.coords)
        for name, atom in ref.map.items()
        if not name.startswith("H")
    ]

    mol_with_fix = _generated_biomolecule(
        tmp_path, [(resname, 1, heavy_atoms)], filename=f"l-{resname}.pdb"
    )
    mol_with_fix.set_termini()
    mol_with_fix.update_bonds()
    mol_with_fix.add_hydrogens()

    mol_baseline = _generated_biomolecule(
        tmp_path,
        [(resname, 1, heavy_atoms)],
        filename=f"l-{resname}-baseline.pdb",
    )
    mol_baseline.set_termini()
    mol_baseline.update_bonds()
    monkeypatch.setattr(
        biomolecule,
        "_resolve_inverted_tetrahedral_hydrogen",
        lambda _residue, _atomname, coords: coords,
    )
    mol_baseline.add_hydrogens()

    res_with_fix = mol_with_fix.residues[0]
    res_baseline = mol_baseline.residues[0]
    h_names = [a.name for a in res_with_fix.atoms if a.is_hydrogen]
    assert h_names == [a.name for a in res_baseline.atoms if a.is_hydrogen]
    assert "HA" in h_names
    for name in h_names:
        assert res_with_fix.get_atom(name).coords == pytest.approx(
            res_baseline.get_atom(name).coords, abs=1e-12
        )
    assert res_with_fix.get_atom("HA").coords == pytest.approx(
        ref.map["HA"].coords, abs=1e-4
    )
    if "HB" in ref.map:
        assert res_with_fix.get_atom("HB").coords == pytest.approx(
            ref.map["HB"].coords, abs=1e-4
        )


def test_add_hydrogens_inverted_thr_cb_places_hb_opposite_neighbors(tmp_path):
    """An inverted THR CB center places HB away from CA, OG1, and CG2."""
    defn = biomolecule.io.get_definitions()
    thr_ref = defn.map["THR"]
    swap = {"OG1": "CG2", "CG2": "OG1"}
    heavy_atoms = [
        (name, *thr_ref.map[swap.get(name, name)].coords)
        for name in ("N", "CA", "C", "O", "CB", "OG1", "CG2")
    ]

    mol = _generated_biomolecule(
        tmp_path, [("THR", 1, heavy_atoms)], filename="allo-thr.pdb"
    )
    mol.set_termini()
    mol.update_bonds()
    mol.add_hydrogens()

    res = mol.residues[0]
    hb = res.get_atom("HB")
    assert hb is not None
    hb_cb = util.distance(hb.coords, res.get_atom("CB").coords)
    assert 0.95 < hb_cb < 1.15
    for nbr_name in ("CA", "OG1", "CG2"):
        assert util.distance(hb.coords, res.get_atom(nbr_name).coords) > 1.8
    assert res.get_atom("HA").coords == pytest.approx(
        thr_ref.map["HA"].coords, abs=1e-4
    )


def _chain_with_charged_first_atom(tmp_path, charge):
    """Write a two-residue ALA chain whose first ``N`` carries ``charge``.

    ``charge`` is written into the PDB formal-charge columns (79-80) of
    ``ALA A 1:N``; every other atom leaves that field blank.
    """
    residues = (
        (1, _translated(BACKBONE_LOCAL, 0.0, 0.0, 0.0)),
        (2, _translated(BACKBONE_LOCAL, 3.350, 2.000, 0.0)),
    )
    lines = []
    serial = 1
    for res_seq, atoms in residues:
        for name, x, y, z in atoms:
            atom_charge = charge if res_seq == 1 and name == "N" else ""
            lines.append(
                _atom_line(serial, name, "ALA", res_seq, x, y, z, atom_charge)
            )
            serial += 1
    path = tmp_path / "charged_first_atom.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("charge", ["1+", "1-", ""])
def test_added_hydrogens_do_not_inherit_the_first_atom_charge(
    tmp_path, charge
):
    """A hydrogen built from the topology carries no formal charge (#296).

    ``Residue.create_atom`` copies the residue's first atom so the new atom
    inherits the chain and segment identifiers; that copy used to bring the
    atom's PDB formal charge along as well.  The blank case is the control:
    it has to stay unchanged.
    """
    path = _chain_with_charged_first_atom(tmp_path, charge)
    mol = _biomolecule_from(path)
    mol.set_termini()
    mol.update_bonds()
    mol.add_hydrogens()
    residue = next(r for r in mol.residues if r.res_seq == 1)
    # The parsed input atom keeps the charge it came in with.
    assert residue.get_atom("N").charge == charge
    added = [atom for atom in residue.atoms if atom.added]
    assert added
    assert {atom.charge for atom in added} == {""}


def test_pdb_output_does_not_stamp_formal_charges_on_added_hydrogens(
    tmp_path,
):
    """Added hydrogens leave the PDB formal-charge columns blank (#296)."""
    pdb_path = _chain_with_charged_first_atom(tmp_path, "1+")
    pdb_output = tmp_path / "out.pdb"
    pqr_output = tmp_path / "out.pqr"
    main.run_pdb2pqr(
        [
            "--ff=AMBER",
            "--pdb-output",
            str(pdb_output),
            str(pdb_path),
            str(pqr_output),
        ]
    )
    lines = pdb_output.read_text(encoding="utf-8").splitlines()
    hydrogens = [
        line
        for line in lines
        if line.startswith("ATOM") and line[76:78].strip() == "H"
    ]
    assert hydrogens
    assert {line[78:80].strip() for line in hydrogens} == {""}
    nitrogens = [
        line
        for line in lines
        if line.startswith("ATOM")
        and line[12:16].strip() == "N"
        and line[22:26].strip() == "1"
    ]
    # The input atom's own formal charge must still round-trip.
    assert nitrogens[0][78:80].strip() == "1+"


def test_created_water_atom_keeps_the_hetatm_record(tmp_path):
    """An atom added to water is still written as a ``HETATM`` record.

    Water and ligand residues use ``HETATM``, amino acids and nucleic acids
    use ``ATOM``.  The shared constructor takes the record type from the
    residue class, so the distinction has to survive it.
    """
    mol = _generated_biomolecule(
        tmp_path, [("HOH", 1, [("O", 0.0, 0.0, 0.0)])]
    )
    residue = mol.residues[0]
    assert isinstance(residue, aa.WAT)
    residue.create_atom("H1", (0.960, 0.0, 0.0))
    atom = residue.get_atom("H1")
    assert atom.type == "HETATM"
    assert atom.charge == ""
    assert residue.get_atom("O") in atom.bonds


def _water_with_unknown_hydrogens():
    """Water whose hydrogens use names the WAT topology does not know.

    ``HW1`` and ``HW2`` get no reference and no bonds, and the cleanup of
    unknown hydrogens only covers amino and nucleic acids.
    """
    return [
        ("O", 0.0, 0.0, 0.0),
        ("HW1", 0.957, 0.0, 0.0),
        ("HW2", -0.240, 0.927, 0.0),
    ]


def test_closest_atom_tolerates_unbonded_water_hydrogen(tmp_path):
    """``get_closest_atom`` must not index the bonds of a bondless hydrogen.

    Its siblings ``get_bump_score_atom`` and ``find_nearby_atoms`` already
    check for an empty bond list before reading ``bonds[0]``.
    """
    mol = _generated_biomolecule(
        tmp_path,
        [
            ("HOH", 1, _water_with_unknown_hydrogens()),
            ("HOH", 2, [("O", 3.0, 0.0, 0.0)]),
        ],
    )
    first, second = mol.residues
    hw1 = first.get_atom("HW1")
    assert hw1.bonds == []
    debumper = debump.Debump(mol)
    debumper.cells = cells.Cells(CELL_SIZE)
    debumper.cells.assign_cells(mol)
    # Only amino acid atoms are returned; water neighbours are skipped.
    # The bondless hydrogen as the neighbour of the atom being placed ...
    assert debumper.get_closest_atom(second.get_atom("O")) is None
    # ... and as the atom being placed.
    assert debumper.get_closest_atom(hw1) is None


def test_water_next_to_unknown_water_hydrogens_runs(tmp_path):
    """A full run places hydrogens on a water beside the unknown ones."""
    lines = (DATA_DIR / "1AJJ.pdb").read_text(encoding="utf-8").splitlines()
    lines = [line for line in lines if not line.startswith(("END", "MASTER"))]
    far = 60.0
    waters = [
        (901, _translated(_water_with_unknown_hydrogens(), far, far, far)),
        (902, [("O", far + 3.0, far, far)]),
    ]
    serial = 9000
    for res_seq, atoms in waters:
        for name, x, y, z in atoms:
            line = _atom_line(serial, name, "HOH", res_seq, x, y, z)
            lines.append("HETATM" + line[6:].rstrip("\n"))
            serial += 1
    pdb_path = tmp_path / "1AJJ_hw.pdb"
    pdb_path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    pqr_path = tmp_path / "out.pqr"
    main.run_pdb2pqr(["--ff=AMBER", pdb_path, pqr_path])
    placed = {
        line[12:16].strip()
        for line in pqr_path.read_text(encoding="utf-8").splitlines()
        if line[17:20] == "HOH" and line[22:26].strip() == "902"
    }
    assert placed == {"O", "H1", "H2"}


def _nucleic_heavy_atoms(
    defn, resname, shift_x=0.0, *, use_v3_phosphate=True, skip=()
):
    """Return heavy-atom tuples for a nucleic acid residue from definitions."""
    ref = defn.map[resname]
    atoms = []
    for name, atom in ref.map.items():
        if name.startswith("H") or name in skip:
            continue
        out_name = name
        if use_v3_phosphate and name == "O1P":
            out_name = "OP1"
        elif use_v3_phosphate and name == "O2P":
            out_name = "OP2"
        x, y, z = atom.coords
        atoms.append((out_name, x + shift_x, y, z))
    return atoms


@pytest.mark.parametrize(
    "res5, res3",
    [("DG", "DC"), ("RG", "RC")],
)
@pytest.mark.parametrize("use_v3_phosphate", [True, False])
def test_set_termini_removes_5term_phosphate_oxygens(
    tmp_path, res5, res3, use_v3_phosphate
):
    """5TERM removes OP1/OP2 as well as legacy O1P/O2P on 5' termini (#392)."""
    defn = biomolecule.io.get_definitions()
    mol = _generated_biomolecule(
        tmp_path,
        [
            (
                res5,
                2,
                _nucleic_heavy_atoms(
                    defn, res5, 0.0, use_v3_phosphate=use_v3_phosphate
                ),
            ),
            (
                res3,
                3,
                _nucleic_heavy_atoms(
                    defn, res3, 6.0, use_v3_phosphate=use_v3_phosphate
                ),
            ),
        ],
        filename=f"{res5}_{res3}_{use_v3_phosphate}.pdb",
    )

    mol.set_termini()

    first, second = mol.residues
    assert first.is5term
    for atom_name in ("P", "OP1", "OP2", "O1P", "O2P"):
        assert not first.has_atom(atom_name)
    assert first.has_atom("O5'")
    assert first.has_atom("C5'")

    assert second.is3term
    assert second.has_atom("P")
    expected_oxygens = ("OP1", "OP2") if use_v3_phosphate else ("O1P", "O2P")
    for atom_name in expected_oxygens:
        assert second.has_atom(atom_name)


def test_set_termini_removes_5term_op1_op2_when_phosphorus_absent(tmp_path):
    """5TERM still strips dangling OP1/OP2 when P is already missing (#392)."""
    defn = biomolecule.io.get_definitions()
    mol = _generated_biomolecule(
        tmp_path,
        [
            (
                "DG",
                2,
                _nucleic_heavy_atoms(
                    defn, "DG", 0.0, use_v3_phosphate=True, skip=("P",)
                ),
            ),
            (
                "DC",
                3,
                _nucleic_heavy_atoms(defn, "DC", 6.0, use_v3_phosphate=True),
            ),
        ],
        filename="dg_no_p.pdb",
    )

    mol.set_termini()

    first = mol.residues[0]
    assert first.is5term
    assert not first.has_atom("OP1")
    assert not first.has_atom("OP2")
    assert first.has_atom("O5'")


def test_charmm_5term_nucleic_with_op1_op2_has_integer_charge(tmp_path):
    """CHARMM preparation of 5'-terminal DNA with OP1/OP2 succeeds (#392)."""
    defn = biomolecule.io.get_definitions()
    lines = []
    serial = 1
    for resname, res_seq, shift_x in (("DG", 2, 0.0), ("DC", 3, 6.0)):
        for atomname, x, y, z in _nucleic_heavy_atoms(
            defn, resname, shift_x, use_v3_phosphate=True
        ):
            lines.append(
                _atom_line(serial, atomname, resname, res_seq, x, y, z)
            )
            serial += 1
    pdb_path = tmp_path / "dna_v3.pdb"
    pdb_path.write_text("".join(lines) + "TER\nEND\n", encoding="utf-8")
    pqr_path = tmp_path / "dna_v3.pqr"

    main.run_pdb2pqr(["--ff=CHARMM", str(pdb_path), str(pqr_path)])

    pqr_atoms = [
        line.split()
        for line in pqr_path.read_text(encoding="utf-8").splitlines()
        if line.startswith("ATOM")
    ]
    res2_names = {parts[2] for parts in pqr_atoms if parts[4] == "2"}
    res3_names = {parts[2] for parts in pqr_atoms if parts[4] == "3"}
    assert {"P", "OP1", "OP2", "O1P", "O2P"}.isdisjoint(res2_names)
    assert {"P", "OP1", "OP2"}.issubset(res3_names)
