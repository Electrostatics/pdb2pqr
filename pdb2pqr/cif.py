"""CIF parsing methods.

This methods use the pdbx/cif parser provided by WWPDB
(http://mmcif.wwpdb.org/docs/sw-examples/python/html/index.html)

.. todo:  Why do we have this module when we have pdbx?
.. codeauthor::  Juan Brandi
"""

import logging
from datetime import datetime

import pdbx
from numpy import ceil, minimum

from . import pdb

_LOGGER = logging.getLogger(__name__)


def atom_site(block: pdbx.containers.ContainerBase):
    """Handle ATOM_SITE block.

    Data items in the ATOM_SITE category record details about the atom sites
    in a macromolecular crystal structure, such as the positional coordinates,
    atomic displacement parameters, magnetic moments and directions.
    (Source: https://j.mp/2Zprx41)

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.ATOM objects, array of things that weren't handled
        by parser)
    :rtype:  ([Atom], [str])
    """
    line = 0
    pdb_arr = []
    err_arr = []
    atoms = block.get_object("atom_site")
    if not isinstance(atoms, pdbx.containers.DataCategory):
        _LOGGER.error("atom_site: No lines were found\n")
        raise ValueError(
            "Did not find atom_site in cif file, terminal failure."
        )
    num_model_arr = count_models(block)
    if len(num_model_arr) == 1:
        # TODO - this part of the conditional should be a separate function
        for i in range(atoms.row_count):
            record = atom_site_record(atoms=atoms, row_index=i)
            if record is not None:
                pdb_arr.append(record)
        return pdb_arr, err_arr
    # TODO - Given the return statement above, is this "else" ever reached?
    else:
        # TODO - this part of the conditional should be a separate function
        for j in num_model_arr:
            try:
                line = "MODEL "
                line += " " * 4
                line += " " * (4 - len(str(j))) + str(j)
                pdb_arr.append(pdb.MODEL(line))
            except KeyError:
                _LOGGER.error(f"atom_site: Error readline line:\n{line}")
                err_arr.append("MODEL")

            for i in range(atoms.row_count):
                if atoms.get_value("pdbx_PDB_model_num", i) == j:
                    record = atom_site_record(atoms=atoms, row_index=i)
                    if record is not None:
                        pdb_arr.append(record)
            try:
                line = "ENDMDL"
                pdb_arr.append(pdb.ENDMDL(line))
            except KeyError:
                _LOGGER.error(f"atom_site: Error reading line:\n{line}")
                err_arr.append("ENDMDL")
        return pdb_arr, err_arr


#: Placeholder records parsed by :class:`pdb.ATOM` and :class:`pdb.HETATM`
#: before their fields are set from the ``_atom_site`` row
_PLACEHOLDER_RECORDS = {
    "ATOM": "ATOM      1  X   UNK     1       0.000   0.000   0.000",
    "HETATM": "HETATM    1  X   UNK     1       0.000   0.000   0.000",
}


def _pdb_atom_line(record):
    """Format an ATOM or HETATM record as a fixed-column PDB line.

    :param record:  the record to format
    :type record:  pdb.ATOM | pdb.HETATM
    :return:  (the 80-character line, or ``None`` if a field does not fit its
        PDB columns; description of the fields that do not fit)
    :rtype:  (str | None, str | None)
    """
    # Formatted value and PDB column width of each field
    fields = {
        "serial": (f"{record.serial}", 5),
        "name": (record.name, 4),
        "alt_loc": (record.alt_loc, 1),
        "res_name": (record.res_name, 3),
        "chain_id": (record.chain_id, 1),
        "res_seq": (f"{record.res_seq}", 4),
        "ins_code": (record.ins_code, 1),
        "x": (f"{record.x:.3f}", 8),
        "y": (f"{record.y:.3f}", 8),
        "z": (f"{record.z:.3f}", 8),
        "occupancy": (f"{record.occupancy:.2f}", 6),
        "temp_factor": (f"{record.temp_factor:.2f}", 6),
        "element": (record.element, 2),
        "charge": (record.charge, 2),
    }
    reasons = [
        f"{field} {text!r}"
        for field, (text, width) in fields.items()
        if len(text) > width
    ]
    if reasons:
        return None, ", ".join(reasons)
    text = {field: value for field, (value, _) in fields.items()}
    # 1-2 char elements start at the 2nd position of the 4-char field
    if len(record.element) < 2 and len(record.name) < 4:
        name = f" {record.name:<3}"
    else:
        name = f"{record.name:<4}"
    line = (
        f"{type(record).__name__:<6}"  #  1-6 Record name
        f"{text['serial']:>5}"  #  7-11 Atom serial number
        " "  #  12 Space
        f"{name}"  #  13-16 Atom name
        f"{text['alt_loc']:1}"  #  17 Alternate location indicator
        f"{text['res_name']:>3}"  #  18-20 Residue name
        " "  #  21 Space
        f"{text['chain_id']:1}"  #  22 Chain Id
        f"{text['res_seq']:>4}"  #  23-26 Residue sequence number
        f"{text['ins_code']:1}"  #  27 Code for insertion of residues
        "   "  #  28-30 Spaces
        f"{text['x']:>8}"  #  31-38 X coordinate
        f"{text['y']:>8}"  #  39-46 Y coordinate
        f"{text['z']:>8}"  #  47-54 Z coordinate
        f"{text['occupancy']:>6}"  #  55-60 Occupancy
        f"{text['temp_factor']:>6}"  #  61-66 Temperature factor
        "          "  #  67-76 Spaces
        f"{text['element']:>2}"  #  77-78 Element symbol
        f"{text['charge']:>2}"  #  79-80 Charge of the atom
    )
    return line, None


def _get_value(atoms, names, row_index):
    """Get the first non-null value from a list of ``_atom_site`` items.

    The PDBx reader returns ``None`` for ``?`` (unknown) and ``""`` for
    ``.`` (inapplicable); both are treated as null.

    :param atoms:  DataCategory containing all atoms
    :type atoms:  pdbx.containers.DataCategory
    :param [str] names:  item names in order of preference
    :param int row_index:  row of the atom
    :return:  the value, or ``None`` if all items are absent or null
    :rtype:  str | None
    """
    for name in names:
        if name in atoms.attribute_list:
            value = atoms.get_value(name, row_index)
            if value not in (None, ""):
                return value
    return None


def atom_site_record(
    atoms: pdbx.containers.DataCategory,
    row_index: int,
) -> pdb.ATOM | pdb.HETATM | None:
    """Convert one ``_atom_site`` row into an ATOM or HETATM record.

    The record fields are set directly from the row rather than through a
    fixed-column PDB line, so serial numbers, chain IDs, residue numbers,
    names, and coordinates are not limited by PDB column widths.

    Atom identity is taken from the author-defined items (``auth_asym_id``,
    ``auth_seq_id``, ``pdbx_PDB_ins_code``, ``auth_comp_id``,
    ``auth_atom_id``), which correspond to the fields of a PDB-format file,
    falling back to the ``label_*`` items when the author items are absent or
    null.  A missing insertion code, alternate location, or chain ID is
    stored as ``""``.

    :param atoms: DataCategory containing all atoms.
    :type atoms: pdbx.containers.DataCategory
    :param row_index: Index corresponding to the cif line we want to convert
    :type row_index: int
    :return: ATOM or HETATM record, or None if the row is neither
    :rtype: pdb.ATOM | pdb.HETATM | None
    :raises ValueError: if the row lacks a residue number or coordinates
    """
    group = atoms.get_value("group_PDB", row_index)
    if group not in _PLACEHOLDER_RECORDS:
        return None
    record = getattr(pdb, group)(_PLACEHOLDER_RECORDS[group])
    res_seq = _get_value(atoms, ["auth_seq_id", "label_seq_id"], row_index)
    try:
        record.serial = int(atoms.get_value("id", row_index))
        record.res_seq = int(res_seq)
        # Round as a PDB-format file would, so results do not depend on
        # whether the structure was read from PDB or CIF.
        record.x = round(float(atoms.get_value("Cartn_x", row_index)), 3)
        record.y = round(float(atoms.get_value("Cartn_y", row_index)), 3)
        record.z = round(float(atoms.get_value("Cartn_z", row_index)), 3)
    except (TypeError, ValueError) as err:
        raise ValueError(
            f"atom_site: unable to read row {row_index} (atom id "
            f"{atoms.get_value('id', row_index)}): {err}"
        ) from err
    record.name = (
        _get_value(atoms, ["auth_atom_id", "label_atom_id"], row_index) or ""
    )
    record.res_name = (
        _get_value(atoms, ["auth_comp_id", "label_comp_id"], row_index) or ""
    )
    record.chain_id = (
        _get_value(atoms, ["auth_asym_id", "label_asym_id"], row_index) or ""
    )
    record.ins_code = _get_value(atoms, ["pdbx_PDB_ins_code"], row_index) or ""
    record.alt_loc = _get_value(atoms, ["label_alt_id"], row_index) or ""
    occ_raw = atoms.get_value("occupancy", row_index)
    try:
        record.occupancy = round(float(occ_raw), 2)
    except (TypeError, ValueError):
        _LOGGER.error(
            f"Invalid occupancy {occ_raw} at row {row_index}, setting to 1.0"
        )
        record.occupancy = 1.0
    temp_raw = atoms.get_value("B_iso_or_equiv", row_index)
    try:
        record.temp_factor = round(float(temp_raw), 2)
    except (TypeError, ValueError):
        _LOGGER.error(
            f"Invalid B-factor {temp_raw} at row {row_index}, setting to 0.0"
        )
        record.temp_factor = 0.0
    record.seg_id = ""
    record.element = _get_value(atoms, ["type_symbol"], row_index) or ""
    record.charge = _get_value(atoms, ["pdbx_formal_charge"], row_index) or ""
    # Replace the placeholder text so str(record) describes this atom, or
    # raises if the atom cannot be written in PDB format without truncation.
    line, record.pdb_format_error = _pdb_atom_line(record)
    record.original_text = line if line is not None else group
    return record


def conect(block):
    """Handle CONECT block.

    Data items in the STRUCT_CONN category record details about the connections
    between portions of the structure.
    These can be hydrogen bonds, salt bridges, disulfide bridges and so on.

    The ``STRUCT_CONN_TYPE`` records define the criteria used to identify these
    connections.
    (Source: https://j.mp/3gPkJT5)

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    pdb_arr = []
    err_arr = []
    struct_conn = block.get_object("struct_conn")
    atoms = block.get_object("atom_site")
    if struct_conn is None or atoms is None:
        return pdb_arr, err_arr
    for index in range(struct_conn.row_count):
        atom_pair = []
        for partner in ["ptnr1_", "ptnr2_"]:
            # Retrieve all the information necessary to uniquely identify atom4
            atom_dict = {
                "auth_seq_id": struct_conn.get_value(
                    partner + "auth_seq_id", index
                ),
                "auth_comp_id": struct_conn.get_value(
                    partner + "auth_comp_id", index
                ),
                "auth_asym_id": struct_conn.get_value(
                    partner + "auth_asym_id", index
                ),
                "label_atom_id": struct_conn.get_value(
                    partner + "label_atom_id", index
                ),
            }
            for i in range(atoms.row_count):
                found = all(
                    atoms.get_value(key, i) == atom_dict[key]
                    for key in atom_dict
                )
                if found:
                    atom_pair.append(atoms.get_value("id", i))
        if len(atom_pair) == 2:
            pline = (
                "CONECT"
                + " " * (5 - len(str(atom_pair[0])))
                + str(atom_pair[0])
                + " " * (5 - len(str(atom_pair[1])))
                + str(atom_pair[1])
            )
            try:
                pdb_arr.append(pdb.CONECT(pline))
            except KeyError:
                _LOGGER.error(f"conect:   Error parsing line: \n{pline}")
                err_arr.append("conect")
    return pdb_arr, err_arr


def header(block):
    """Handle HEADER block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    header_arr = []
    header_err = []

    struct_obj = block.get_object("struct_keywords")
    database_obj = block.get_object("pdbx_database_status")
    entry_obj = block.get_object("entry")
    line = "HEADER"
    line += " " * 4
    if struct_obj is not None:
        line += struct_obj.get_value("pdbx_keywords") + " " * (
            40 - len(struct_obj.get_value("pdbx_keywords"))
        )
    else:
        line += " " * 40
    if database_obj is not None:
        ridd = database_obj.get_value("recvd_initial_deposition_date")
        if isinstance(ridd, str) and len(ridd) > 9:
            ridd = (
                datetime.strptime(ridd, "%Y-%m-%d")
                .strftime("%d-%b-%y")
                .upper()
            )
            line += " " * (9 - len(ridd)) + ridd
    else:
        line += " " * 9
    line += " " * 3
    if entry_obj is not None:
        line += " " * (
            4 - len(entry_obj.get_value("id"))
        ) + entry_obj.get_value("id")
    else:
        line += " " * 4
    try:
        header_arr.append(pdb.HEADER(line))
    except KeyError:
        _LOGGER.error(f"header:   Error parsing line: #{line}#")
        header_err.append("header")
    return header_arr, header_err


def title(block):
    """Handle TITLE block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    title_arr = []
    title_err = []
    struct_obj = block.get_object("struct")
    if struct_obj is None:
        return title_arr, title_err
    title_string = struct_obj.get_value("title")
    title_chunk = int(ceil(len(title_string) / 70.0))
    for i in range(title_chunk):
        line = "TITLE  "
        line += " " * (2 - len(str(i + 1))) + str(i + 1) if i > 0 else "  "
        line += title_string[
            (i * 70) : minimum(len(title_string), (i + 1) * 70)
        ]
        try:
            title_arr.append(pdb.TITLE(line))
        except KeyError:
            _LOGGER.error(f"TITLE:    Error parsing line:\n{line}")
            title_err.append("title")
    return title_arr, title_err


def compnd(block):
    """Handle COMPND block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    compnd_arr = []
    compnd_err = []
    entity_obj = block.get_object("entity")
    if entity_obj is None:
        return compnd_arr, compnd_err
    cont = 1
    for i in range(entity_obj.row_count):
        line1 = "COMPND "
        line1 += " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
        line1 += "MOL_ID: " + str(entity_obj.get_value("id", i)) + ""
        try:
            compnd_arr.append(pdb.COMPND(line1))
        except KeyError:
            _LOGGER.error(f"compnd:    Error parsing line:\n{line1}")
            compnd_err.append("compnd")
        cont += 1
        line2 = "COMPND "
        line2 += " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
        line2 += (
            "MOLECULE: " + entity_obj.get_value("pdbx_description", i) + ""
        )
        try:
            compnd_arr.append(pdb.COMPND(line2))
        except KeyError:
            _LOGGER.error(f"compnd:    Error parsing line:\n{line2}")
            compnd_err.append("compnd")
        cont += 1
    return compnd_arr, compnd_err


def source(block: pdbx.containers.ContainerBase):
    """Handle SOURCE block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    src_arr = []
    src_err = []
    src_obj = block.get_object("entity_src_gen")
    if src_obj is None:
        return src_arr, src_err
    cont = 1
    for i in range(src_obj.row_count):
        if ("entity_id" in src_obj.attribute_list) and (
            src_obj.get_value("entity_id", i) not in ["?", None]
        ):
            line = "SOURCE "
            line += (
                " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
            )
            line += "MOL_ID: " + str(src_obj.get_value("entity_id", i)) + ""
            cont += 1
            try:
                src_arr.append(pdb.SOURCE(line))
            except KeyError:
                _LOGGER.error(f"source:  Error parsing line:\n{line}")
                src_err.append("source")
        if ("pdbx_gene_src_scientific_name" in src_obj.attribute_list) and (
            src_obj.get_value("pdbx_gene_src_scientific_name", i)
            not in ["?", None]
        ):
            line = "SOURCE "
            line += (
                " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
            )
            line += (
                "ORGANISM_SCIENTIFIC: "
                + src_obj.get_value("pdbx_gene_src_scientific_name", i)
                + ""
            )
            cont += 1
            try:
                src_arr.append(pdb.SOURCE(line))
            except KeyError:
                _LOGGER.error(f"source:  Error parsing line:\n{line}")
                src_err.append("source")
        if ("gene_src_common_name" in src_obj.attribute_list) and (
            src_obj.get_value("gene_src_common_name", i) not in ["?", None]
        ):
            line = "SOURCE "
            line += (
                " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
            )
            line += (
                "ORGANISM_COMMON: "
                + src_obj.get_value("gene_src_common_name", i)
                + ""
            )
            cont += 1
            try:
                src_arr.append(pdb.SOURCE(line))
            except KeyError:
                _LOGGER.error(f"source:  Error parsing line:\n{line}")
                src_err.append("source")
        if ("pdbx_gene_src_ncbi_taxonomy_id" in src_obj.attribute_list) and (
            src_obj.get_value("pdbx_gene_src_ncbi_taxonomy_id", i)
            not in ["?", None]
        ):
            line = "SOURCE "
            line += (
                " " * (3 - len(str(cont))) + str(cont) if cont > 1 else "   "
            )
            line += (
                "ORGANISM_TAXID: "
                + src_obj.get_value("pdbx_gene_src_ncbi_taxonomy_id", i)
                + ""
            )
            cont += 1
            try:
                src_arr.append(pdb.SOURCE(line))
            except KeyError:
                _LOGGER.error(f"source:    Error parsing line:\n{line}")
                src_err.append("source")
    return src_arr, src_err


def keywds(block):
    """Handle KEYWDS block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    key_arr = []
    key_err = []
    key_obj = block.get_object("struct_keywords")
    if key_obj is None:
        return key_arr, key_err
    key_string = key_obj.get_value("text")
    key_chunk = int(ceil(len(key_string) / 69.0))
    for i in range(key_chunk):
        line = "KEYWDS  "
        line += " " * (2 - len(str(i + 1))) + str(i + 1) if i > 0 else "  "
        line += key_string[(i * 69) : minimum(len(key_string), (i + 1) * 69)]
        try:
            key_arr.append(pdb.KEYWDS(line))
        except KeyError:
            _LOGGER.error(f"keywds:    Error parsing line:\n{line}")
            key_err.append("keywds")
    return key_arr, key_err


def expdata(block):
    """Handle EXPDTA block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    ex_arr = []
    ex_err = []
    ex_obj = block.get_object("exptl")
    if ex_obj is None:
        return ex_arr, ex_err
    line = "EXPDTA  "
    line += "  "
    line += ex_obj.get_value("method", 0)
    try:
        ex_arr.append(pdb.EXPDTA(line))
    except KeyError:
        _LOGGER.error(f"expdata:    Error parsing line:\n{line}\n")
        ex_err.append("expdata")
    return ex_arr, ex_err


def author(block):
    """Handle AUTHOR block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    aut_arr = []
    aut_err = []
    aut_obj = block.get_object("audit_author")
    if aut_obj is None:
        return aut_arr, aut_err
    for i in range(aut_obj.row_count):
        line = "AUTHOR  "
        line += "  " * (
            2 - len(str(aut_obj.get_value("pdbx_ordinal", i)))
        ) + str(aut_obj.get_value("pdbx_ordinal", i))
        line += aut_obj.get_value("name", i)
        try:
            aut_arr.append(pdb.AUTHOR(line))
        except KeyError:
            _LOGGER.error(f"author:  Error parsing line:\n{line}")
            aut_err.append("author")
    return aut_arr, aut_err


def cryst1(block):
    """Handle CRYST1 block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    cry_arr = []
    cry_err = []
    cry_obj = block.get_object("cell")
    sym_obj = block.get_object("symmetry")
    if cry_obj is None:
        return cry_arr, cry_err
    line = "CRYST1"
    line += " " * (
        9 - len(str(cry_obj.get_value("length_a", 0)))
    ) + cry_obj.get_value("length_a", 0)
    line += " " * (
        9 - len(str(cry_obj.get_value("length_b", 0)))
    ) + cry_obj.get_value("length_b", 0)
    line += " " * (
        9 - len(str(cry_obj.get_value("length_c", 0)))
    ) + cry_obj.get_value("length_c", 0)
    line += " " * (
        7 - len(str(cry_obj.get_value("angle_alpha", 0)))
    ) + cry_obj.get_value("angle_alpha", 0)
    line += " " * (
        7 - len(str(cry_obj.get_value("angle_beta", 0)))
    ) + cry_obj.get_value("angle_beta", 0)
    line += " " * (
        7 - len(str(cry_obj.get_value("angle_gamma", 0)))
    ) + cry_obj.get_value("angle_gamma", 0)
    if sym_obj is not None:
        line += " " * (
            11 - len(str(sym_obj.get_value("space_group_name_H-M", 0)))
        ) + sym_obj.get_value("space_group_name_H-M", 0)
    else:
        line += " " * 11
    line += " " * (
        4 - len(str(cry_obj.get_value("Z_PDB", 0)))
    ) + cry_obj.get_value("Z_PDB", 0)
    try:
        cry_arr.append(pdb.CRYST1(line))
    except KeyError:
        _LOGGER.error(f"cif.cryst1:    Error parsing line:\n{line}")
        cry_err.append(cryst1)
    return cry_arr, cry_err


def scalen(block):
    """Handle SCALEn block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    sc_arr = []
    sc_err = []
    sc_obj = block.get_object("atom_sites")
    if sc_obj is None:
        return sc_arr, sc_err
    scale1 = ""
    scale1 += "SCALE1    "
    scale1 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[1][1]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[1][1]", 0))
    scale1 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[1][2]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[1][2]", 0))
    scale1 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[1][3]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[1][3]", 0))
    scale1 += "     "
    scale1 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_vector[1]", 0)))
    ) + str(sc_obj.get_value("fract_transf_vector[1]", 0))
    scale2 = ""
    scale2 += "SCALE2    "
    scale2 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[2][1]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[2][1]", 0))
    scale2 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[2][2]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[2][2]", 0))
    scale2 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[2][3]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[2][3]", 0))
    scale2 += "     "
    scale2 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_vector[2]", 0)))
    ) + str(sc_obj.get_value("fract_transf_vector[2]", 0))
    scale3 = ""
    scale3 += "SCALE3    "
    scale3 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[3][1]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[3][1]", 0))
    scale3 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[3][2]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[3][2]", 0))
    scale3 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_matrix[3][3]", 0)))
    ) + str(sc_obj.get_value("fract_transf_matrix[3][3]", 0))
    scale3 += "     "
    scale3 += " " * (
        10 - len(str(sc_obj.get_value("fract_transf_vector[3]", 0)))
    ) + str(sc_obj.get_value("fract_transf_vector[3]", 0))
    try:
        sc_arr.append(pdb.SCALE1(scale1))
    except KeyError:
        _LOGGER.error(f"cif.scalen:    Error parsing line:\n{scale1}")
        sc_err.append("SCALE1")
    try:
        sc_arr.append(pdb.SCALE2(scale2))
    except KeyError:
        _LOGGER.error(f"cif.scalen:    Error parsing line:\n{scale2}")
        sc_err.append("SCALE2")
    try:
        sc_arr.append(pdb.SCALE3(scale3))
    except KeyError:
        _LOGGER.error(f"cif.scalen:    Error parsing line:\n{scale3}")
        sc_err.append("SCALE3")
    return sc_arr, sc_err


def origxn(block):
    """Handle ORIGXn block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    or_arr = []
    or_err = []
    or_obj = block.get_object("database_PDB_matrix")
    if or_obj is None:
        return or_arr, or_err
    orig1 = "ORIGX1    "
    orig1 += " " * (10 - len(str(or_obj.get_value("origx[1][1]", 0)))) + str(
        or_obj.get_value("origx[1][1]", 0)
    )
    orig1 += " " * (10 - len(str(or_obj.get_value("origx[1][2]", 0)))) + str(
        or_obj.get_value("origx[1][2]", 0)
    )
    orig1 += " " * (10 - len(str(or_obj.get_value("origx[1][3]", 0)))) + str(
        or_obj.get_value("origx[1][3]", 0)
    )
    orig1 += "     "
    orig1 += " " * (
        10 - len(str(or_obj.get_value("origx_vector[1]", 0)))
    ) + str(or_obj.get_value("origx_vector[1]", 0))
    orig2 = "ORIGX2    "
    orig2 += " " * (10 - len(str(or_obj.get_value("origx[2][1]", 0)))) + str(
        or_obj.get_value("origx[2][1]", 0)
    )
    orig2 += " " * (10 - len(str(or_obj.get_value("origx[2][2]", 0)))) + str(
        or_obj.get_value("origx[2][2]", 0)
    )
    orig2 += " " * (10 - len(str(or_obj.get_value("origx[2][3]", 0)))) + str(
        or_obj.get_value("origx[2][3]", 0)
    )
    orig2 += "     "
    orig2 += " " * (
        10 - len(str(or_obj.get_value("origx_vector[2]", 0)))
    ) + str(or_obj.get_value("origx_vector[2]", 0))
    orig3 = "ORIGX3    "
    orig3 += " " * (10 - len(str(or_obj.get_value("origx[3][1]", 0)))) + str(
        or_obj.get_value("origx[3][1]", 0)
    )
    orig3 += " " * (10 - len(str(or_obj.get_value("origx[3][2]", 0)))) + str(
        or_obj.get_value("origx[3][2]", 0)
    )
    orig3 += " " * (10 - len(str(or_obj.get_value("origx[3][3]", 0)))) + str(
        or_obj.get_value("origx[3][3]", 0)
    )
    orig3 += "     "
    orig3 += " " * (
        10 - len(str(or_obj.get_value("origx_vector[3]", 0)))
    ) + str(or_obj.get_value("origx_vector[3]", 0))
    try:
        or_arr.append(pdb.ORIGX1(orig1))
    except KeyError:
        _LOGGER.error(f"cif.origxn:  Error parsing line:\n{orig1}")
        or_err.append("ORIGX1")
    try:
        or_arr.append(pdb.ORIGX2(orig2))
    except KeyError:
        _LOGGER.error(f"cif.origxn:  Error parsing line:\n{orig2}")
        or_err.append("ORIGX2")
    try:
        or_arr.append(pdb.ORIGX3(orig3))
    except KeyError:
        _LOGGER.error(f"cif.origxn:  Error parsing line:\n{orig3}")
        or_err.append("ORIGX3")
    return or_arr, or_err


def cispep(block):
    """Handle CISPEP block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    cis_arr = []
    cis_err = []
    cis_obj = block.get_object("struct_mon_prot_cis")
    if cis_obj is None:
        return cis_arr, cis_err
    for i in range(cis_obj.row_count):
        line = "CISPEP "
        line += " " * (3 - len(str(cis_obj.get_value("pdbx_id", i)))) + str(
            cis_obj.get_value("pdbx_id", i)
        )
        line += " "
        line += " " * (
            3 - len(cis_obj.get_value("auth_comp_id", i))
        ) + cis_obj.get_value("auth_comp_id", i)
        line += " "
        line += cis_obj.get_value("auth_asym_id", i)
        line += " "
        line += " " * (
            4 - len(str(cis_obj.get_value("auth_seq_id", i)))
        ) + str(cis_obj.get_value("auth_seq_id", i))
        value = cis_obj.get_value("pdbx_PDB_ins_code", i)
        if value not in ["?", None]:
            line += value
        else:
            line += " "
        line += "   "
        line += " " * (
            3 - len(cis_obj.get_value("pdbx_auth_comp_id_2", i))
        ) + cis_obj.get_value("pdbx_auth_comp_id_2", i)
        line += " "
        line += cis_obj.get_value("pdbx_auth_asym_id_2", i)
        line += " "
        line += " " * (
            4 - len(str(cis_obj.get_value("pdbx_auth_seq_id_2", i)))
        ) + str(cis_obj.get_value("pdbx_auth_seq_id_2", i))
        value = cis_obj.get_value("pdbx_PDB_ins_code_2", i)
        if value not in ["?", None]:
            line += value
        else:
            line += " "
        line += " " * 7
        line += " " * (
            3 - len(str(cis_obj.get_value("pdbx_PDB_model_num", i)))
        ) + str(cis_obj.get_value("pdbx_PDB_model_num", i))
        line += " " * 7
        line += " " * (
            6 - len(str(cis_obj.get_value("pdbx_omega_angle", i)))
        ) + str(cis_obj.get_value("pdbx_omega_angle", i))
        try:
            cis_arr.append(pdb.CISPEP(line))
        except KeyError:
            _LOGGER.error(f"cif.cispep:    Erro parsing line:\n{line}")
            cis_err.append("cispep")
    return cis_arr, cis_err


def ssbond(block):
    """Handle SSBOND block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb.conect objects, array of things that did not parse)
    :rtype:  ([pdb.CONECT], [str])
    """
    ssb_arr = []
    ssb_err = []
    ssb_obj = block.get_object("struct_conn")
    if ssb_obj is None:
        return ssb_arr, ssb_err
    for i in range(ssb_obj.row_count):
        line = "SSBOND "
        line += " " * (3 - len(str(ssb_obj.get_value("id", i)[-1]))) + str(
            ssb_obj.get_value("id", i)[-1]
        )
        line += " "
        line += " " * (
            3 - len(ssb_obj.get_value("ptnr1_auth_comp_id", i))
        ) + ssb_obj.get_value("ptnr1_auth_comp_id", i)
        line += " "
        line += ssb_obj.get_value("ptnr1_auth_asym_id", i)
        line += " "
        line += " " * (
            4 - len(str(ssb_obj.get_value("ptnr1_auth_seq_id", i)))
        ) + str(ssb_obj.get_value("ptnr1_auth_seq_id", i))
        value = ssb_obj.get_value("pdbx_ptnr1_PDB_ins_code", i)
        if value not in ["?", None]:
            line += value
        else:
            line += " "
        line += " " * 3
        line += " " * (
            3 - len(ssb_obj.get_value("ptnr2_auth_comp_id", i))
        ) + ssb_obj.get_value("ptnr2_auth_comp_id", i)
        line += " "
        line += ssb_obj.get_value("ptnr2_auth_asym_id", i)
        line += " "
        line += " " * (
            4 - len(str(ssb_obj.get_value("ptnr2_auth_seq_id", i)))
        ) + str(ssb_obj.get_value("ptnr2_auth_seq_id", i))
        value = ssb_obj.get_value("pdbx_ptnr2_PDB_ins_code", i)
        if value not in ["?", None]:
            line += value
        else:
            line += " "
        line += " " * 23
        line += " " * (
            6 - len(ssb_obj.get_value("ptnr1_symmetry", i).replace("_", ""))
        ) + ssb_obj.get_value("ptnr1_symmetry", i).replace("_", "")
        line += " "
        line += " " * (
            6 - len(ssb_obj.get_value("ptnr2_symmetry", i).replace("_", ""))
        ) + ssb_obj.get_value("ptnr2_symmetry", i).replace("_", "")
        line += " "
        line += " " * (
            5 - len(str(ssb_obj.get_value("pdbx_dist_value", i)))
        ) + str(ssb_obj.get_value("pdbx_dist_value", i))
        try:
            ssb_arr.append(pdb.SSBOND(line))
        except KeyError:
            _LOGGER.error(f"cif.ssbond:    Error parsing line:\n{line}")
            ssb_err.append("ssbond")
    return ssb_arr, ssb_err


def count_models(block):
    """Count models in structure file block.

    :param block:  PDBx data block
    :type block:  [str]
    :return:  number of models in block
    :rtype:  int
    """
    atom_obj = block.get_object("atom_site")
    model_num = []
    for i in range(atom_obj.row_count):
        tmp = atom_obj.get_value("pdbx_PDB_model_num", i)
        if tmp not in model_num:
            model_num.append(tmp)
    return model_num


def _read_optional(reader, block):
    """Read records that are not needed to process the structure.

    Many programs write mmCIF files without the categories or items behind
    these records, so a failure to read them must not stop PDB2PQR.

    :param reader:  function of this module that reads one kind of record
    :type reader:  function
    :param block:  PDBx data block
    :type block:  [str]
    :return:  (array of pdb objects, array of things that did not parse); both
        are empty if the records could not be read
    :rtype:  (list, list)
    """
    try:
        return reader(block)
    except (AttributeError, IndexError, TypeError, ValueError) as err:
        _LOGGER.warning(
            f"Skipping optional {reader.__name__} records of CIF file: {err}"
        )
        return [], []


def read_cif(cif_file):
    """Parse CIF-format data into array of Atom objects.

    .. todo::  Manage several blocks of data.

    :param file:  open file-like object
    :type file:  file
    :return:  (a dictionary indexed by PDBx/CIF record names, a list of record
        names that couldn't be parsed)
    :rtype:  (dict, [str])
    """
    pdblist = []  # Array of parsed lines (as objects)
    errlist = []  # List of record names that couldn't be parsed.
    if cif_file is None:
        return pdblist, errlist
    pdbdata = pdbx.load(cif_file)
    if len(pdbdata) > 0:
        for block in pdbdata:
            pdblist = []
            errlist = []
            for reader in (
                header,
                title,
                compnd,
                source,
                keywds,
                expdata,
                author,
                ssbond,
                cispep,
                cryst1,
                origxn,
                scalen,
            ):
                records, errors = _read_optional(reader, block)
                pdblist += records
                errlist += errors
            records, errors = atom_site(block)
            pdblist += records
            errlist += errors
            records, errors = _read_optional(conect, block)
            pdblist += records
            errlist += errors
    else:
        _LOGGER.error("Unknown error while reading CIF file.")

    return pdblist, errlist
