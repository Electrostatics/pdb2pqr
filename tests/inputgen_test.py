"""Tests for APBS input generation method selection.

Covers the ``mg-para``/``mg-auto`` paths in :class:`inputgen.Elec` that
were left untested when the ``Psize.getSmallest()`` removal broke the
parallel-focusing caller (see issue #492 and PR #474).
"""

import sys

import pytest

from pdb2pqr.inputgen import Elec, Input, main
from pdb2pqr.psize import Psize


def make_size(ngrid, nsmall=(33, 33, 33)):
    """Build a Psize with hand-set grid attributes (no structure needed)."""
    size = Psize()
    size.ngrid = list(ngrid)
    size.nsmall = list(nsmall)
    size.proc_grid = [2.0, 2.0, 2.0]
    size.coarse_length = [10.0, 10.0, 10.0]
    size.fine_length = [8.0, 8.0, 8.0]
    return size


def gmem(ngrid):
    """Mirror the memory estimate in Elec.__init__."""
    return 200.0 * ngrid[0] * ngrid[1] * ngrid[2] / 1024.0 / 1024.0


def test_auto_selects_para_above_ceiling():
    size = make_size((161, 161, 161))
    assert gmem(size.ngrid) > size.gmemceil
    elec = Elec("mol.pqr", size, "", asyncflag=False)
    assert elec.method == "mg-para"


def test_para_uses_nsmall_for_dime():
    size = make_size((161, 161, 161), nsmall=(97, 97, 97))
    elec = Elec("mol.pqr", size, "mg-para", asyncflag=False)
    assert elec.dime == [97, 97, 97]


def test_para_uses_proc_grid_for_pdime():
    size = make_size((161, 161, 161))
    elec = Elec("mol.pqr", size, "mg-para", asyncflag=False)
    assert elec.pdime == [2.0, 2.0, 2.0]


def test_explicit_para_kept_for_small_grid():
    size = make_size((65, 65, 65))
    assert gmem(size.ngrid) < size.gmemceil
    elec = Elec("mol.pqr", size, "mg-para", asyncflag=False)
    assert elec.method == "mg-para"
    assert elec.dime == [33, 33, 33]


def test_auto_keeps_mg_auto_below_ceiling():
    size = make_size((65, 65, 65))
    assert gmem(size.ngrid) < size.gmemceil
    elec = Elec("mol.pqr", size, "", asyncflag=False)
    assert elec.method == "mg-auto"
    assert elec.dime == [65, 65, 65]


def test_serialized_para_has_parallel_directives():
    size = make_size((161, 161, 161))
    text = str(Elec("mol.pqr", size, "", asyncflag=False))
    assert "mg-para" in text
    assert "pdime 2 2 2" in text
    assert "ofrac 0.1" in text
    assert "dime 33 33 33" in text


def test_serialized_auto_has_focusing_directives():
    size = make_size((65, 65, 65))
    text = str(Elec("mol.pqr", size, "", asyncflag=False))
    assert "mg-auto" in text
    assert "cglen" in text
    assert "fglen" in text
    assert "pdime" not in text


def test_split_parallel_input(tmp_path, monkeypatch):
    """Write one async input per processor and preserve the original."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "grid.in"
    text = "elec\n    mg-para\n    pdime 2 1 2\nend\nquit\n"
    source.write_text(text)
    monkeypatch.setattr(sys, "argv", ["inputgen", "--split", str(source)])

    main()

    assert source.read_text() == text
    assert len(list(tmp_path.glob("grid-PE*.in"))) == 4
    for rank in range(4):
        output = tmp_path / f"grid-PE{rank}.in"
        assert output.read_text() == (
            f"elec\n    mg-para\n    async {rank}\n    pdime 2 1 2\nend\nquit\n"
        )


def test_split_requires_pdime(tmp_path, monkeypatch):
    """Reject a serial input without writing any processor files."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "serial.in"
    source.write_text("elec\n    mg-auto\nend\nquit\n")
    monkeypatch.setattr(sys, "argv", ["inputgen", "--split", str(source)])

    with pytest.raises(RuntimeError, match="not a valid APBS parallel input"):
        main()
    assert not list(tmp_path.glob("serial-PE*.in"))


def write_two_atom_pqr(path):
    """Write a PQR file with two atoms that are 20 A apart on each axis."""
    lines = []
    for serial, coord in enumerate((0.0, 20.0), start=1):
        lines.append(
            f"ATOM  {serial:5d}  N   GLY A{serial:4d}    "
            f"{coord:8.3f}{coord:8.3f}{coord:8.3f}  0.0000 1.5000\n"
        )
    path.write_text("".join(lines))


def run_inputgen(tmp_path, monkeypatch, *options):
    """Run the inputgen entry point and return the generated input."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "mol.pqr"
    write_two_atom_pqr(source)
    monkeypatch.setattr(sys, "argv", ["inputgen", *options, str(source)])
    main()
    return (tmp_path / "mol.in").read_text()


def test_cli_default_grid(tmp_path, monkeypatch):
    """Default options give a sequential focusing calculation."""
    text = run_inputgen(tmp_path, monkeypatch)
    assert text.count("    mg-auto\n") == 2
    assert "    dime 65 65 65\n" in text
    assert "    cglen 39.1000 39.1000 39.1000\n" in text
    assert "    fglen 39.1000 39.1000 39.1000\n" in text
    assert "ion charge" not in text


def test_cli_ionic_strength(tmp_path, monkeypatch):
    """The ionic strength is written as the concentration of both ions."""
    text = run_inputgen(tmp_path, monkeypatch, "--istrng", "0.15")
    assert "    ion charge -1.00 conc 0.150 radius 1.8150\n" in text
    assert "    ion charge 1.00 conc 0.150 radius 1.8750\n" in text


@pytest.mark.parametrize(
    "method, expected",
    [
        ("auto", "    mg-auto\n    dime 65 65 65\n    cglen"),
        ("manual", "    mg-manual\n    dime 65 65 65\n    glen"),
        ("para", "    mg-para\n    dime 65 65 65\n    pdime 1 1 1\n"),
    ],
)
def test_cli_method(tmp_path, monkeypatch, method, expected):
    """Each --method choice writes the matching APBS ELEC method."""
    text = run_inputgen(tmp_path, monkeypatch, "--method", method)
    assert text.count(expected) == 2


def test_cli_async_method(tmp_path, monkeypatch):
    """--method async writes the parallel input and one per processor."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "mol.pqr"
    write_two_atom_pqr(source)
    monkeypatch.setattr(
        sys, "argv", ["inputgen", "--method", "async", str(source)]
    )

    main()

    assert "    async" not in (tmp_path / "mol-para.in").read_text()
    text = (tmp_path / "mol-PE0.in").read_text()
    assert text.count("    mg-para\n") == 2
    assert text.count("    async 0\n") == 2
    assert not (tmp_path / "mol-PE1.in").exists()


@pytest.mark.parametrize(
    "options, expected",
    [
        (["--space", "1.0"], "    dime 33 33 33\n"),
        (["--cfac", "3.0"], "    cglen 69.0000 69.0000 69.0000\n"),
        (["--fadd", "5.0"], "    fglen 28.0000 28.0000 28.0000\n"),
        (["--gmemceil", "40"], "    mg-para\n"),
    ],
)
def test_cli_grid_options_are_used(tmp_path, monkeypatch, options, expected):
    """Grid sizing options given on the command line change the input."""
    text = run_inputgen(tmp_path, monkeypatch, *options)
    assert expected in text


@pytest.mark.parametrize(
    "ofrac, expected",
    [
        ("0.3", "    pdime 4 1 1\n    ofrac 0.3\n"),
        ("0.25", "    pdime 3 1 1\n    ofrac 0.25\n"),
    ],
)
def test_cli_ofrac_is_written(tmp_path, monkeypatch, ofrac, expected):
    """The overlap used for the processor grid is the one written."""
    text = run_inputgen(
        tmp_path,
        monkeypatch,
        "--method",
        "para",
        "--gmemceil",
        "40",
        "--ofrac",
        ofrac,
    )
    assert text.count(expected) == 2


def test_cli_gmemfac_is_used(tmp_path, monkeypatch):
    """--gmemfac changes the method choice and the grid per processor."""
    text = run_inputgen(tmp_path, monkeypatch, "--gmemfac", "2000")
    expected = "    mg-para\n    dime 33 65 65\n    pdime 3 1 1\n"
    assert text.count(expected) == 2


def run_async_inputgen(tmp_path, monkeypatch, *options):
    """Run the inputgen entry point for an asynchronous calculation."""
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "mol.pqr"
    write_two_atom_pqr(source)
    monkeypatch.setattr(sys, "argv", ["inputgen", *options, str(source)])
    main()
    return (
        (tmp_path / "mol-para.in").read_text(),
        (tmp_path / "mol-PE0.in").read_text(),
    )


def test_cli_async_potdx(tmp_path, monkeypatch):
    """--method async with --potdx writes the single ELEC block."""
    para, proc = run_async_inputgen(
        tmp_path, monkeypatch, "--method", "async", "--potdx"
    )
    assert para.count("    mg-para\n") == 1
    assert "    async" not in para
    assert proc.count("    async 0\n") == 1
    assert "print elecEnergy 1 end" in proc


@pytest.mark.parametrize("options", [[], ["--method", "para"]])
def test_cli_asynch_is_parallel(tmp_path, monkeypatch, options):
    """--asynch writes parallel input, also for a small grid."""
    para, proc = run_async_inputgen(
        tmp_path, monkeypatch, "--asynch", *options
    )
    assert para.count("    mg-para\n") == 2
    assert "mg-auto" not in proc
    assert proc.count("    mg-para\n") == 2
    assert proc.count("    async 0\n") == 2


@pytest.mark.parametrize("method", ["auto", "manual"])
def test_cli_asynch_rejects_serial_method(
    tmp_path, monkeypatch, capsys, method
):
    """--asynch with a serial --method is an error and writes nothing."""
    with pytest.raises(SystemExit):
        run_async_inputgen(
            tmp_path, monkeypatch, "--asynch", "--method", method
        )
    assert f"cannot be used with --method {method}" in capsys.readouterr().err
    assert not list(tmp_path.glob("*.in"))


def test_gmemfac_selects_para():
    size = make_size((97, 97, 97), nsmall=(65, 97, 97))
    assert gmem(size.ngrid) < size.gmemceil
    elec = Elec("mol.pqr", size, "", asyncflag=False)
    assert elec.method == "mg-auto"
    size.gmemfac = 500
    elec = Elec("mol.pqr", size, "", asyncflag=False)
    assert elec.method == "mg-para"


@pytest.mark.parametrize("options", [[], ["--asynch"]])
def test_cli_writes_beside_pqr(tmp_path, monkeypatch, options):
    """Inputs go next to the PQR they name, not into the working directory."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "data").mkdir()
    source = tmp_path / "data" / "mol.pqr"
    write_two_atom_pqr(source)
    monkeypatch.setattr(sys, "argv", ["inputgen", *options, str(source)])
    main()
    names = ["mol-PE0.in", "mol-para.in"] if options else ["mol.in"]
    assert sorted(p.name for p in source.parent.glob("*.in")) == names
    assert list(tmp_path.glob("*.in")) == []


def test_async_files_follow_output_path(tmp_path, monkeypatch):
    """print_input_files writes the parallel files where it is told to."""
    monkeypatch.chdir(tmp_path)
    size = make_size((97, 97, 97), nsmall=(65, 65, 65))
    size.proc_grid = [1, 1, 2]
    input_ = Input("in/mol.pqr", size, "mg-para", asyncflag=True)
    (tmp_path / "out").mkdir()
    input_.print_input_files(str(tmp_path / "out" / "run.in"))
    found = sorted(p.name for p in (tmp_path / "out").glob("*.in"))
    assert found == ["run-PE0.in", "run-PE1.in", "run-para.in"]
    assert list(tmp_path.glob("*.in")) == []
