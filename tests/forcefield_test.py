"""Tests for force field parameter definitions."""

import pytest

from pdb2pqr import io
from pdb2pqr.forcefield import Forcefield

#: Acid residues and the hydrogen atom for each of the two protonation sites
#: that the hydrogen optimization can select (see TOPOLOGY.xml).
PROTONATION_SITES = [
    ("ASH", "HD1"),
    ("ASH", "HD2"),
    ("CASH", "HD1"),
    ("CASH", "HD2"),
    ("GLH", "HE1"),
    ("GLH", "HE2"),
    ("CGLH", "HE1"),
    ("CGLH", "HE2"),
]


@pytest.fixture(scope="module")
def peoepb():
    """Return the PEOEPB force field definition."""
    return Forcefield("PEOEPB", io.get_definitions(), None)


@pytest.mark.parametrize(("res_name", "atom_name"), PROTONATION_SITES)
def test_peoepb_parameterizes_both_protonation_sites(
    peoepb, res_name, atom_name
):
    """Both acid protonation sites must be parameterized (#381).

    The hydrogen optimizer may place the acid proton on either carboxylate
    oxygen, so a force field that only parameterizes one of the two sites
    leaves the residue with a non-integer charge.
    """
    charge, radius = peoepb.get_params(res_name, atom_name)
    assert charge == pytest.approx(0.470)
    assert radius == pytest.approx(1.0)


#: The two possible acid protons defined for ASP/GLU by TOPOLOGY.xml.
ACID_PROTONS = {"HD1", "HD2", "HE1", "HE2"}


@pytest.mark.parametrize("res_name", ["ASH", "CASH", "GLH", "CGLH"])
def test_peoepb_acid_residues_are_integral(peoepb, res_name):
    """Protonating either carboxylate oxygen gives an integral charge."""
    residue = peoepb.get_residue(res_name)
    # Atom name aliases from the .names file point at the same atom objects.
    atoms = {id(atom): atom for atom in residue.atoms.values()}
    sites = [atom for atom in atoms.values() if atom.name in ACID_PROTONS]
    assert len(sites) == 2
    # A residue carries only one of the two protons.
    heavy = sum(atom.charge for atom in atoms.values()) - sum(
        site.charge for site in sites
    )
    for site in sites:
        charge = heavy + site.charge
        assert charge == pytest.approx(round(charge), abs=1e-6)
