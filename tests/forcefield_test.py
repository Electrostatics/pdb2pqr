"""Tests for force field parameter definitions."""

import pytest

from pdb2pqr import io
from pdb2pqr.forcefield import Forcefield

#: Acid residue variants and the two carboxylate protonation sites defined by
#: TOPOLOGY.xml, as (residue, proton on the reference site, its oxygen,
#: proton on the alternate site, its oxygen).  The PEOEPB reference
#: parameterization places the proton on OD2 of ASP and on OE1 of GLU.
PROTONATION_SITES = [
    ("ASH", "HD2", "OD2", "HD1", "OD1"),
    ("CASH", "HD2", "OD2", "HD1", "OD1"),
    ("NASH", "HD2", "OD2", "HD1", "OD1"),
    ("GLH", "HE1", "OE1", "HE2", "OE2"),
    ("CGLH", "HE1", "OE1", "HE2", "OE2"),
    ("NGLH", "HE1", "OE1", "HE2", "OE2"),
]

#: The two possible acid protons defined for ASP/GLU by TOPOLOGY.xml.
ACID_PROTONS = {"HD1", "HD2", "HE1", "HE2"}


class _Residue:
    """Minimal residue interface for force field parameter lookup."""

    def __init__(self, ffname, atomnames):
        """Initialize the residue.

        :param ffname:  force field residue name
        :type ffname:  str
        :param atomnames:  names of the atoms present in the residue
        :type atomnames:  list
        """
        self.name = ffname
        self.ffname = ffname
        self.map = dict.fromkeys(atomnames)


@pytest.fixture(scope="module")
def peoepb():
    """Return the PEOEPB force field definition."""
    return Forcefield("PEOEPB", io.get_definitions(), None)


@pytest.mark.parametrize(
    ("ffname", "proton", "oxygen", "alt_proton", "alt_oxygen"),
    PROTONATION_SITES,
)
def test_peoepb_parameterizes_both_protonation_sites(
    peoepb, ffname, proton, oxygen, alt_proton, alt_oxygen
):
    """Both acid protonation sites must be parameterized (#381).

    The hydrogen optimizer may place the acid proton on either carboxylate
    oxygen, so a force field that only parameterizes one of the two sites
    leaves the residue with a non-integer charge.
    """
    for name in (proton, alt_proton):
        charge, radius = peoepb.get_params(ffname, name)
        assert charge == pytest.approx(0.470)
        assert radius == pytest.approx(1.0)
    for name in (oxygen, alt_oxygen):
        charge, radius = peoepb.get_params(ffname, name)
        assert charge is not None
        assert radius == pytest.approx(1.4)


@pytest.mark.parametrize(
    ("ffname", "proton", "oxygen", "alt_proton", "alt_oxygen"),
    PROTONATION_SITES,
)
def test_peoepb_oxygen_charges_follow_proton(
    peoepb, ffname, proton, oxygen, alt_proton, alt_oxygen
):
    """The oxygen charges follow the position of the acid proton.

    PEOEPB stores one parameter set per acid, so moving the proton to the
    other oxygen must exchange the oxygen parameters: the protonated oxygen
    keeps the more negative charge.
    """
    reference = _Residue(ffname, [proton, oxygen, alt_oxygen])
    alternate = _Residue(ffname, [alt_proton, oxygen, alt_oxygen])
    q_protonated, radius = peoepb.get_residue_params(reference, oxygen)
    q_bare, _ = peoepb.get_residue_params(reference, alt_oxygen)
    q_alt_bare, _ = peoepb.get_residue_params(alternate, oxygen)
    q_alt_protonated, _ = peoepb.get_residue_params(alternate, alt_oxygen)

    assert radius == pytest.approx(1.4)
    assert q_protonated == pytest.approx(-0.556, abs=2e-3)
    assert q_bare == pytest.approx(-0.300, abs=2e-3)
    # The protonated oxygen carries the more negative charge.
    assert q_protonated < q_bare
    # The charge follows the proton to the other oxygen, so the same oxygen
    # name now carries the charge of the other site.
    assert q_alt_protonated == pytest.approx(q_protonated)
    assert q_alt_bare == pytest.approx(q_bare)
    assert q_alt_protonated < q_alt_bare
    assert q_alt_bare != pytest.approx(q_protonated)
    # The proton keeps its own charge at either site.
    for residue, name in ((reference, proton), (alternate, alt_proton)):
        charge, radius = peoepb.get_residue_params(residue, name)
        assert charge == pytest.approx(0.470)
        assert radius == pytest.approx(1.0)


@pytest.mark.parametrize("ffname", [site[0] for site in PROTONATION_SITES])
def test_peoepb_acid_residues_are_integral(peoepb, ffname):
    """Protonating either carboxylate oxygen gives an integral charge."""
    residue = peoepb.get_residue(ffname)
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
