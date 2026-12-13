import numpy as np
import pytest
from astropy import units as u

from ..core import Radex

despotic = pytest.importorskip('despotic')
from ..despotic_interface import Despotic  # noqa: E402

pc = u.pc.to(u.cm)


@pytest.mark.parametrize(('temperature', 'density', 'column'),
                         ((20, 1e5, 1e17),
                          (50, 1e4, 1e17),
                          (100, 1e5, 1e17)))
def test_lvg_matches_radex(temperature, density, column):
    """
    In the regime where every line has 0.02 < tau_RADEX < 14, RADEX and
    DESPOTIC use the same escape probability functional form, so with the
    interface's dV/dr mapping their excitation temperatures should agree to
    the codes' convergence tolerance.
    """
    abundance = column / (density * pc)
    R = Radex(datapath='examples/', species='co', abundance=abundance,
              column=None, temperature=temperature,
              collider_densities={'pH2': density, 'oH2': 0},
              deltav=1.0, escapeProbGeom='lvg')
    R.run_radex()
    TR = R.get_table()

    # DESPOTIC abundances are relative to H nuclei
    D = Despotic(datapath='examples/', species='co',
                 abundance=abundance/2., temperature=temperature,
                 collider_densities={'ph2': density, 'oh2': 0},
                 deltav=1.0, escapeProbGeom='lvg')
    TD = D.get_table(noClump=True)

    nl = 5
    tauR = np.asarray(TR['tau'][:nl])
    assert np.all((tauR > 0.02) & (tauR < 14))

    np.testing.assert_allclose(np.asarray(TD['Tex'][:nl]),
                               np.asarray(TR['Tex'][:nl]), rtol=1e-4)
    # DESPOTIC's tau is 1.17x RADEX's at matched escape probability
    np.testing.assert_allclose(np.asarray(TD['tau'][:nl]) / 1.17, tauR,
                               rtol=1e-3)


def test_deltav_roundtrip():
    D = Despotic(datapath='examples/', species='co', abundance=1e-8,
                 temperature=20, collider_densities={'ph2': 1e4, 'oh2': 0},
                 deltav=2.5, escapeProbGeom='lvg')
    np.testing.assert_allclose(D.deltav.to(u.km/u.s/u.pc).value, 2.5)


@pytest.mark.parametrize(('temperature', 'density', 'column'),
                         ((20, 1e5, 1e16),
                          (50, 1e4, 1e16)))
def test_slab_matches_radex(temperature, density, column):
    """
    For a slab, RADEX's tau = A lambda^3 N / (8 pi 1.0645 FWHM) equals
    DESPOTIC's A lambda^3 x N_H / (4 (2 pi)^1.5 sigma_tot) when sigma_tot =
    FWHM / sqrt(8 ln 2), and both use beta = (1-exp(-3 tau))/(3 tau) for
    0.033 < tau < 16.7, so the excitation temperatures should agree.
    """
    abundance = column / (density * pc)
    R = Radex(datapath='examples/', species='co', abundance=abundance,
              column=None, temperature=temperature,
              collider_densities={'pH2': density, 'oH2': 0},
              deltav=1.0, escapeProbGeom='slab')
    R.run_radex()
    TR = R.get_table()

    hcolumn = 2 * density * pc
    D = Despotic(datapath='examples/', species='co', hcolumn=hcolumn,
                 abundance=column/hcolumn, temperature=temperature,
                 collider_densities={'ph2': density, 'oh2': 0},
                 deltav=1.0, escapeProbGeom='slab')
    np.testing.assert_allclose(D.deltav.to(u.km/u.s).value, 1.0)
    TD = D.get_table()

    nl = 5
    tauR = np.asarray(TR['tau'][:nl])
    assert np.all((3*tauR > 0.1) & (3*tauR < 50))
    np.testing.assert_allclose(np.asarray(TD['tau'][:nl]), tauR, rtol=1e-3)
    np.testing.assert_allclose(np.asarray(TD['Tex'][:nl]),
                               np.asarray(TR['Tex'][:nl]), rtol=1e-4)
