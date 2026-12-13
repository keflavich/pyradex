"""
Benchmarks of RADEX (and, if installed, DESPOTIC) against an independent
escape probability solver (`reference_solver`).

Summary of what these establish (see docs/notes.rst):

* RADEX solves its LVG equations to its convergence tolerance (~1e-6)
* DESPOTIC solves (1 - exp(-1.17 tau))/(1.17 tau) LVG equations exactly
* RADEX and DESPOTIC therefore agree only where RADEX uses that same
  functional form, i.e. 0.02 < tau_RADEX < 14.  Elsewhere RADEX uses
  beta=1 (thin) or an asymptotic form (thick) and the codes differ.
"""
import os

import numpy as np
import pytest

from ..core import Radex
from . import reference_solver as ref

pc = 3.0856775814913673e18
datapath = 'examples/'
cofile = os.path.join(datapath, 'co.dat')
PH2 = 2  # LAMDA collision partner code
TBG = 2.73


@pytest.fixture(scope='module')
def codata():
    return ref.read_lamda(cofile)


def run_radex(temperature, density, column, deltav=1.0):
    R = Radex(datapath=datapath, species='co', column=column,
              collider_densities={'pH2': density, 'oH2': 0},
              temperature=temperature, deltav=deltav, escapeProbGeom='lvg',
              tbackground=TBG)
    R.run_radex(reuse_last=False, reload_molfile=True)
    return R


GRID = [(T, n, N)
        for T in (10, 35, 100)
        for n in (1e2, 1e4)
        for N in (1e13, 1e16, 1e18)
        # the damped fixed-point iteration in the reference solver does not
        # converge here with RADEX's piecewise beta, so there is no
        # trustworthy reference value
        if (T, n, N) != (100, 1e2, 1e18)]


@pytest.mark.parametrize(('temperature', 'density', 'column'), GRID)
def test_radex_vs_reference(codata, temperature, density, column):
    """RADEX reproduces the reference solver run with RADEX's beta(tau)"""
    R = run_radex(temperature, density, column)
    pops, tex, tau, niter = ref.solve(codata, temperature, {PH2: density},
                                      column, 1.0, beta=ref.beta_lvg_radex)
    nl = 8
    np.testing.assert_allclose(np.asarray(R.tex[:nl].value), tex[:nl],
                               rtol=1e-4)
    np.testing.assert_allclose(np.asarray(R.tau[:nl]), tau[:nl],
                               rtol=1e-3, atol=1e-6)


def run_despotic(temperature, density, column, deltav=1.0):
    """
    DESPOTIC LVG with inputs matched to RADEX: per-H abundance (half the
    per-H2 value) and dV/dr = (1.0645/1.17) dV/L, so tau_D = 1.17 tau_R
    """
    despotic = pytest.importorskip('despotic')
    cloud = despotic.cloud()
    cloud.nH = 2 * density
    cloud.comp.xpH2 = 0.5
    cloud.comp.xoH2 = 0.0
    cloud.comp.xHe = 0.0
    cloud.Tg = cloud.Td = temperature
    cloud.dust.sigma10 = 0.0
    cloud.rad.TCMB = TBG
    cloud.colDen = cloud.nH * pc
    cloud.addEmitter('co', column / cloud.colDen, emitterFile=cofile)
    cloud.comp.computeDerived(cloud.nH)
    cloud.dVdr = (deltav * 1e5 / pc) * 1.0645 / 1.17
    lines = cloud.lineLum('co', escapeProbGeom='LVG', noClump=True,
                          relTol=1e-10, absTol=1e-14)
    tex = np.array([L['Tex'] for L in lines])
    tau = np.array([L['tau'] for L in lines])
    return cloud, tex, tau


@pytest.mark.parametrize(('temperature', 'density', 'column'),
                         ((20, 1e2, 1e13), (20, 1e2, 1e17), (35, 1e4, 1e17),
                          (100, 1e3, 1e19)))
def test_despotic_vs_reference(codata, temperature, density, column):
    """DESPOTIC solves the 'exact' LVG equations to high precision"""
    cloud, tex, tau = run_despotic(temperature, density, column)
    pops, rtex, rtau, niter = ref.solve(codata, temperature, {PH2: density},
                                        column, 1.0, beta=ref.beta_lvg_exact,
                                        interp='log')
    nl = 8
    np.testing.assert_allclose(tex[:nl], rtex[:nl], rtol=1e-6)
    np.testing.assert_allclose(tau[:nl] / 1.17, rtau[:nl], rtol=1e-5)


@pytest.mark.parametrize(('temperature', 'density', 'column'),
                         ((20, 1e5, 1e17), (50, 1e4, 1e17),
                          (100, 1e4, 1e17), (100, 1e5, 1e17)))
def test_radex_vs_despotic_matched_regime(temperature, density, column):
    """Where all lines have 0.02 < tau_R < 14, RADEX and DESPOTIC agree"""
    cloud, tex, tau = run_despotic(temperature, density, column)
    R = run_radex(temperature, density, column)
    nl = 6
    tauR = np.asarray(R.tau[:nl])
    assert np.all((tauR > 0.02) & (tauR < 14))
    np.testing.assert_allclose(tex[:nl], np.asarray(R.tex[:nl].value),
                               rtol=1e-4)


def test_radex_vs_despotic_thick_regime():
    """
    Optically thick, subthermal lines: RADEX's large-tau beta differs from
    DESPOTIC's, producing percent-level Tex differences.  This documents the
    known, irreducible difference (if it vanishes, something changed).
    """
    cloud, tex, tau = run_despotic(20, 1e2, 1e17)
    R = run_radex(20, 1e2, 1e17)
    texR = np.asarray(R.tex[:3].value)
    assert np.asarray(R.tau[1]) > 14
    assert np.max(np.abs(tex[:3]/texR - 1)) > 0.03
