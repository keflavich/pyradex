"""
Scan a grid of (T, n, N) and compare CO excitation temperatures from

* RADEX (via pyradex),
* DESPOTIC (if installed), with inputs matched to RADEX, and
* an independent numpy escape-probability solver
  (`pyradex.tests.reference_solver`) using either RADEX's piecewise LVG
  beta(tau) or the single exponential form that DESPOTIC uses.

Run from the repository root:

    python examples/radex_despotic_benchmark_scan.py

Typical results (see docs/notes.rst):

* RADEX vs reference(RADEX beta): ~1e-6, i.e. RADEX solves its equations
* DESPOTIC vs reference(exact beta): ~1e-14
* RADEX vs DESPOTIC: ~1e-5 when all lines have 0.02 < tau_R < 14;
  ~1e-3 for tau_R < 0.02 and up to tens of percent for tau_R >> 14, where
  RADEX switches to different beta approximations.
"""
import warnings

import numpy as np

from pyradex.tests import reference_solver as ref
from pyradex.tests.test_benchmark import run_radex, cofile, PH2

warnings.filterwarnings('ignore')

try:
    import despotic  # noqa: F401
    from pyradex.tests.test_benchmark import run_despotic
except ImportError:
    run_despotic = None


def scan(temperatures=(10, 20, 50, 100), densities=(1e2, 1e3, 1e4, 1e5),
         columns=(1e13, 1e15, 1e17, 1e19), nlines=8):
    data = ref.read_lamda(cofile)
    header = ("{0:>5s} {1:>7s} {2:>7s} {3:>9s} {4:>12s} {5:>12s} {6:>12s}"
              .format('T', 'n', 'N', 'max tauR', 'R/refR-1', 'D/R-1',
                       'D/refD-1'))
    print(header)
    rows = []
    for T in temperatures:
        for n in densities:
            for N in columns:
                R = run_radex(T, n, N)
                texR = np.asarray(R.tex[:nlines].value)
                tauR = np.asarray(R.tau[:nlines])
                _, texrefR, _, _ = ref.solve(data, T, {PH2: n}, N, 1.0,
                                             beta=ref.beta_lvg_radex)
                dR = np.max(np.abs(texR/texrefR[:nlines] - 1))
                if run_despotic is not None:
                    _, texD, _ = run_despotic(T, n, N)
                    _, texrefD, _, _ = ref.solve(data, T, {PH2: n}, N, 1.0,
                                                 beta=ref.beta_lvg_exact,
                                                 interp='log')
                    dDR = np.max(np.abs(texD[:nlines]/texR - 1))
                    dD = np.max(np.abs(texD[:nlines]/texrefD[:nlines] - 1))
                else:
                    dDR = dD = np.nan
                rows.append((T, n, N, tauR.max(), dR, dDR, dD))
                print("{0:5g} {1:7.0e} {2:7.0e} {3:9.3g} {4:12.2e} {5:12.2e} "
                      "{6:12.2e}".format(*rows[-1]))
    return rows


if __name__ == '__main__':
    scan()
