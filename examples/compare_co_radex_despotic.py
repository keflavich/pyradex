"""
Side-by-side comparison of RADEX and DESPOTIC in the LVG approximation.

Matching the two codes requires care:

* pyradex's ``abundance`` is relative to the total collider density (here
  H2), whereas DESPOTIC's is relative to H nuclei, so DESPOTIC needs half the
  value.
* RADEX's LVG escape probability is beta = (1-exp(-1.17 tau))/(1.17 tau) with
  tau = A lambda^3 N / (8 pi 1.0645 dV), while DESPOTIC uses
  beta = (1-exp(-tau))/tau.  `pyradex.despotic_interface.Despotic` converts
  ``deltav`` to the DESPOTIC dV/dr that makes the escape probabilities agree.
  DESPOTIC's reported ``tau`` is then 1.17x RADEX's.

With matched inputs the excitation temperatures agree to ~1e-5 as long as
every line has 0.02 < tau_RADEX < 14.  Outside that range RADEX switches to
different escape probability approximations (beta=1 for small tau, an
asymptotic form for large tau), which produce differences of ~1e-3 (thin)
up to tens of percent (very thick, subthermally excited lines).  See
docs/notes.rst.
"""
import os

import numpy as np
from astropy import units as u

import pyradex
import pyradex.despotic_interface


def compare_co(temperature=20, density=1e5, abundance=3e-7, deltav=1.0,
               datapath=None, nlines=5):
    """
    Run RADEX and DESPOTIC on the same CO problem.

    ``density`` is n(pH2) [cm^-3] and ``abundance`` is X(CO) relative to H2,
    as in `pyradex.Radex`.
    """
    if datapath is None:
        datapath = os.path.dirname(os.path.realpath(__file__))

    R = pyradex.Radex(species='co', abundance=abundance, column=None,
                      temperature=temperature,
                      collider_densities={'ph2': density, 'oh2': 0},
                      deltav=deltav, datapath=datapath, escapeProbGeom='lvg')
    D = pyradex.despotic_interface.Despotic(
        species='co', temperature=temperature,
        # DESPOTIC abundances are per H nucleus
        abundance=abundance / 2.,
        collider_densities={'ph2': density, 'oh2': 0},
        deltav=deltav, datapath=datapath, escapeProbGeom='lvg')

    R.run_radex()
    TR = R.get_table()
    TD = D.get_table(noClump=True)

    print("RADEX column: {0}".format(R.column))
    print("{0:>6s} {1:>10s} {2:>10s} {3:>9s} {4:>10s} {5:>11s}"
          .format('line', 'Tex(R)', 'Tex(D)', 'D/R-1', 'tau(R)', 'tau(D)/1.17'))
    for ii in range(nlines):
        texr, texd = TR['Tex'][ii], TD['Tex'][ii]
        print("{0:>6s} {1:10.4f} {2:10.4f} {3:9.1e} {4:10.4g} {5:11.4g}"
              .format('{0}-{1}'.format(ii+1, ii), texr, texd, texd/texr-1,
                      TR['tau'][ii], TD['tau'][ii]/1.17))

    return D, R


if __name__ == '__main__':
    pc = u.pc.to(u.cm)
    print("All lines 0.02 < tau < 14: agreement to ~1e-5")
    compare_co(temperature=20, density=1e5, abundance=1e17/(1e5*pc))
    print()
    print("Optically thick, subthermal: RADEX's large-tau beta differs")
    compare_co(temperature=20, density=1e2, abundance=1e17/(1e2*pc))
