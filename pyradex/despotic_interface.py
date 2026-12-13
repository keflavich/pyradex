import numpy as np
import warnings
import os
from collections import defaultdict
from .utils import united,uvalue

from astropy import units as u
from astropy import constants
from astropy.table import Table,Column

class Despotic(object):
    """
    A class meant to be similar to RADEX in terms of how it is called but to
    use Despotic instead of RADEX as the backend
    """

    # escapeprobabilty geometry names
    _epgdict = {'lvg':'LVG','sphere':'sphere','slab':'slab'}

    def __call__(self, **kwargs):
        # reset the parameters appropriately
        self.__init__(**kwargs)
        return self.lineLum()

    def __init__(self,
                 collider_densities={'ph2':990,'oh2':10},
                 temperature=30,
                 species='co',
                 datapath=None,
                 hcolumn=1e21,
                 abundance=1e-5,
                 #column=1e13,
                 tbackground=2.7315,
                 deltav=1.0,
                 escapeProbGeom='lvg',
                 outfile='radex.out',
                 logfile='radex.log',
                 debug=False,
                 ):
        """
        Interface to DESPOTIC

        Parameters
        ----------
        collider_densities: dict
            Dictionary giving the volume densities of the collider(s) in units of
            cm^-3.  Valid entries are h2,oh2,ph2,e,He,H,H+.  The keys are
            case-insensitive.
        temperature: float
            Local gas temperature in K
        species: str
            A string specifying a valid chemical species.  This is used to look
            up the specified molecule
        hcolumn: float
            The total column density of hydrogen.
        abundance: float
            The molecule's abundance relative to H nuclei (NOT H2 as is
            normally done, and NOT relative to the total collider density as
            in `pyradex.Radex`!).  For a pure-H2 gas, use half the
            abundance you would give to `pyradex.Radex`.
        tbackground: float
            Background radiation temperature (e.g., CMB)
        deltav: float
            The FWHM line width in km/s, as passed to RADEX.  For the LVG
            geometry this is interpreted as a velocity gradient in km/s/pc
            (pyradex's default length scale is 1 pc) and converted to the
            DESPOTIC ``dVdr`` that reproduces RADEX's escape probabilities.
        sigmaNT: float
            Nonthermal velocity dispersion
            (this is strictly ignored - deltav IS sigmant)
        datapath: str
            Path to the molecular data files
        """

        import despotic
        
        self.cloud = despotic.cloud()
        self.cloud.nH = float(np.sum([collider_densities[k]*2 if 'h2' in k.lower()
                                      else collider_densities[k]
                                      for k in collider_densities]))

        for k in collider_densities.keys():
            collider_densities[k.lower()] = collider_densities[k]

        if 'ph2' in collider_densities:
            self.cloud.comp.xpH2 = collider_densities['ph2'] / self.cloud.nH
        if 'oh2' in collider_densities:
            self.cloud.comp.xoH2 = collider_densities['oh2'] / self.cloud.nH

        self.cloud.Td = uvalue(temperature,u.K)
        self.cloud.Tg = uvalue(temperature,u.K)
        self.cloud.dust.sigma10 = 0.0

        self.cloud.colDen = uvalue(hcolumn,u.cm**-2)


        if uvalue(tbackground,u.K) > 2.7315:
            self.cloud.rad.TradDust = uvalue(tbackground,u.K)

        self.species = species
        if datapath is None:
            emitterFile = species+'.dat'
        else:
            emitterFile = os.path.expanduser(os.path.join(datapath, species+'.dat'))
        self.cloud.addEmitter(species, abundance, emitterFile=emitterFile)

        self.cloud.comp.computeDerived(self.cloud.nH)

        self.escapeProbGeom = escapeProbGeom

        self.deltav = deltav


    def recompute(self):
        self.cloud.comp.computeDerived(self.cloud.nH)
        self.lineLum()

    # RADEX (LVG) and DESPOTIC (LVG) use different normalizations:
    #   RADEX:    tau_R = A lambda^3 N / (8 pi 1.0645 dV)
    #             beta  = (1 - exp(-1.17 tau_R)) / (1.17 tau_R)
    #   DESPOTIC: tau_D = A lambda^3 x_s n_H / (8 pi dV/dr)
    #             beta  = (1 - exp(-tau_D)) / tau_D
    # The escape probabilities (and therefore the level populations) agree
    # when tau_D = 1.17 tau_R, i.e. when
    #   dV/dr = (1.0645 / 1.17) * dV / L,    with N = n_mol L.
    # pyradex uses L = 1 pc, so a RADEX line width ``deltav`` [km/s]
    # corresponds to dV/dr = (1.0645/1.17) deltav [km/s/pc].  See
    # docs/notes.rst.  Note that DESPOTIC's reported ``tau`` will then be
    # 1.17x RADEX's.  The two codes still differ for lines with tau_R < 0.02
    # (RADEX sets beta=1) or tau_R > 14 (RADEX switches to an asymptotic
    # form), which no choice of dV/dr can remove.
    _lvg_dvdr_factor = 1.0645 / 1.17

    @property
    def deltav(self):
        if self.escapeProbGeom == 'LVG':
            if self.cloud.dVdr <= 0:
                raise ValueError("The velocity gradient is zero")
            return ((self.cloud.dVdr / self._lvg_dvdr_factor) *
                    u.s**-1).to(u.km/u.s/u.pc)
        else:
            # return the FWHM corresponding to the total (thermal +
            # nonthermal) dispersion, i.e. the inverse of the setter
            sigmaNT = (self.cloud.sigmaNT*u.cm/u.s).to(u.km/u.s)
            sigmaTot = np.sqrt(sigmaNT**2 + self.sigma_thermal**2)
            return sigmaTot * np.sqrt(8*np.log(2))

    @deltav.setter
    def deltav(self, deltav):

        if self.escapeProbGeom == 'LVG':
            self._dv = united(self.cloud.dVdr,u.s**-1)
            # deltav is the RADEX line width per pc (pyradex's default
            # length); see the comment above ``_lvg_dvdr_factor``
            self.cloud.dVdr = (uvalue(united(deltav,u.km/u.s/u.pc),u.s**-1) *
                               self._lvg_dvdr_factor)

        else:
            self._dv = united(self.cloud.sigmaNT,u.cm/u.s)

            # DESPOTIC's sphere and slab optical depths use the emitter's
            # total velocity dispersion, sigmaTot^2 = sigmaNT^2 + kT/m_mol,
            # with sigmaNT in cm/s.  Choose sigmaNT such that sigmaTot is
            # the dispersion of a Gaussian with the requested FWHM.
            FWHM = united(deltav,u.km/u.s)
            self.sigmaTot = FWHM/np.sqrt(8.0*np.log(2))
            sigma_thermal_sq = self.sigma_thermal**2
            if self.sigmaTot**2 < sigma_thermal_sq:
                raise ValueError("The requested line width ({0}) is smaller "
                                 "than the thermal line width of {1} at "
                                 "T={2} K ({3})"
                                 .format(FWHM, self.species, self.cloud.Tg,
                                         np.sqrt(sigma_thermal_sq) *
                                         np.sqrt(8*np.log(2))))
            self.cloud.sigmaNT = uvalue(np.sqrt(self.sigmaTot**2 -
                                                sigma_thermal_sq),
                                        u.cm/u.s)

    @property
    def sigma_thermal(self):
        """
        Thermal velocity dispersion of the emitting species, computed the
        same way DESPOTIC does (kT / (molWgt * (m_p + m_e)))
        """
        molwgt = self.cloud.emitters[self.species].data.molWgt
        return np.sqrt(constants.k_B*united(self.cloud.Tg,u.K) /
                       (molwgt*(constants.m_p+constants.m_e))).to(u.km/u.s)

    @property
    def cs(self):
        return np.sqrt(constants.k_B*united(self.cloud.Tg,u.K)/(self.cloud.comp.mu*constants.m_p)).to(u.km/u.s)

    def lineLum(self, **kwargs):
        if 'escapeProbGeom' not in kwargs:
            kwargs['escapeProbGeom'] = self.escapeProbGeom
        # DESPOTIC by default boosts collision rates by a clumping factor
        # sqrt(1 + 0.75 sigmaNT^2/cs^2), which has no RADEX equivalent.
        # Disable it unless explicitly requested.
        kwargs.setdefault('noClump', True)
        return self.cloud.lineLum(self.species, **kwargs)

    @property
    def escapeProbGeom(self):
        return self._epg

    @escapeProbGeom.setter
    def escapeProbGeom(self, escapeProbGeom):
        mdict = self._epgdict
        if escapeProbGeom.lower() not in mdict:
            raise ValueError("Invalid escapeProbGeom, must be one of "+",".join(mdict.values()))
        self._epg = mdict[escapeProbGeom]

    @property
    def density(self):
        d = {'H2':self.cloud.comp.xH2*self.nH,
             'oH2':self.cloud.comp.xoH2*self.nH,
             'pH2':self.cloud.comp.xpH2*self.nH,
             'e':self.cloud.comp.xe*self.nH,
             'H':self.cloud.comp.xHI*self.nH,
             'He':self.cloud.comp.xHe*self.nH,
             'H+':self.cloud.comp.xHplus*self.nH}
        if d['H2'] != 0 and (d['oH2'] != 0 or d['pH2'] != 0):
            # either ortho + para or total H2, not both
            d['H2'] = 0
        if u:
            for k in d:
                d[k] = d[k] * u.cm**-3
        return d

    @property
    def nH(self):
        return self.cloud.nH

    @nH.setter
    def nH(self, nh):
        self.cloud.nH = nh

    @property
    def nH2(self):
        return self.cloud.nH/2.

    @nH2.setter
    def nH2(self, nh2):
        self.nh = nh2*2.

    @property
    def beta(self):
        emitter = self.cloud.emitters[self.species]
        ep = [emitter.escapeProb[upper,lower]
              for (upper,lower) in zip(emitter.data.radUpper,
                                       emitter.data.radLower)]
        return ep

    @density.setter
    def density(self, collider_density):
        collider_densities = defaultdict(lambda: 0)
        for k in collider_density:
            collider_densities[k.upper()] = collider_density[k]

        if 'OH2' in collider_densities:
            if not 'PH2' in collider_densities:
                raise ValueError("If o-H2 density is specified, p-H2 must also be.")
            collider_densities['H2'] = (collider_densities['OH2'] + collider_densities['PH2'])
        elif 'H2' in collider_densities:
            warnings.warn("Using a default ortho-to-para ratio (which "
                          "will only affect species for which independent "
                          "ortho & para collision rates are given)")

            T = self.temperature.value if hasattr(self.temperature,'value') else self.temperature
            if T > 0:
                opr = min(3.0,9.0*np.exp(-170.6/T))
            else:
                opr = 3.0
            fortho = opr/(1+opr)
            collider_densities['OH2'] = collider_densities['H2']*fortho
            collider_densities['PH2'] = collider_densities['H2']*(1-fortho)

        total_density = np.sum([collider_densities[x] * (2 if '2' in x else 1)
                                for x in (['OH2','PH2','H','E','HE','H+'])])
        self.nH = total_density

        self.cloud.comp.xH2 = collider_densities['H2']/self.nH
        self.cloud.comp.xoH2 = (collider_densities['OH2'])/self.nH
        self.cloud.comp.xpH2 = (collider_densities['PH2'])/self.nH

        self.cloud.comp.xe = collider_densities['E']/self.nH
        self.cloud.comp.xHI = collider_densities['H']/self.nH
        self.cloud.comp.xHe = collider_densities['HE']/self.nH
        self.cloud.comp.xHplus = collider_densities['H+']/self.nH

        self.cloud.comp.computeDerived()

    @property
    def temperature(self):
        return self.cloud.Tg

    @property
    def upperlevelpop(self):
        return self.cloud.emitters[self.species].levPop[1:]

    @property
    def lowerlevelpop(self):
        return self.cloud.emitters[self.species].levPop[:-1]

    def get_table(self, **kwargs):

        D = self.lineLum(**kwargs)

        # remap names to match RADEX
        name_mapping = {'upper':'upperlevel',
                        'lower':'lowerlevel',
                        'freq':'frequency',}


        names = D[0].keys()
        T = Table(names=[name_mapping[n]
                         if n in name_mapping
                         else n
                         for n in names],
                  dtype=[type(D[0][k]) for k in names])
    
        for row in D:
            T.add_row([row[k] for k in names])

        T.add_column(Column(name='upperlevelpop',
                            data=self.upperlevelpop,
                            dtype='float'))
        T.add_column(Column(name='lowerlevelpop',
                            data=self.lowerlevelpop,
                            dtype='float'))

        return T
