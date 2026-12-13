"""
A minimal, independent escape-probability level population solver used to
benchmark RADEX and DESPOTIC.

It reads a LAMDA file directly and solves statistical equilibrium

    sum_j (C_ji + R_ji) x_j = x_i sum_j (C_ij + R_ij)

with radiative rates A_ul beta (1 + n_bg) and stimulated absorption
A_ul (g_u/g_l) n_bg beta, where n_bg is the photon occupation number of the
background (a blackbody at ``tbg``) and the line optical depth uses RADEX's
definition

    tau = A_ul lambda^3 / (8 pi) * (N / (1.0645 dV)) * (x_l g_u/g_l - x_u).

The escape probability ``beta(tau)`` is a user-supplied function, so the same
solver can reproduce either RADEX's or DESPOTIC's approximation.
"""
import numpy as np

h = 6.62607015e-27
kB = 1.380649e-16
c = 2.99792458e10


def read_lamda(filename):
    lines = [L for L in open(filename) if not L.startswith('!')]
    ii = 2  # skip molecule name and weight
    nlev = int(lines[ii]); ii += 1
    E, g = [], []
    for kk in range(nlev):
        p = lines[ii+kk].split()
        E.append(float(p[1]))
        g.append(float(p[2]))
    ii += nlev
    nline = int(lines[ii]); ii += 1
    up, lo, A, nu = [], [], [], []
    for kk in range(nline):
        p = lines[ii+kk].split()
        up.append(int(p[1])-1)
        lo.append(int(p[2])-1)
        A.append(float(p[3]))
        nu.append(float(p[4])*1e9)
    ii += nline
    npart = int(lines[ii]); ii += 1
    partners = {}
    for _ in range(npart):
        # LAMDA partner codes: 1=H2 2=pH2 3=oH2 4=e 5=H 6=He 7=H+
        code = int(lines[ii].split()[0]); ii += 1
        ntr = int(lines[ii]); ii += 1
        ntemp = int(lines[ii]); ii += 1
        temps = np.array(lines[ii].split(), float); ii += 1
        cu, cl, K = [], [], []
        for kk in range(ntr):
            p = lines[ii+kk].split()
            cu.append(int(p[1])-1)
            cl.append(int(p[2])-1)
            K.append([float(x) for x in p[3:3+ntemp]])
        ii += ntr
        partners[code] = (temps, np.array(cu), np.array(cl), np.array(K))
    return dict(E=np.array(E)*h*c/kB, g=np.array(g), up=np.array(up),
                lo=np.array(lo), A=np.array(A), nu=np.array(nu),
                partners=partners)


def beta_lvg_radex(tau):
    """RADEX's LVG escape probability (matrix.f, method=2), with |taur| fix"""
    taur = np.asarray(tau, dtype=float) / 2.0
    beta = np.ones_like(taur)
    mid = (np.abs(taur) >= 0.01) & (np.abs(taur) < 7)
    beta[mid] = 2.0*(1.0 - np.exp(-2.34*taur[mid]))/(4.68*taur[mid])
    big = np.abs(taur) >= 7
    beta[big] = 2.0/(np.abs(taur[big])*4.0 *
                     np.sqrt(np.log(np.abs(taur[big])/np.sqrt(np.pi))))
    return beta


def beta_lvg_exact(tau):
    """
    (1 - exp(-1.17 tau)) / (1.17 tau) for all tau: RADEX's intermediate-tau
    formula, which is DESPOTIC's LVG formula with tau_D = 1.17 tau_RADEX
    """
    t = 1.17*np.asarray(tau, dtype=float)
    small = np.abs(t) < 1e-6
    tsafe = np.where(small, 1.0, t)
    return np.abs(np.where(small, 1 - t/2, -np.expm1(-tsafe)/tsafe))


def solve(data, tkin, densities, column, deltav, beta=beta_lvg_exact,
          tbg=2.73, interp='linear', maxiter=10000, tol=1e-10, damping=0.5):
    """
    Parameters
    ----------
    data : dict
        output of `read_lamda`
    tkin : float
        kinetic temperature [K]
    densities : dict
        {LAMDA partner code: density [cm^-3]}, e.g. {2: 1e4} for pH2
    column : float
        molecular column density [cm^-2]
    deltav : float
        FWHM [km/s]
    beta : function
        escape probability as a function of (RADEX-normalized) tau
    interp : 'linear' or 'log'
        interpolation of the collision rates in temperature: RADEX uses
        linear, DESPOTIC log-log

    Returns
    -------
    pops, tex, tau, niter
    """
    E, g, up, lo, A, nu = (data[k] for k in ('E', 'g', 'up', 'lo', 'A', 'nu'))
    nlev = len(E)

    C = np.zeros((nlev, nlev))  # C[u, l]: rate coefficient * density, u->l
    for code, dens in densities.items():
        if dens == 0:
            continue
        temps, cu, cl, K = data['partners'][code]
        if interp == 'log':
            k = np.exp([np.interp(np.log(tkin), np.log(temps), np.log(row))
                        for row in K])
        else:
            k = np.array([np.interp(tkin, temps, row) for row in K])
        C[cu, cl] += k * dens
        C[cl, cu] += k * dens * g[cu] / g[cl] * np.exp(-(E[cu]-E[cl])/tkin)

    nbg = 1/np.expm1(h*nu/(kB*tbg)) if tbg > 0 else np.zeros_like(nu)
    cddv = column / (1.0645 * deltav * 1e5)

    x = g*np.exp(-E/tkin)
    x /= x.sum()
    for niter in range(maxiter):
        tau = (c/nu)**3 * A / (8*np.pi) * cddv * (x[lo]*g[up]/g[lo] - x[up])
        b = beta(tau)
        M = C.T.copy()  # M[i, j]: rate into i from j
        M[lo, up] += A * b * (1 + nbg)
        M[up, lo] += A * g[up] / g[lo] * nbg * b
        M -= np.diag(M.sum(axis=0))
        M[-1, :] = 1
        rhs = np.zeros(nlev)
        rhs[-1] = 1
        xnew = np.linalg.solve(M, rhs)
        significant = xnew > 1e-12
        if np.all(np.abs(xnew - x)[significant] / xnew[significant] < tol):
            x = xnew
            break
        x = damping*x + (1-damping)*xnew

    tau = (c/nu)**3 * A / (8*np.pi) * cddv * (x[lo]*g[up]/g[lo] - x[up])
    tex = h*nu/kB/np.log(x[lo]*g[up]/(x[up]*g[lo]))
    return x, tex, tau, niter
