"""Reference of the diffusion cases (test/1D/diff1 and diff2): a converged low-Mach solution of the governing equations.

It runs in the folder of a case. The solver shares no discretisation with MOSE and takes nothing from its flux routine.
It takes the gas data of the case (INPUT/: W, cp, h, mu, k, D_ij), so a difference is not due to the properties, and the
closure from its input.ini (schmidt, prandtl: 0, the default, or a positive value), and integrates

    d(rho Y_k)/dt + d(rho Y_k u)/dx = -dj_k/dx
    j_k = -rho D_k dY_k/dx + Y_k sum_l rho D_l dY_l/dx            (sum_k j_k = 0)
    q   = -kappa dT/dx + sum_k h_k j_k                            (the same j_k as in the species equations)
    D_k = (1 - X_k) / sum_(j /= k) X_j/D_kj  (schmidt = 0)   or  mu/(rho schmidt)
    kappa of Wilke's rule                    (prandtl = 0)   or  mu cp/prandtl,       mu of Wilke's rule

The pressure p(t) is uniform in x. The equation of state and the energy equation give the dilatation

    du/dx = S - (1/p - 1/(rho cp T)) dp/dt,
    S = [-dq/dx + sum_k h_k dj_k/dx] / (rho cp T) - (W/rho) sum_k (dj_k/dx)/W_k

The box is periodic, so the mean of du/dx is zero: this gives dp/dt (the volume is constant, and the pressure is not).
The mean velocity is that of zero momentum.

Space: Fourier pseudo-spectral. Time: adaptive Runge-Kutta 5(4) (scipy). The energy equation enters through du/dx and
dp/dt only, so the conservation of the internal energy is a check of the solution and not a property of the scheme.
"""
import os
import re

import numpy as np
from scipy.integrate import solve_ivp

INPUT = 'INPUT'
RU = 8314.46261815324
L, X0, D0, P0 = 0.05, 25e-3, 2.5e-3, 101325.0
Y_OX, Y_FU = np.array([0., .1, .758, .142]), np.array([.214, 0., .591, .195])
T_OX, T_FU = 1350.0, 320.0


def read_zones(name):
    zones = []
    for line in open(os.path.join(INPUT, name)):
        if line.startswith('ZONE'):
            zones.append([])
        elif zones and line.strip()[:1].isdigit():
            zones[-1].append([float(v) for v in line.split()])
    return [np.array(z) for z in zones]


def deck_value(key):
    """Value of a key of input.ini, 0 (the default of schmidt and prandtl) if it is not there."""
    with open('input.ini') as fh:
        m = re.search(r'(?m)^%s\s*=\s*(\S+)' % key, fh.read())
    return float(m.group(1)) if m else 0.0


class Gas:
    def __init__(self):
        self.Sc, self.Prl = deck_value('schmidt'), deck_value('prandtl')
        with open(os.path.join(INPUT, 'phase.txt')) as fh:
            rows = [l.split() for l in fh.read().splitlines()[1:] if l.strip()]
        self.W = np.array([float(r[1]) for r in rows])
        self.n = len(self.W)
        thermo, transport = read_zones('thermo.dat'), read_zones('transport.dat')
        self.T = thermo[0][:, 0]
        self.cp, self.h = (np.array([z[:, c] for z in thermo]) for c in (1, 2))
        self.mu, self.k = (np.array([z[:, c] for z in transport]) for c in (1, 2))
        if self.Sc <= 0:
            self.dij = np.array([z[:, 1] for z in read_zones('diffusion.dat')])

    def at(self, table, T):
        return np.array([np.interp(T, self.T, row) for row in table])

    def transport(self, T, p, X, rho, cp):
        """Conductivity and diffusion coefficients of the closure of the case."""
        W, n = self.W, self.n
        mu, lam = self.at(self.mu, T), self.at(self.k, T)
        visc = kappa = 0.0
        for i in range(n):
            den = 0.0
            for j in range(n):
                phi = (1 + np.sqrt(mu[i] / mu[j]) * (W[j] / W[i])**0.25)**2 / np.sqrt(8 * (1 + W[i] / W[j]))
                den = den + X[j] * phi
            visc = visc + X[i] * mu[i] / den
            kappa = kappa + X[i] * lam[i] / den
        if self.Prl > 0:
            kappa = visc * cp / self.Prl
        if self.Sc > 0:
            return kappa, np.tile(visc / (rho * self.Sc), (n, 1))
        dij, den, q = self.at(self.dij, T) * P0 / p, np.zeros_like(X), 0
        for i in range(n):
            for j in range(i + 1, n):
                den[i] += X[j] / dij[q]
                den[j] += X[i] / dij[q]
                q += 1
        return kappa, (1 - X) / den


def initial(x, gas):
    f = 1 - np.exp(-(x - X0)**2 / D0**2)
    Y = Y_OX[:, None] + (Y_FU - Y_OX)[:, None] * f
    T = T_OX + (T_FU - T_OX) * f
    return P0 / (RU * (Y / gas.W[:, None]).sum(0) * T) * Y, Y, T


def solve(times, N=128, rtol=1e-8):
    """States at the given times: x, T, Y (species, N), p, e (mean internal energy per unit volume)."""
    gas = Gas()
    x = np.arange(N) * L / N
    U, _, _ = initial(x, gas)
    ik = 2j * np.pi * np.fft.rfftfreq(N, L / N)
    ik[-1] = 0
    ddx = lambda f: np.fft.irfft(ik * np.fft.rfft(f, axis=-1), N, axis=-1)
    inv = np.zeros_like(ik); inv[1:-1] = 1 / ik[1:-1]
    W = gas.W[:, None]

    def state(y):
        U, p = y[:-1].reshape(gas.n, N), y[-1]
        rho = U.sum(0); Y = U / rho; iW = (Y / W).sum(0)
        return U, p, rho, Y, iW, p / (rho * RU * iW)

    def rhs(t, y):
        U, p, rho, Y, iW, T = state(y)
        X = Y / W / iW
        h = gas.at(gas.h, T); cp = (Y * gas.at(gas.cp, T)).sum(0)
        kappa, D = gas.transport(T, p, X, rho, cp)
        F = rho * D * ddx(Y)
        J = F - Y * F.sum(0)
        LY = ddx(J)
        Lh = ddx(kappa * ddx(T) + (h * J).sum(0))
        S = (Lh - (h * LY).sum(0)) / (rho * cp * T) + (LY / W).sum(0) / (rho * iW)
        gp = 1 / p - 1 / (rho * cp * T)               # 1/(gamma p)
        dp = S.mean() / gp.mean()                     # closed box: no net dilatation
        u = np.fft.irfft(inv * np.fft.rfft(S - gp * dp), N)
        u -= (rho * u).sum() / rho.sum()              # no net momentum
        return np.append((LY - ddx(U * u)).ravel(), dp)

    sol = solve_ivp(rhs, (0, max(times)), np.append(U.ravel(), P0), method='RK45',
                    t_eval=times, rtol=rtol, atol=1e-10)
    assert sol.success, sol.message
    out = []
    for c in range(len(times)):
        U, p, rho, Y, iW, T = state(sol.y[:, c])
        e = ((Y * gas.at(gas.h, T)).sum(0) * rho - p).mean()
        out.append(dict(x=x, T=T, Y=Y, p=p, e=e))
    return out


def sample(f, x):
    """Values at x of the periodic function of samples f (last axis), by its Fourier series."""
    N = f.shape[-1]
    c = np.fft.rfft(f, axis=-1) / N
    c[..., 1:-1] *= 2
    phase = np.exp(2j * np.pi * np.outer(np.arange(N // 2 + 1), x) / L)
    return (c @ phase).real
