"""Exact solutions of the 1-D Euler tests (Sod79, Ein91, Tor99, Noh87), in place of ExactPack.

riemann(x, t, x0, left, right, gamma): the Riemann problem of an ideal gas, the states (rho, u, p) on either side of x0
at t = 0 (Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics, 3rd ed., ch. 4: the pressure of the star
region from Newton's method on f_L(p) + f_R(p) + u_R - u_L = 0, then the sampling of sec. 4.5). A vacuum is not
formed in these tests and is refused.

noh(x, t, gamma): the planar Noh problem, gas of density 1 moving at speed 1 toward x = 0 from both sides (Noh 1987):
behind the shock, |x| < (gamma - 1)/2 t, density (gamma + 1)/(gamma - 1), at rest, internal energy 1/2.

Both return a dict of numpy arrays, 'density', 'velocity', 'pressure', 'specific_internal_energy', as ExactPack did.
"""
import numpy as np


def _star(left, right, g):
    rl, ul, pl = left
    rr, ur, pr = right
    al, ar = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    if 2.0 / (g - 1.0) * (al + ar) <= ur - ul:
        raise ValueError("the states form a vacuum")

    def f(p, rk, pk, ak):
        if p > pk:                                   # shock
            A, B = 2.0 / ((g + 1.0) * rk), (g - 1.0) / (g + 1.0) * pk
            q = np.sqrt(A / (p + B))
            return (p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (p + B))
        pr_ = (p / pk) ** ((g - 1.0) / (2.0 * g))    # rarefaction
        return 2.0 * ak / (g - 1.0) * (pr_ - 1.0), pr_ ** (-(g + 1.0) / (g - 1.0)) / (rk * ak)

    p = max(1e-8, 0.5 * (pl + pr) - 0.125 * (ur - ul) * (rl + rr) * (al + ar))
    for _ in range(100):
        fl, dl = f(p, rl, pl, al)
        fr, dr = f(p, rr, pr, ar)
        pn = max(1e-12, p - (fl + fr + ur - ul) / (dl + dr))
        if abs(pn - p) <= 1e-15 * (pn + p):
            p = pn
            break
        p = pn
    fl, _ = f(p, rl, pl, al)
    fr, _ = f(p, rr, pr, ar)
    return p, 0.5 * (ul + ur) + 0.5 * (fr - fl)


def riemann(x, t, x0, left, right, gamma):
    g = gamma
    rl, ul, pl = left
    rr, ur, pr = right
    al, ar = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    ps, us = _star(left, right, g)
    gm, gp = (g - 1.0) / (g + 1.0), 2.0 / (g + 1.0)
    out = {k: np.empty(len(x)) for k in ("density", "velocity", "pressure")}
    for i, xi in enumerate(np.asarray(x, dtype=float)):
        s = (xi - x0) / t
        if s <= us:                                  # left of the contact
            if ps > pl:
                sl = ul - al * np.sqrt((g + 1.0) / (2.0 * g) * ps / pl + (g - 1.0) / (2.0 * g))
                w = (rl, ul, pl) if s <= sl else (rl * (ps / pl + gm) / (gm * ps / pl + 1.0), us, ps)
            else:
                shl, stl = ul - al, us - al * (ps / pl) ** ((g - 1.0) / (2.0 * g))
                if s <= shl:
                    w = (rl, ul, pl)
                elif s >= stl:
                    w = (rl * (ps / pl) ** (1.0 / g), us, ps)
                else:
                    c = gp + gm / al * (ul - s)
                    w = (rl * c ** (2.0 / (g - 1.0)), gp * (al + 0.5 * (g - 1.0) * ul + s),
                         pl * c ** (2.0 * g / (g - 1.0)))
        else:                                        # right of the contact
            if ps > pr:
                sr = ur + ar * np.sqrt((g + 1.0) / (2.0 * g) * ps / pr + (g - 1.0) / (2.0 * g))
                w = (rr, ur, pr) if s >= sr else (rr * (ps / pr + gm) / (gm * ps / pr + 1.0), us, ps)
            else:
                shr, str_ = ur + ar, us + ar * (ps / pr) ** ((g - 1.0) / (2.0 * g))
                if s >= shr:
                    w = (rr, ur, pr)
                elif s <= str_:
                    w = (rr * (ps / pr) ** (1.0 / g), us, ps)
                else:
                    c = gp - gm / ar * (ur - s)
                    w = (rr * c ** (2.0 / (g - 1.0)), gp * (-ar + 0.5 * (g - 1.0) * ur + s),
                         pr * c ** (2.0 * g / (g - 1.0)))
        out["density"][i], out["velocity"][i], out["pressure"][i] = w
    out["specific_internal_energy"] = out["pressure"] / ((g - 1.0) * out["density"])
    return out


def noh(x, t, gamma):
    x = np.asarray(x, dtype=float)
    inside = np.abs(x) < 0.5 * (gamma - 1.0) * t
    rho = np.where(inside, (gamma + 1.0) / (gamma - 1.0), 1.0)
    u = np.where(inside, 0.0, -np.sign(x))
    sie = np.where(inside, 0.5, 0.0)
    return {"density": rho, "velocity": u, "pressure": (gamma - 1.0) * rho * sie, "specific_internal_energy": sie}
