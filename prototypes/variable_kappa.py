"""1D gas-liquid interfaces of the simple Wertheim model with a density-dependent kappa.

Convention as in the code: f = f_bulk + kappa(rho) |grad rho|^2 (kT units, lengths in nm).
    const:    kappa = k
    inverse:  kappa = k0 / rho
    wertheim: kappa = b^2 f^2 Delta / 12 * X^2 / (2 - X)^2
Parameters are those of examples/wertheim/simple.toml. "Matched" means equal kappa at rho_liquid.
"""
import sys
import numpy as np
from scipy.integrate import cumulative_simpson, trapezoid
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

F, B2, K, B_PHYS, DX = 4, 2190.0, 1e6, 15.0, 10.0


def get_delta(T, dH=-42200., dS=-119.1, salt=0.5, L=6):
    dG = dH - T * (dS + 0.368 * (L - 1) * np.log(salt))
    return 1.6606 * np.exp(-dG / (1.9872036 * T))

def X_of(r, D): return 2 / (1 + np.sqrt(1 + 4 * F * D * r))
def mu_bulk(r, D): return np.log(r) + 2 * B2 * r + F * np.log(X_of(r, D))
def pressure(r, D): return r + B2 * r**2 - 0.5 * F * r * (1 - X_of(r, D))
def d2f(r, D):
    p = 1 - X_of(r, D)
    return (1 - F * p / (1 + p)) / r + 2 * B2

def binodal(D):
    g = np.geomspace(1e-14, 2e-3, 40000)
    s = np.where(np.diff(np.sign(d2f(g, D))))[0]
    s1, s2 = (brentq(d2f, g[i], g[i + 1], args=(D,), xtol=1e-22) for i in s)
    def branches(m):
        h = lambda r: mu_bulk(r, D) - m
        return brentq(h, 1e-30, s1, xtol=1e-30), brentq(h, s2, 1e-2, xtol=1e-18)
    def dP(m):
        a, b = branches(m)
        return pressure(a, D) - pressure(b, D)
    lo, hi = max(mu_bulk(s2, D), mu_bulk(1e-14, D)), mu_bulk(s1, D)
    e = 1e-9 * (hi - lo)
    m = brentq(dP, lo + e, hi - e, xtol=1e-14)
    return (*branches(m), m)

def kappas(D, rl):
    w = lambda r, b: b**2 * F**2 * D / 12 * (X_of(r, D) / (2 - X_of(r, D)))**2
    b_eff = np.sqrt(K / w(rl, 1.0))
    return {"const": lambda r: K + 0 * r,
            "inverse": lambda r: K * rl / r,
            "wertheim": lambda r: w(r, b_eff),
            "wertheim, b=15": lambda r: w(r, B_PHYS)}, b_eff

def profile(kap, D, rg, rl, m0, n=400001):
    """First integral of the Euler-Lagrange equation: kappa rho'^2 = omega(rho)."""
    s = np.linspace(-1, 1, n)
    u = np.log(rg) + (np.log(rl) - np.log(rg)) * (1 + np.tanh(9 * s) / np.tanh(9)) / 2
    r = np.exp(u)
    om = cumulative_simpson((mu_bulk(r, D) - m0) * r, x=u, initial=0)
    closure = abs(om[-1]) / om.max()
    ok = (r > rg * 1.001) & (r < rl * 0.999)
    r, u, om = r[ok], u[ok], om[ok]
    slope = np.sqrt(om / kap(r))
    x = cumulative_simpson(r / slope, x=u, initial=0)
    x -= np.interp(0.5 * (rg + rl), r, x)
    at = lambda q: np.interp(rg + q * (rl - rg), r, x)
    return dict(x=x, r=r, w=at(.9) - at(.1), Lmin=(r / slope).min(), r_at=r[(r / slope).argmin()],
                gamma=2 * trapezoid(np.sqrt(om * kap(r)), r), closure=closure)

def mu_disc(r, kap, D, dx):
    """Exact derivative of the discrete energy sum_faces 0.5(k_i+k_i+1)(drho/dx)^2; no-flux walls."""
    e = 1e-5 * r
    kr, dk = kap(r), (kap(r + e) - kap(r - e)) / (2 * e)
    g = np.diff(r) / dx
    kf = 0.5 * (kr[1:] + kr[:-1])
    out = mu_bulk(r, D)
    out[:-1] += -2 * kf * g / dx + 0.5 * dk[:-1] * g**2
    out[1:] += 2 * kf * g / dx + 0.5 * dk[1:] * g**2
    return out

def hessian(r, kap, D, dx):
    n, H = len(r), np.zeros((len(r), len(r)))
    for c in range(3):  # tridiagonal: three coloured complex-step probes
        z = r.astype(complex)
        z[c::3] += 1j * 1e-20 * r[c::3]
        d = np.imag(mu_disc(z, kap, D, dx))
        for j in range(c, n, 3):
            for i in range(max(0, j - 1), min(n, j + 2)):
                H[i, j] = d[i] / (1e-20 * r[j])
    return H

def newton(r, kap, D, dx):
    """Stationary state at fixed mass, i.e. mu uniform; solved in log(rho)."""
    n, mass = len(r), r.sum()
    m = np.mean(mu_disc(r, kap, D, dx))
    for it in range(200):
        res = np.r_[mu_disc(r, kap, D, dx) - m, (r.sum() - mass) / mass]
        if abs(res).max() < 1e-10: return r, m, it
        J = np.zeros((n + 1, n + 1))
        J[:n, :n] = hessian(r, kap, D, dx) * r
        J[:n, n], J[n, :n] = -1, r / mass
        d = np.linalg.solve(J, -res)
        a = min(1, 0.5 / abs(d[:n]).max())
        r, m = r * np.exp(a * d[:n]), m + a * d[n]
    raise RuntimeError(f"Newton not converged, residual {abs(res).max():.2e}")

def ch_operator(M, dx):
    n, Mf = len(M), 0.5 * (M[1:] + M[:-1]) / dx**2
    L = np.zeros((n, n)); i = np.arange(n - 1)
    L[i, i] += Mf; L[i + 1, i + 1] += Mf; L[i, i + 1] -= Mf; L[i + 1, i] -= Mf
    return L

def euler_ok(r0, kap, D, dx, mob, dt, steps=20000):
    rng = np.random.default_rng(1)
    r = r0 * (1 + 1e-4 * rng.standard_normal(len(r0)))
    for _ in range(steps):
        M = mob(r); J = 0.5 * (M[1:] + M[:-1]) * np.diff(mu_disc(r, kap, D, dx)) / dx
        r = r + dt / dx * (np.r_[J, 0] - np.r_[0, J])
        if not np.all(np.isfinite(r)) or r.min() <= 0: return False
    return bool(abs(r / r0 - 1).max() < 1e-2)

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "variable_kappa.png"
    Ts = [305., 300., 290.]
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.5), sharex="col")
    for c, T in enumerate(Ts):
        D = get_delta(T); rg, rl, m0 = binodal(D); ks, b_eff = kappas(D, rl)
        print(f"\nT={T} Delta={D:.3g} rho_g={rg:.3g} rho_l={rl:.3g} p_g={1-X_of(rg,D):.3f} p_l={1-X_of(rl,D):.3f} b_eff={b_eff:.1f} nm")
        print(f"{'kappa':16s}{'k(rl)':>9s}{'k(rg)':>9s}{'w10-90':>8s}{'xi_g':>8s}{'minL_ln':>8s}{'(at rho)':>10s}{'gamma':>10s}{'closure':>9s} | newton_err | dt_max for M=1, M=rho/rl, M~rho X^f ; Euler .9/1.1")
        for name, kap in ks.items():
            q = profile(kap, D, rg, rl, m0)
            xi = np.sqrt(2 * kap(rg) / d2f(rg, D))
            line = f"{name:16s}{kap(rl):9.2g}{kap(rg):9.2g}{q['w']:8.1f}{xi:8.2f}{q['Lmin']:8.2f}{q['r_at']:10.1e}{q['gamma']:10.2e}{q['closure']:9.0e} | "
            ax[0, c].plot(q["x"], q["r"] * 1e4, label=name); ax[1, c].semilogy(q["x"], q["r"])
            xg = (np.arange(120) - 59.5) * DX
            r0 = np.interp(xg, q["x"], q["r"], left=rg, right=rl)
            try:
                r, m, it = newton(r0, kap, D, DX)
                line += f"{abs(np.log(r/r0)).max():.2f} | "
                H = hessian(r, kap, D, DX)
                for mob in (lambda r: 1 + 0 * r, lambda r: r / rl,
                            lambda r: r * X_of(r, D)**F / (rl * X_of(rl, D)**F)):
                    dt = 2 / np.linalg.eigvals(ch_operator(mob(r), DX) @ H).real.max()
                    line += f"{dt:.2e} {euler_ok(r, kap, D, DX, mob, .9*dt)}/{euler_ok(r, kap, D, DX, mob, 1.1*dt)}  "
            except (RuntimeError, np.linalg.LinAlgError) as e:
                line += str(e)
            print(line, flush=True)
        ax[0, c].set_title(f"T = {T:.0f} K"); ax[1, c].set_xlabel("x (nm)"); ax[1, c].set_xlim(-300, 300)
    ax[0, 0].set_ylabel(r"$\rho$ ($10^{-4}$ nm$^{-3}$)"); ax[1, 0].set_ylabel(r"$\rho$ (nm$^{-3}$)")
    ax[0, 0].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(out, dpi=150)
