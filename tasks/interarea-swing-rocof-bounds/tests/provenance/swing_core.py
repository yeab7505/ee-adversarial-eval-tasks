"""Shared model and search routines for the ten-area swing networks (authoring provenance).

Model (per system): n areas with inertia M_i (MW s^2/rad), tie lines l = (i, j) with synchronising
coefficient K_l (MW/rad), uniform damping per unit inertia alpha (1/s):
    M d2(delta)/dt2 + alpha M d(delta)/dt + L(K) delta = P(t),
L(K) the weighted Laplacian of the ties. Frequency deviation f_i = (1/2pi) d(delta_i)/dt (Hz).

Probing transfer function (mHz per MW) from a power modulation at area a to the PMU at area b:
    G(F) = 1e3 * (s / 2pi) * [ (s^2 + alpha s) M + L(K) ]^{-1}_{ba},   s = j 2 pi F.
With phi_r the M-normalised modes (eigenvalues lam_r of M^-1/2 L M^-1/2), G = 1e3 (s/2pi) sum_r
phi_r(a) phi_r(b) / (s^2 + alpha s + lam_r). The scan therefore fixes the n - 1 nonzero lam_r and the
products phi_r(a) phi_r(b), and nothing else.

Windowed RoCoF after a step loss dP (MW) at area c at t = 0:
    R_i(t) = (f_i(t) - f_i(t - T_W)) / T_W  (Hz/s),  peak P_i = max |R_i(t_k)| over the report times.
"""
import numpy as np
from scipy.optimize import linprog

N_AREAS = 10
N_TIES = 17
ALPHA = 0.25                                   # 1/s
K_RANGE = (40.0, 40000.0)                      # stated range of every K_l (MW/rad)
K_TRUE = (400.0, 4000.0)
M_TRUE = (80.0, 800.0)
FREQ = np.round(np.arange(0.05, 2.5 + 1e-9, 0.005), 6)     # Hz, 491 points
ERR_REL, ERR_ABS = 0.003, 2e-5                 # mHz/MW
T_W = 0.5
TIMES = np.round(np.arange(0.5, 3.0 + 1e-9, 0.01), 6)     # 251 report times (s)
M_REF, K_REF = 100.0, 1000.0


# ---------------------------------------------------------------- model
def laplacian(K, edges, n):
    L = np.zeros((n, n))
    for k, (i, j) in zip(K, edges):
        L[i, i] += k; L[j, j] += k; L[i, j] -= k; L[j, i] -= k
    return L


def modal(K, M, edges):
    n = len(M)
    s = 1.0 / np.sqrt(M)
    lam, U = np.linalg.eigh(laplacian(K, edges, n) * np.outer(s, s))
    lam[0] = 0.0
    return lam, U * s[:, None]


def transfer(K, M, edges, a, b, F=FREQ, alpha=ALPHA):
    lam, Phi = modal(K, M, edges)
    s = 2j * np.pi * np.asarray(F)
    rho = Phi[a] * Phi[b]
    return 1e3 * s / (2 * np.pi) * ((rho[None, :]) / (s[:, None] ** 2 + alpha * s[:, None] + lam[None, :])).sum(1)


def transfer_direct(K, M, edges, a, b, F=FREQ, alpha=ALPHA):
    n = len(M)
    L = laplacian(K, edges, n)
    out = np.empty(len(F), complex)
    for k, f in enumerate(F):
        s = 2j * np.pi * f
        Y = (s * s + alpha * s) * np.diag(M) + L
        out[k] = 1e3 * s / (2 * np.pi) * np.linalg.solve(Y, np.eye(n)[a])[b]
    return out


def freq_dev(K, M, edges, c, dP, t, alpha=ALPHA):
    lam, Phi = modal(K, M, edges)
    t = np.asarray(t, float)
    out = np.outer(Phi[:, 0], -dP * Phi[c, 0] * (1 - np.exp(-alpha * t)) / alpha)
    for r in range(1, len(M)):
        wd = np.sqrt(lam[r] - alpha ** 2 / 4)
        out += np.outer(Phi[:, r], -dP * Phi[c, r] * np.exp(-alpha * t / 2) * np.sin(wd * t) / wd)
    return out / (2 * np.pi)


def rocof_peaks(K, M, edges, c, dP, times=TIMES, tw=T_W, alpha=ALPHA):
    R = (freq_dev(K, M, edges, c, dP, times, alpha) - freq_dev(K, M, edges, c, dP, times - tw, alpha)) / tw
    return np.abs(R).max(1)


def norm_err(K, M, edges, a, b, meas, F=FREQ):
    G = transfer(K, M, edges, a, b, F)
    return np.abs(meas - G) / (ERR_REL * np.abs(meas) + ERR_ABS)


# ---------------------------------------------------------------- modal-data census (batched LM)
class Census:
    """Batched Levenberg-Marquardt fit of the modal data (n - 1 nonzero eigenvalues of
    M^-1/2 L M^-1/2 and the products u_r(a) u_r(b) of its orthonormal eigenvectors) over log K, from
    random starts. Starts that stall (residual above 0.02 after 120 iterations or above 0.005 after
    300) are dropped; a start counts as an exact fit when its residual is below 1e-9."""

    def __init__(self, M, edges, a, b):
        self.n, self.edges, self.E = len(M), list(edges), len(edges)
        m = np.asarray(M) / M_REF
        W = np.zeros((self.E, self.n))
        for e, (i, j) in enumerate(self.edges):
            W[e, i], W[e, j] = 1.0, -1.0
        self.Wm = W / np.sqrt(m)[None, :]
        self.a, self.b = a, b

    def feats(self, g):
        lam, U = np.linalg.eigh(np.einsum('ei,...e,ej->...ij', self.Wm, g, self.Wm))
        return np.concatenate([lam[..., 1:], U[..., self.a, 1:] * U[..., self.b, 1:]], axis=-1)

    def rj(self, z, t, wp=10.0):
        n = self.n
        g = np.exp(z)
        lam, U = np.linalg.eigh(np.matmul(self.Wm.T[None] * g[:, None, :], self.Wm[None]))
        Bm = np.matmul(self.Wm[None], U)
        D = lam[:, :, None] - lam[:, None, :]
        idx = np.arange(n)
        D[:, idx, idx] = np.inf
        Ct = np.transpose(1.0 / D, (0, 2, 1))
        pa, pb = U[:, self.a, :], U[:, self.b, :]
        da = np.matmul(Bm * pa[:, None, :], Ct) * Bm
        db = np.matmul(Bm * pb[:, None, :], Ct) * Bm
        wl = 1.0 / t[:n - 1]
        r = np.concatenate([wl * (lam[:, 1:] - t[:n - 1]), wp * (pa[:, 1:] * pb[:, 1:] - t[n - 1:])], axis=1)
        J = np.concatenate([wl[None, None, :] * Bm[:, :, 1:] ** 2,
                            wp * (da * pb[:, None, :] + pa[:, None, :] * db)[:, :, 1:]], axis=2)
        return r, np.transpose(J, (0, 2, 1)) * g[:, None, :]

    def lm(self, t, z0, iters=500, tol=1e-10):
        z = z0.copy()
        B = len(z)
        mu = np.full(B, 1e-2)
        r, J = self.rj(z, t)
        f = np.sum(r * r, 1)
        active = np.isfinite(f)
        f[~active] = np.inf
        eye = np.eye(self.E)[None]
        for it in range(iters):
            if it in (120, 300):
                active &= f < (0.02 if it == 120 else 0.005) ** 2
            ia = np.where(active & (f > tol ** 2))[0]
            if len(ia) == 0:
                break
            Ja, ra = J[ia], r[ia]
            JaT = np.transpose(Ja, (0, 2, 1))
            H = np.matmul(JaT, Ja)
            gr = np.matmul(JaT, ra[:, :, None])[:, :, 0]
            dg = np.einsum('bii->bi', H)
            Hd = H + (mu[ia][:, None] * (dg + 1e-9))[:, :, None] * eye
            try:
                step = -np.linalg.solve(Hd, gr[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError:
                step = np.zeros_like(gr)
                for q in range(len(ia)):
                    step[q] = -np.linalg.lstsq(Hd[q], gr[q], rcond=None)[0]
            zn = np.clip(z[ia] + np.clip(step, -1.0, 1.0), -8.0, 8.0)
            rn, Jn = self.rj(zn, t)
            fn = np.sum(rn * rn, 1)
            ok = np.isfinite(fn) & (fn < f[ia])
            gd = ia[ok]
            z[gd], r[gd], J[gd], f[gd] = zn[ok], rn[ok], Jn[ok], fn[ok]
            mu[gd] = np.maximum(mu[gd] / 4, 1e-12)
            bd = ia[~ok]
            mu[bd] *= 8
            active[bd[mu[bd] > 1e8]] = False
        return z, np.sqrt(f)

    def run(self, t, nst, rng, zlo, zhi, sols=None, hits=None, batch=1000):
        """Random log-uniform starts; returns (sols, hits) with hits[k] = starts ending at sols[k]."""
        sols = [] if sols is None else sols
        hits = [] if hits is None else hits
        done = 0
        while done < nst:
            B = min(batch, nst - done)
            z, res = self.lm(t, rng.uniform(zlo, zhi, (B, self.E)))
            for k in np.where(res < 1e-9)[0]:
                for q, s in enumerate(sols):
                    if np.max(np.abs(s - z[k])) < 1e-5:
                        hits[q] += 1
                        break
                else:
                    sols.append(z[k].copy())
                    hits.append(1)
            done += B
        return sols, hits


# ---------------------------------------------------------------- pushing an extreme inside one part
def _jac_logK(K, M, edges, a, b, F=FREQ, alpha=ALPHA):
    n = len(M)
    L = laplacian(K, edges, n)
    G = np.empty(len(F), complex)
    J = np.empty((len(F), len(K)), complex)
    for k, f in enumerate(F):
        s = 2j * np.pi * f
        Y = (s * s + alpha * s) * np.diag(M) + L
        Yi = np.linalg.inv(Y)
        xa, xb = Yi[:, a], Yi[:, b]
        G[k] = 1e3 * s / (2 * np.pi) * xa[b]
        for e, (i, j) in enumerate(edges):
            J[k, e] = -1e3 * s / (2 * np.pi) * (xb[i] - xb[j]) * (xa[i] - xa[j]) * K[e]
    return G, J


def push(K0, M, edges, a, b, meas, quant, sign, rounds=12, trust=0.05, margin=0.9995, ndir=32):
    """Move inside the feasible part around K0 to increase sign * quant(K). Sequential LP in log K
    with each disc |meas - G| <= tau replaced by its inscribed polygon of ndir sides; every step is
    checked with the exact discs and the open coefficient range, and halved up to three times."""
    tau = (ERR_REL * np.abs(meas) + ERR_ABS) * margin
    th = np.linspace(0, 2 * np.pi, ndir, endpoint=False)
    dirs = np.stack([np.cos(th), np.sin(th)], 1)
    z = np.log(K0)
    best = z.copy()
    bestv = sign * quant(np.exp(z))
    if norm_err(np.exp(z), M, edges, a, b, meas).max() > margin:
        return np.exp(z), sign * bestv, False
    for _ in range(rounds):
        K = np.exp(z)
        G, J = _jac_logK(K, M, edges, a, b)
        h = 1e-5
        q0 = sign * quant(K)
        gq = np.array([(sign * quant(np.exp(z + h * np.eye(len(z))[e])) - q0) / h for e in range(len(z))])
        # constraints: d . (G + J dz - meas) <= tau  for each direction d (polygon inner side)
        res = G - meas
        Ar = dirs[:, 0][:, None, None] * J.real[None] + dirs[:, 1][:, None, None] * J.imag[None]
        br = tau[None, :] * np.cos(np.pi / ndir) - (dirs[:, 0][:, None] * res.real[None] + dirs[:, 1][:, None] * res.imag[None])
        A_ub = Ar.reshape(-1, len(z))
        b_ub = br.reshape(-1)
        ok = False
        for tr in (trust, trust / 4, trust / 16):
            lp = linprog(-gq, A_ub=A_ub, b_ub=b_ub, bounds=[(-tr, tr)] * len(z), method="highs")
            if lp.status != 0:
                continue
            for frac in (1.0, 0.5, 0.25, 0.125):
                zn = z + frac * lp.x
                Kn = np.exp(zn)
                if np.any(Kn <= K_RANGE[0]) or np.any(Kn >= K_RANGE[1]):
                    continue
                if norm_err(Kn, M, edges, a, b, meas).max() <= margin:
                    v = sign * quant(Kn)
                    if v > bestv:
                        z, best, bestv, ok = zn, zn.copy(), v, True
                    break
            if ok:
                break
        if not ok:
            break
    return np.exp(best), sign * bestv, True
