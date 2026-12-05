"""clwk: Python implementation of the covariate-dependent loss-weighted kappa
methods (cross-fitted orthogonal estimator, paired influence-function inference,
constant-policy endpoint intersection-union test, fixed-smoothing policy-box
dominance tests, finite-grid multiplier band, and the regression-standardized
benchmark).

The implementation mirrors the R program JBS_V13_3_ONE_CLICK_ALL_STAGES.R:
  * fold assignment reproduces R's set.seed(seed); sample(rep(1:K, length.out=n))
    (Mersenne-Twister, R >= 3.6 "Rejection" sampling), so R and Python use the
    same folds for the same seed;
  * nuisance models are logistic regressions on R's splines::ns(X, df) basis
    (training-quantile interior knots, training-range boundary knots, linear
    extrapolation), fitted by Firth's penalized likelihood, which coincides with
    brglm2's mean bias reduction (type = "AS_mean") for the logistic model;
  * predictions are clipped to [1e-7, 1 - 1e-7] as in clip01();
  * Gaussian multipliers reproduce R's rnorm() (inversion) for the same seed.

Dependencies: numpy, scipy.
"""
import numpy as np
from scipy.interpolate import BSpline
from scipy.stats import norm

# ----------------------------------------------------------------------------
# 1. R random-number generator (Mersenne-Twister, Inversion, Rejection)
# ----------------------------------------------------------------------------
class RRNG:
    N, M = 624, 397

    def __init__(self, seed):
        seed = int(seed) & 0xFFFFFFFF
        for _ in range(50):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
        st = []
        for _ in range(625):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
            st.append(seed)
        self.mt = st[1:]
        self.mti = 624  # FixupSeeds(initial = TRUE)

    def _genrand(self):
        N, M, mt = self.N, self.M, self.mt
        if self.mti >= N:
            for kk in range(N - M):
                y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7FFFFFFF)
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ (0x9908B0DF if y & 1 else 0)
            for kk in range(N - M, N - 1):
                y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7FFFFFFF)
                mt[kk] = mt[kk + (M - N)] ^ (y >> 1) ^ (0x9908B0DF if y & 1 else 0)
            y = (mt[N - 1] & 0x80000000) | (mt[0] & 0x7FFFFFFF)
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ (0x9908B0DF if y & 1 else 0)
            self.mti = 0
        y = mt[self.mti]; self.mti += 1
        y ^= (y >> 11)
        y ^= (y << 7) & 0x9D2C5680
        y ^= (y << 15) & 0xEFC60000
        y ^= (y >> 18)
        return (y & 0xFFFFFFFF) * 2.3283064365386963e-10

    def unif_rand(self):
        v = self._genrand()
        i2_32m1 = 2.328306437080797e-10
        if v <= 0.0:
            return 0.5 * i2_32m1
        if 1.0 - v <= 0.0:
            return 1.0 - 0.5 * i2_32m1
        return v

    def _rbits(self, bits):
        v = 0
        for _ in range(0, bits + 1, 16):
            v1 = int(np.floor(self.unif_rand() * 65536))
            v = 65536 * v + v1
        return float(v & ((1 << bits) - 1))

    def unif_index(self, dn):
        if dn <= 0:
            return 0.0
        bits = int(np.ceil(np.log2(dn)))
        while True:
            dv = self._rbits(bits)
            if dn > dv:
                return dv

    def sample_int(self, n, size):
        """R's sample.int(n, size, replace = FALSE); returns 1-based indices."""
        x = list(range(n)); out = []
        for _ in range(size):
            j = int(self.unif_index(n))
            out.append(x[j] + 1)
            n -= 1
            x[j] = x[n]
        return np.array(out)

    def rnorm(self, k):
        BIG = 134217728.0
        u = np.empty(k)
        for i in range(k):
            a = self.unif_rand()
            u[i] = (int(BIG * a) + self.unif_rand()) / BIG
        return norm.ppf(u)


def r_folds(n, K, seed):
    """fold <- {set.seed(seed); sample(rep(seq_len(K), length.out = n))}"""
    base = np.tile(np.arange(1, K + 1), int(np.ceil(n / K)))[:n]
    idx = RRNG(seed).sample_int(n, n)
    return base[idx - 1]


# ----------------------------------------------------------------------------
# 2. Natural cubic spline basis identical to R's splines::ns
# ----------------------------------------------------------------------------
class NS:
    def __init__(self, x, df=3):
        x = np.asarray(x, float)
        self.bk = np.array([x.min(), x.max()])
        nik = df - 1
        probs = np.linspace(0, 1, nik + 2)[1:-1]
        self.ik = np.quantile(x, probs) if nik > 0 else np.array([])
        self.aknots = np.sort(np.r_[np.repeat(self.bk, 4), self.ik])
        nb = len(self.aknots) - 4
        const = self._design(self.bk, deriv=2)[:, 1:]          # drop first (no intercept)
        q, _ = np.linalg.qr(const.T, mode="complete")
        self.Q = q                                             # qr.qty -> Q^T
        self.nb = nb

    def _design(self, x, deriv=0):
        nb = len(self.aknots) - 4
        out = np.empty((len(x), nb))
        for j in range(nb):
            c = np.zeros(nb); c[j] = 1.0
            sp = BSpline(self.aknots, c, 3, extrapolate=True)
            out[:, j] = sp(x, nu=deriv) if deriv else sp(x)
        return out

    def basis(self, x):
        x = np.asarray(x, float)
        B = np.zeros((len(x), self.nb))
        lo, hi = x < self.bk[0], x > self.bk[1]
        ins = ~(lo | hi)
        if ins.any():
            B[ins] = self._design(x[ins], 0)
        for mask, piv in ((lo, self.bk[0]), (hi, self.bk[1])):
            if mask.any():
                v0 = self._design(np.array([piv]), 0)[0]
                v1 = self._design(np.array([piv]), 1)[0]
                B[mask] = v0[None, :] + (x[mask] - piv)[:, None] * v1[None, :]
        B = B[:, 1:]
        return (B @ self.Q)[:, 2:]


# ----------------------------------------------------------------------------
# 3. Firth (Jeffreys-penalized) logistic regression = brglm2 AS_mean (logit)
# ----------------------------------------------------------------------------
def _expit(z):
    return 0.5 * (1.0 + np.tanh(0.5 * z))


def firth_logit(Xd, y, tol=1e-12, maxit=500):
    beta = np.zeros(Xd.shape[1])

    def pen_loglik(b):
        eta = Xd @ b
        mu = _expit(eta)
        w = mu * (1 - mu)
        sign, logdet = np.linalg.slogdet(Xd.T @ (Xd * w[:, None]))
        return np.sum(y * eta - np.logaddexp(0, eta)) + 0.5 * logdet

    cur = pen_loglik(beta)
    for it in range(maxit):
        eta = Xd @ beta
        mu = _expit(eta)
        w = mu * (1 - mu)
        info = Xd.T @ (Xd * w[:, None])
        inv = np.linalg.inv(info)
        hat = np.einsum("ij,jk,ik->i", Xd, inv, Xd) * w
        score = Xd.T @ (y - mu + hat * (0.5 - mu))
        step = inv @ score
        t = 1.0
        while True:
            nb = beta + t * step
            new = pen_loglik(nb)
            if new >= cur - 1e-12 or t < 1e-8:
                break
            t /= 2
        beta, cur = nb, new
        if np.max(np.abs(t * step)) < tol:
            break
    return beta


def ml_logit(Xd, y, tol=1e-12, maxit=200):
    """Unpenalized ML logistic regression (R glm.fit), Newton-Raphson."""
    beta = np.zeros(Xd.shape[1])
    for it in range(maxit):
        eta = Xd @ beta
        mu = _expit(eta)
        w = mu * (1 - mu)
        step = np.linalg.solve(Xd.T @ (Xd * w[:, None]), Xd.T @ (y - mu))
        beta = beta + step
        if np.max(np.abs(step)) < tol:
            break
    return beta, it + 1


def clip01(p, eps=1e-7):
    return np.clip(p, eps, 1 - eps)


def design(model, Xtr, Xte, df):
    if model == "spline":
        b = NS(Xtr, df)
        return (np.c_[np.ones(len(Xtr)), b.basis(Xtr)], np.c_[np.ones(len(Xte)), b.basis(Xte)])
    if model == "linear":
        return np.c_[np.ones(len(Xtr)), Xtr], np.c_[np.ones(len(Xte)), Xte]
    if model == "intercept":
        return np.ones((len(Xtr), 1)), np.ones((len(Xte), 1))
    if model == "factor":   # categorical covariate: intercept + indicators (saturated)
        lev = np.unique(Xtr)[1:]
        return (np.c_[np.ones(len(Xtr)), (Xtr[:, None] == lev[None, :]).astype(float)],
                np.c_[np.ones(len(Xte)), (Xte[:, None] == lev[None, :]).astype(float)])
    raise ValueError(model)


def crossfit(X, D, T1, T2, K=5, seed=20261017, model="spline", df=3, fold=None):
    n = len(X)
    if fold is None:
        fold = r_folds(n, K, seed)
    pred = np.full((n, 3), np.nan)
    info = []
    for k in range(1, K + 1):
        te = fold == k; tr = ~te
        Xtr, Xte = design(model, X[tr], X[te], df)
        row = {"fold": k, "train_n": int(tr.sum()), "validation_n": int(te.sum())}
        for j, y in enumerate((D, T1, T2)):
            b = firth_logit(Xtr, y[tr].astype(float))
            pred[te, j] = clip01(_expit(Xte @ b))
            row[["D", "T1", "T2"][j] + "_train_events"] = int(y[tr].sum())
        info.append(row)
    return dict(p=pred[:, 0], q1=pred[:, 1], q2=pred[:, 2], fold=fold, folds=info)


# ----------------------------------------------------------------------------
# 4. Fixed-policy estimator and paired influence functions
# ----------------------------------------------------------------------------
def fixed_policy(D, T1, T2, nu, c, s=None, alpha=0.05):
    n = len(D)
    s = np.ones(n) if s is None else s
    c = np.broadcast_to(np.asarray(c, float), (n,))
    p, q1, q2 = nu["p"], nu["q1"], nu["q2"]
    a1 = s * (c * D * (1 - T1) + (1 - c) * (1 - D) * T1)
    a2 = s * (c * D * (1 - T2) + (1 - c) * (1 - D) * T2)
    u1 = s * (D - p) * (T1 - q1); u2 = s * (D - p) * (T2 - q2)
    A1, A2, C1, C2 = a1.mean(), a2.mean(), u1.mean(), u2.mean()
    R1, R2 = A1 + C1, A2 + C2
    if min(R1, R2) <= 1e-8:
        raise ValueError("non-positive reference loss")
    k1, k2 = C1 / R1, C2 / R2
    ph1 = (A1 * (u1 - C1) - C1 * (a1 - A1)) / R1 ** 2
    ph2 = (A2 * (u2 - C2) - C2 * (a2 - A2)) / R2 ** 2
    phd = ph1 - ph2
    se = lambda f: f.std(ddof=1) / np.sqrt(n)
    g = np.array([-C1 / R1 ** 2, A1 / R1 ** 2, C2 / R2 ** 2, -A2 / R2 ** 2])
    se_mv = np.sqrt(g @ np.cov(np.c_[a1, u1, a2, u2].T) @ g / n)
    d = k1 - k2; sd = se(phd); z = norm.ppf(1 - alpha / 2)
    L = a1 - a2; seL = se(L - L.mean())
    return dict(n=n, A1=A1, A2=A2, C1=C1, C2=C2, R1=R1, R2=R2, kappa1=k1, kappa2=k2,
                delta=d, se_kappa1=se(ph1), se_kappa2=se(ph2), se_delta=sd, se_delta_mv=se_mv,
                ci_low=d - z * sd, ci_high=d + z * sd, p=2 * norm.sf(abs(d / sd)),
                mean_c=c.mean(), loss_diff=L.mean(), se_loss_diff=seL,
                loss_ci_low=L.mean() - z * seL, loss_ci_high=L.mean() + z * seL,
                p_loss=2 * norm.sf(abs(L.mean() / seL)), phi_delta=phd)


def marginal_weighted_kappa(D, T, c):
    """Conventional marginal-reference weighted kappa (constant c)."""
    p, q = D.mean(), T.mean()
    A = np.mean(c * D * (1 - T) + (1 - c) * (1 - D) * T)
    R = c * p * (1 - q) + (1 - c) * (1 - p) * q
    return 1 - A / R


# ----------------------------------------------------------------------------
# 5. Endpoint intersection-union test for constant policies
# ----------------------------------------------------------------------------
def endpoint_iut(D, T1, T2, nu, cL=0.10, cU=0.90, alpha=0.05):
    e = [fixed_policy(D, T1, T2, nu, cc) for cc in (cL, cU)]
    z = np.array([x["delta"] / x["se_delta"] for x in e])
    p1, p2 = norm.sf(z), norm.cdf(z)
    return dict(delta_L=e[0]["delta"], se_L=e[0]["se_delta"], delta_U=e[1]["delta"],
                se_U=e[1]["se_delta"], p_IUT_T1=p1.max(), p_IUT_T2=p2.max(),
                reject_T1=p1.max() < alpha, reject_T2=p2.max() < alpha)


# ----------------------------------------------------------------------------
# 6. Policy box: sharp plug-in bounds and fixed-smoothing dominance tests
# ----------------------------------------------------------------------------
def envelope(D, T1, T2, nu, L, U, s=None):
    n = len(D)
    s = np.ones(n) if s is None else s
    L = np.broadcast_to(np.asarray(L, float), (n,)); U = np.broadcast_to(np.asarray(U, float), (n,))
    p, q1, q2 = nu["p"], nu["q1"], nu["q2"]
    eD, e1, e2 = D - p, T1 - q1, T2 - q2
    uC1, uC2 = s * eD * e1, s * eD * e2
    C1, C2 = uC1.mean(), uC2.mean()
    v1 = s * ((1 - p) * q1 - q1 * eD + (1 - p) * e1)
    v2 = s * ((1 - p) * q2 - q2 * eD + (1 - p) * e2)
    V1, V2 = v1.mean(), v2.mean()
    h = s * (C1 * (p - q2) - C2 * (p - q1))
    b0 = C1 * V2 - C2 * V1
    d1, d2 = s * (p - q1), s * (p - q2)
    return dict(D=D, s=s, L=L, U=U, p=p, q1=q1, q2=q2, C1=C1, C2=C2, V1=V1, V2=V2,
                phiC1=uC1 - C1, phiC2=uC2 - C2, phiV1=v1 - V1, phiV2=v2 - V2, h=h, b0=b0,
                lower=b0 + np.minimum(L * h, U * h).mean(), upper=b0 + np.maximum(L * h, U * h).mean(),
                minR1=V1 + np.minimum(L * d1, U * d1).mean(), minR2=V2 + np.minimum(L * d2, U * d2).mean(),
                xi=(C1 - C2) * eD + C2 * e1 - C1 * e2)


def smooth_test(env, tau, direction, alpha_each):
    h, L, U, s = env["h"], env["L"], env["U"], env["s"]
    pi = _expit((U - L) * h / tau)
    if direction == "T1_over_T2":     # soft minimum, lower confidence bound
        g = -tau * np.logaddexp(-L * h / tau, -U * h / tau)
        w = L * pi + U * (1 - pi)
    else:                             # soft maximum, upper confidence bound
        g = tau * np.logaddexp(L * h / tau, U * h / tau)
        w = L * (1 - pi) + U * pi
    a1 = np.mean(w * s * (env["p"] - env["q2"])); a2 = np.mean(w * s * (env["p"] - env["q1"]))
    theta = env["b0"] + np.mean(g + w * s * env["xi"])
    phi = ((env["V2"] + a1) * env["phiC1"] - (env["V1"] + a2) * env["phiC2"] + env["C1"] * env["phiV2"]
           - env["C2"] * env["phiV1"] + g - g.mean() + w * s * env["xi"])
    phi = phi - phi.mean()
    se = phi.std(ddof=1) / np.sqrt(len(h))
    zc = norm.ppf(1 - alpha_each)
    eligible = min(env["minR1"], env["minR2"]) > 1e-8
    if direction == "T1_over_T2":
        bound = theta - zc * se; rej = bool(eligible and bound > 0)
    else:
        bound = theta + zc * se; rej = bool(eligible and bound < 0)
    return dict(direction=direction, tau=tau, theta=theta, se=se, bound=bound, reject=rej)


def robust_two_direction(env, taus=(1e-4, 5e-4, 2e-3), alpha=0.05):
    a_each = alpha / (2 * len(taus))
    rows = []
    for t in taus:
        rows.append(smooth_test(env, t, "T1_over_T2", a_each))
        rows.append(smooth_test(env, t, "T2_over_T1", a_each))
    return rows


# ----------------------------------------------------------------------------
# 7. Finite-grid multiplier band for the integrated constant-c contrast
# ----------------------------------------------------------------------------
def multiplier_band(D, T1, T2, nu, grid=None, B=1999, seed=20261017 + 111, alpha=0.05):
    grid = np.round(np.arange(0.05, 0.95 + 1e-9, 0.025), 10) if grid is None else np.asarray(grid)
    n = len(D)
    obj = [fixed_policy(D, T1, T2, nu, cv) for cv in grid]
    mat = np.column_stack([o["phi_delta"] for o in obj])
    sdc = mat.std(axis=0, ddof=1)
    rng = RRNG(seed)
    crit = np.empty(B); block = 250; start = 0
    while start < B:
        m = min(block, B - start)
        noise = rng.rnorm(n * m).reshape(m, n).T          # R fills column-major
        numer = noise.T @ mat
        crit[start:start + m] = np.max(np.abs(numer / (np.sqrt(n) * sdc)), axis=1)
        start += m
    cv = np.quantile(crit, 1 - alpha)                       # R quantile type 7
    dl = np.array([o["delta"] for o in obj]); se = sdc / np.sqrt(n)
    z = norm.ppf(1 - alpha / 2)
    return dict(grid=grid, delta=dl, se=se, pw_low=dl - z * se, pw_high=dl + z * se,
                sim_low=dl - cv * se, sim_high=dl + cv * se, critical=cv)


# ----------------------------------------------------------------------------
# 8. Regression-standardized benchmark with stacked subject-level sandwich
# ----------------------------------------------------------------------------
def regression_benchmark(X, D, T1, T2, policies, s=None, alpha=0.05):
    n = len(X); s = np.ones(n) if s is None else s
    Z = (X - X.mean()) / X.std(ddof=1)
    XD = np.c_[np.ones(n), Z]
    XT = np.c_[np.ones(n), D, Z, D * Z]
    designs, ys = [XD, XT, XT], [D, T1, T2]
    betas = []
    for Xd, y in zip(designs, ys):
        b, it = ml_logit(Xd, y.astype(float))
        if not np.all(np.isfinite(b)) or np.max(np.abs(b)) > 30:
            raise ValueError("regression benchmark not estimable (separation)")
        betas.append(b)
    beta = np.concatenate(betas)
    preds = [_expit(Xd @ b) for Xd, b in zip(designs, betas)]
    S = np.column_stack([Xd * (y - pr)[:, None] for Xd, y, pr in zip(designs, ys, preds)])
    H = np.zeros((len(beta), len(beta))); cut = np.cumsum([0] + [d.shape[1] for d in designs])
    for j in range(3):
        idx = slice(cut[j], cut[j + 1]); pp = preds[j]
        H[idx, idx] = designs[j].T @ (designs[j] * (pp * (1 - pp))[:, None]) / n
    Hinv = np.linalg.inv(H)
    X0 = np.c_[np.ones(n), np.zeros(n), Z, np.zeros(n)]
    X1 = np.c_[np.ones(n), np.ones(n), Z, Z]

    def comp(par, cv):
        bD, b1, b2 = par[0:2], par[2:6], par[6:10]
        p = _expit(XD @ bD)
        t10, t11 = _expit(X0 @ b1), _expit(X1 @ b1)
        t20, t21 = _expit(X0 @ b2), _expit(X1 @ b2)
        a1 = s * (cv * p * (1 - t11) + (1 - cv) * (1 - p) * t10)
        a2 = s * (cv * p * (1 - t21) + (1 - cv) * (1 - p) * t20)
        c1 = s * p * (1 - p) * (t11 - t10); c2 = s * p * (1 - p) * (t21 - t20)
        return np.c_[a1, c1, a2, c2]

    out = {}
    for name, cv in policies.items():
        cv = np.broadcast_to(np.asarray(cv, float), (n,))
        pp = comp(beta, cv); th = pp.mean(axis=0)
        R1, R2 = th[0] + th[1], th[2] + th[3]
        delta = th[1] / R1 - th[3] / R2
        G = np.empty((4, len(beta)))
        for m in range(len(beta)):
            st = 1e-5 * max(1, abs(beta[m]))
            bp, bm = beta.copy(), beta.copy(); bp[m] += st; bm[m] -= st
            G[:, m] = (comp(bp, cv).mean(0) - comp(bm, cv).mean(0)) / (2 * st)
        phi_t = (pp - th) + S @ Hinv.T @ G.T
        grad = np.array([-th[1] / R1 ** 2, th[0] / R1 ** 2, th[3] / R2 ** 2, -th[2] / R2 ** 2])
        phd = phi_t @ grad
        se = phd.std(ddof=1) / np.sqrt(n); z = norm.ppf(1 - alpha / 2)
        out[name] = dict(kappa1=th[1] / R1, kappa2=th[3] / R2, delta=delta, se=se,
                         ci_low=delta - z * se, ci_high=delta + z * se, p=2 * norm.sf(abs(delta / se)))
    return out
