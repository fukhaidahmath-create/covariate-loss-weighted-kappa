"""Second application: UCI Heart Disease (Cleveland), n = 301.
D = angiographic coronary artery disease (num > 0); T1 = exercise ECG
(ST depression >= 1 mm); T2 = thallium scintigraphy (fixed or reversible
defect); X = age in years. Policies, box, endpoint interval, smoothing values,
folds and seed are those prespecified for the cervical illustration, unchanged.
"""
import sys, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import json, numpy as np, pandas as pd
from scipy.stats import norm, beta, chi2
from scipy.optimize import minimize
import clwk

OUT = sys.argv[2] if len(sys.argv) > 2 else str(ROOT / "new_results_python" / "second_application")
os.makedirs(OUT, exist_ok=True)
d = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "data" / "heart_cleveland_301_extended.csv"))
X, D, T1, T2 = (d[v].values.astype(float) for v in ("X", "D", "T1", "T2"))
n = len(d)
expit = lambda z: 1 / (1 + np.exp(-z)); logit = lambda u: np.log(u / (1 - u))
cage = lambda x, slope=0.025, center=35, c0=0.65: expit(logit(c0) + slope * (x - center))
POL = {"equal": 0.5, "fn_075": 0.75, "age_dependent": cage(X)}
SEED, K, DF = 20261017, 5, 3
res = {}

# ---------------- descriptive ----------------
def cp(k, m):
    return (beta.ppf(.025, k, m - k + 1) if k > 0 else 0.0, beta.ppf(.975, k + 1, m - k) if k < m else 1.0)
desc = {}
for g, lab in ((None, "overall"), (0, "D0"), (1, "D1")):
    m = np.ones(n, bool) if g is None else D == g
    xs = X[m]
    desc[lab] = dict(n=int(m.sum()), age_mean=xs.mean(), age_sd=xs.std(ddof=1), age_median=np.median(xs),
                     q1=np.percentile(xs, 25), q3=np.percentile(xs, 75), T1=int(T1[m].sum()), T2=int(T2[m].sum()),
                     male=int(d.sex_male.values[m].sum()))
res["descriptive"] = desc
cells = pd.crosstab([d.D, d.T1], d.T2)
res["cells"] = {f"{a}{b}{c}": int(cells.loc[(a, b), c]) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
acc = {}
for nm, T in (("T1", T1), ("T2", T2)):
    tp = int(((T == 1) & (D == 1)).sum()); fn = int(((T == 0) & (D == 1)).sum())
    tn = int(((T == 0) & (D == 0)).sum()); fp = int(((T == 1) & (D == 0)).sum())
    acc[nm] = dict(Se=tp / (tp + fn), Se_ci=cp(tp, tp + fn), Sp=tn / (tn + fp), Sp_ci=cp(tn, tn + fp),
                   PPV=tp / (tp + fp), PPV_ci=cp(tp, tp + fp), NPV=tn / (tn + fn), NPV_ci=cp(tn, tn + fn), FN=fn, FP=fp)
res["accuracy"] = acc
# McNemar-type paired comparisons of Se and Sp (exact binomial on discordant pairs)
from scipy.stats import binomtest
for lab, m in (("Se", D == 1), ("Sp", D == 0)):
    b10 = int(((T1 == 1) & (T2 == 0) & m).sum()); b01 = int(((T1 == 0) & (T2 == 1) & m).sum())
    res[f"mcnemar_{lab}"] = dict(T1only=b10, T2only=b01, p=binomtest(b10, b10 + b01).pvalue)

# ---------------- informativeness of age ----------------
z = (X - X.mean()) / X.std()
def mlfit(y, Z):
    Zm = np.c_[np.ones(n), Z] if Z is not None else np.ones((n, 1))
    r = minimize(lambda b: -np.sum(y * (Zm @ b) - np.logaddexp(0, Zm @ b)), np.zeros(Zm.shape[1]), method="BFGS",
                 options=dict(gtol=1e-10))
    return -r.fun, r.x
nu = clwk.crossfit(X, D, T1, T2, K=K, seed=SEED, model="spline", df=DF)
nu0 = clwk.crossfit(X, D, T1, T2, K=K, seed=SEED, model="intercept", fold=nu["fold"])
info = {}
for nm, y, ph, p0 in (("D", D, nu["p"], nu0["p"]), ("T1", T1, nu["q1"], nu0["q1"]), ("T2", T2, nu["q2"], nu0["q2"])):
    l0, _ = mlfit(y, None); l1, b = mlfit(y, z); l3, _ = mlfit(y, np.c_[z, z ** 2, z ** 3])
    ll = lambda f: -np.mean(y * np.log(f) + (1 - y) * np.log(1 - f))
    info[nm] = dict(p_lin=chi2.sf(2 * (l1 - l0), 1), p_cub=chi2.sf(2 * (l3 - l0), 3), OR10=np.exp(b[1] / X.std() * 10),
                    brier_spline=np.mean((y - ph) ** 2), brier_int=np.mean((y - p0) ** 2), logloss_spline=ll(ph), logloss_int=ll(p0),
                    obs=y.mean(), pred=ph.mean())
res["age_information"] = info
res["folds"] = nu["folds"]

# ---------------- primary estimates ----------------
prim = {k: clwk.fixed_policy(D, T1, T2, nu, c) for k, c in POL.items()}
agefree = {k: clwk.fixed_policy(D, T1, T2, nu0, c) for k, c in POL.items()}
bench = clwk.regression_benchmark(X, D, T1, T2, POL)
drop = lambda r: {a: b for a, b in r.items() if a != "phi_delta"}
res["primary"] = {k: drop(v) for k, v in prim.items()}
res["age_free"] = {k: drop(v) for k, v in agefree.items()}
res["benchmark"] = bench
res["marginal_wk"] = {k: dict(k1=clwk.marginal_weighted_kappa(D, T1, c), k2=clwk.marginal_weighted_kappa(D, T2, c))
                      for k, c in (("equal", 0.5), ("fn_075", 0.75))}
for k in res["marginal_wk"]:
    res["marginal_wk"][k]["delta"] = res["marginal_wk"][k]["k1"] - res["marginal_wk"][k]["k2"]
# covariance decomposition: marginal covariance = conditional + between-age part
Cm1 = np.mean((D - D.mean()) * (T1 - T1.mean())); Cm2 = np.mean((D - D.mean()) * (T2 - T2.mean()))
res["cov_decomposition"] = dict(C1=prim["equal"]["C1"], C2=prim["equal"]["C2"], Cmarg1=Cm1, Cmarg2=Cm2,
                                between1=Cm1 - prim["equal"]["C1"], between2=Cm2 - prim["equal"]["C2"])
res["mean_c_age"] = float(POL["age_dependent"].mean()); res["range_c_age"] = (float(POL["age_dependent"].min()), float(POL["age_dependent"].max()))
res["const_at_mean"] = drop(clwk.fixed_policy(D, T1, T2, nu, POL["age_dependent"].mean()))

# ---------------- robust analyses ----------------
iut = clwk.endpoint_iut(D, T1, T2, nu, 0.10, 0.90)
res["iut"] = {a: (float(b) if not isinstance(b, (bool, np.bool_)) else bool(b)) for a, b in iut.items()}
env = clwk.envelope(D, T1, T2, nu, 0.40, 0.90)
res["box"] = dict(lower=env["lower"], upper=env["upper"], minR1=env["minR1"], minR2=env["minR2"])
res["dominance"] = clwk.robust_two_direction(env)
band = clwk.multiplier_band(D, T1, T2, nu)
res["band_critical"] = band["critical"]
pd.DataFrame({k: band[k] for k in ("grid", "delta", "se", "pw_low", "pw_high", "sim_low", "sim_high")}).to_csv(f"{OUT}/constant_c_curve_band.csv", index=False)
sgn = np.sign(band["delta"])
res["band_excludes_zero_from"] = float(band["grid"][np.argmax((band["sim_high"] < 0))]) if np.any(band["sim_high"] < 0) else None
res["band_all_below_zero"] = bool(np.all(band["sim_high"] < 0))
res["pointwise_all_below_zero"] = bool(np.all(band["pw_high"] < 0))
# fine constant-c curve for the crossing point
cg = np.linspace(0.0, 1.0, 1001)
dl = np.array([clwk.fixed_policy(D, T1, T2, nu, c)["delta"] for c in cg[1:-1]])
res["delta_range_const"] = (float(dl.min()), float(dl.max()), float(cg[1:-1][dl.argmin()]), float(cg[1:-1][dl.argmax()]))
res["sign_changes_const"] = int(np.sum(np.diff(np.sign(dl)) != 0))

# ---------------- sensitivity analyses ----------------
sens = []
def add(group, label, r):
    sens.append(dict(group=group, label=label, delta=r["delta"], se=r["se_delta"], lo=r["ci_low"], hi=r["ci_high"], p=r["p"]))
for dfv in (1, 2, 3, 4, 5):
    nn = clwk.crossfit(X, D, T1, T2, K=K, seed=SEED, model="spline", df=dfv, fold=nu["fold"])
    add("nuisance basis", f"natural spline, {dfv} df", clwk.fixed_policy(D, T1, T2, nn, POL["age_dependent"]))
nn = clwk.crossfit(X, D, T1, T2, K=10, seed=SEED, model="spline", df=DF)
add("cross-fitting", "K = 10 folds", clwk.fixed_policy(D, T1, T2, nn, POL["age_dependent"]))
seeds = [SEED + 1000 * i for i in range(1, 51)]
dd = []
for sd in seeds:
    nn = clwk.crossfit(X, D, T1, T2, K=K, seed=sd, model="spline", df=DF)
    dd.append(clwk.fixed_policy(D, T1, T2, nn, POL["age_dependent"])["delta"])
res["seed_sensitivity"] = dict(n_seeds=len(seeds), min=float(np.min(dd)), max=float(np.max(dd)), sd=float(np.std(dd, ddof=1)), median=float(np.median(dd)))
for sl in (0.0, 0.0125, 0.05):
    add("policy slope", f"slope {sl}", clwk.fixed_policy(D, T1, T2, nu, cage(X, slope=sl)))
for ce in (45, 55):
    add("policy centre", f"centre {ce} y", clwk.fixed_policy(D, T1, T2, nu, cage(X, center=ce)))
for c0 in (0.55, 0.75):
    add("policy level", f"c(35) = {c0}", clwk.fixed_policy(D, T1, T2, nu, cage(X, c0=c0)))
# alternative exercise-ECG definition
T1b = d.T1_flat_down.values.astype(float)
nub = clwk.crossfit(X, D, T1b, T2, K=K, seed=SEED, model="spline", df=DF)
add("test definition", "exercise ECG: >=1 mm with flat/downsloping ST", clwk.fixed_policy(D, T1b, T2, nub, POL["age_dependent"]))
res["sensitivity"] = sens
# box-limit sensitivity
boxes = []
for (Lb, Ub) in ((0.40, 0.90), (0.30, 0.90), (0.50, 0.90), (0.40, 0.80), (0.25, 0.75), (0.50, 0.95), (0.10, 0.90)):
    e = clwk.envelope(D, T1, T2, nu, Lb, Ub)
    rr = clwk.robust_two_direction(e)
    boxes.append(dict(L=Lb, U=Ub, lower=e["lower"], upper=e["upper"], minR1=e["minR1"], minR2=e["minR2"],
                      cert_T1=any(r["reject"] for r in rr if r["direction"] == "T1_over_T2"),
                      cert_T2=any(r["reject"] for r in rr if r["direction"] == "T2_over_T1"),
                      max_ucb=max(r["bound"] for r in rr if r["direction"] == "T2_over_T1"),
                      min_ucb=min(r["bound"] for r in rr if r["direction"] == "T2_over_T1")))
res["box_sensitivity"] = boxes
# age-dependent box: L(x), U(x) = age policy -/+ 0.15 (clipped)
ca = POL["age_dependent"]
e = clwk.envelope(D, T1, T2, nu, np.clip(ca - 0.15, 0, 1), np.clip(ca + 0.15, 0, 1))
rr = clwk.robust_two_direction(e)
res["box_agebanded"] = dict(lower=e["lower"], upper=e["upper"], cert_T2=any(r["reject"] for r in rr if r["direction"] == "T2_over_T1"),
                            rows=rr)
# observed-loss contrast by policy
res["Lambda"] = {k: dict(L=v["loss_diff"], se=v["se_loss_diff"], lo=v["loss_ci_low"], hi=v["loss_ci_high"], p=v["p_loss"]) for k, v in prim.items()}

def conv(o):
    if isinstance(o, dict): return {k: conv(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [conv(v) for v in o]
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    if isinstance(o, np.ndarray): return conv(o.tolist())
    return o
json.dump(conv(res), open(f"{OUT}/heart_results.json", "w"), indent=1)
pd.DataFrame({"X": X, "D": D, "T1": T1, "T2": T2, "fold": nu["fold"], "p_hat": nu["p"], "q1_hat": nu["q1"], "q2_hat": nu["q2"]}).to_csv(f"{OUT}/heart_out_of_fold_predictions.csv", index=False)
print(json.dumps(conv({k: res[k] for k in ("accuracy", "age_information", "primary", "age_free", "benchmark", "marginal_wk", "cov_decomposition", "iut", "box", "dominance", "band_critical", "band_excludes_zero_from", "delta_range_const", "sign_changes_const", "seed_sensitivity", "box_sensitivity", "box_agebanded", "Lambda", "mcnemar_Se", "mcnemar_Sp", "const_at_mean", "mean_c_age", "range_c_age")}), indent=1)[:20000])
for s_ in sens: print(s_)
