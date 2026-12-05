"""Supplementary example with a categorical covariate: colorectal cancer data
reported by Roldan-Nofuentes and Regad (2025, Table 9): FIT (T1) and FOBT (T2),
biopsy reference, diabetes status (X = 1 diabetic, 0 non-diabetic), n = 168."""
import sys, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import json, numpy as np, pandas as pd
import clwk
OUT = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "new_results_python" / "additional_sensitivity")
os.makedirs(OUT, exist_ok=True)
# counts: (X, D, T1, T2) -> n ; rows FIT, columns FOBT
cnt = {(1,1,1,1):51,(1,1,1,0):13,(1,1,0,1):1,(1,1,0,0):9,(1,0,1,1):3,(1,0,1,0):1,(1,0,0,1):1,(1,0,0,0):34,
       (0,1,1,1):17,(0,1,1,0):5,(0,1,0,1):0,(0,1,0,0):4,(0,0,1,1):1,(0,0,1,0):0,(0,0,0,1):1,(0,0,0,0):27}
rows = [k for k, v in cnt.items() for _ in range(v)]
d = pd.DataFrame(rows, columns=["X", "D", "T1", "T2"])
d.to_csv(os.path.join(OUT, "crc_diabetes_168_fit_fobt_biopsy.csv"), index=False)  # identical to data/crc_diabetes_168_fit_fobt_biopsy.csv
X, D, T1, T2 = (d[v].values.astype(float) for v in ("X", "D", "T1", "T2"))
n = len(d); print("n", n, "diabetic", int(X.sum()), "D+", int(D.sum()))
for g in (1, 0):
    m = X == g
    print("X=%d n=%d prev=%.3f SeFIT=%.3f SpFIT=%.3f SeFOBT=%.3f SpFOBT=%.3f" % (g, m.sum(), D[m].mean(), T1[m & (D == 1)].mean(), 1 - T1[m & (D == 0)].mean(), T2[m & (D == 1)].mean(), 1 - T2[m & (D == 0)].mean()))
print("overall SeFIT %.3f SpFIT %.3f SeFOBT %.3f SpFOBT %.3f" % (T1[D == 1].mean(), 1 - T1[D == 0].mean(), T2[D == 1].mean(), 1 - T2[D == 0].mean()))
nu = clwk.crossfit(X, D, T1, T2, K=5, seed=20261017, model="factor")
nu0 = clwk.crossfit(X, D, T1, T2, K=5, model="intercept", fold=nu["fold"])
pol = {"equal": 0.5, "fn_075": 0.75, "diabetes_dependent": np.where(X == 1, 0.75, 0.65)}
res = {"primary": {}, "age_free": {}, "marginal": {}}
for k, c in pol.items():
    a = clwk.fixed_policy(D, T1, T2, nu, c); b = clwk.fixed_policy(D, T1, T2, nu0, c)
    res["primary"][k] = {x: a[x] for x in ("kappa1", "kappa2", "delta", "se_delta", "ci_low", "ci_high", "p", "C1", "C2", "loss_diff", "loss_ci_low", "loss_ci_high")}
    res["age_free"][k] = {x: b[x] for x in ("kappa1", "kappa2", "delta", "se_delta", "ci_low", "ci_high", "p")}
for k, c in (("equal", .5), ("fn_075", .75)):
    res["marginal"][k] = dict(k1=clwk.marginal_weighted_kappa(D, T1, c), k2=clwk.marginal_weighted_kappa(D, T2, c))
# stratum-specific (unconditional within stratum) for transparency
res["iut"] = {a: (float(b) if not isinstance(b, (bool, np.bool_)) else bool(b)) for a, b in clwk.endpoint_iut(D, T1, T2, nu, .1, .9).items()}
env = clwk.envelope(D, T1, T2, nu, .4, .9)
res["box"] = dict(lower=env["lower"], upper=env["upper"], minR1=env["minR1"], minR2=env["minR2"])
res["dominance"] = clwk.robust_two_direction(env)
Cm1 = np.mean((D - D.mean()) * (T1 - T1.mean())); Cm2 = np.mean((D - D.mean()) * (T2 - T2.mean()))
res["cov"] = dict(C1=res["primary"]["equal"]["C1"], C2=res["primary"]["equal"]["C2"], Cm1=Cm1, Cm2=Cm2)
cg = np.linspace(0.01, 0.99, 99)
dl = np.array([clwk.fixed_policy(D, T1, T2, nu, c)["delta"] for c in cg])
res["const_range"] = [float(dl.min()), float(dl.max())]
res["sign_change"] = [float(cg[i]) for i in range(len(cg) - 1) if np.sign(dl[i]) != np.sign(dl[i + 1])]
conv = lambda o: json.loads(pd.Series([o]).to_json(orient="values"))[0]
json.dump(conv(res), open(os.path.join(OUT, "crc_results.json"), "w"), indent=1)
print(json.dumps(conv(res), indent=1))
