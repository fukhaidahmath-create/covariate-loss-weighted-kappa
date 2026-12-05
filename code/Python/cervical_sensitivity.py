"""Further sensitivity analyses of the cervical illustration (Section 6.7, Table S7)."""
import sys, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import json, numpy as np, pandas as pd
import clwk
OUT = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "new_results_python" / "additional_sensitivity")
os.makedirs(OUT, exist_ok=True)
d = pd.read_csv(ROOT / "data" / "cervical_858_age_biopsy_hinselmann_schiller.csv")
X, D, T1, T2 = (d[v].values.astype(float) for v in ("X", "D", "T1", "T2"))
expit = lambda z: 1 / (1 + np.exp(-z)); logit = lambda u: np.log(u / (1 - u))
cage = lambda x, slope=0.025, center=35, c0=0.65: expit(logit(c0) + slope * (x - center))
nu = clwk.crossfit(X, D, T1, T2, K=5, seed=20261017, model="spline", df=3)
base = clwk.fixed_policy(D, T1, T2, nu, cage(X))
print("base", base["delta"], base["se_delta"])
sens = []
def add(group, label, r):
    sens.append(dict(group=group, label=label, delta=r["delta"], se=r["se_delta"], lo=r["ci_low"], hi=r["ci_high"], p=r["p"]))
add("primary", "age-dependent policy", base)
nn = clwk.crossfit(X, D, T1, T2, K=10, seed=20261017, model="spline", df=3)
add("cross-fitting", "K = 10 folds", clwk.fixed_policy(D, T1, T2, nn, cage(X)))
dd = []
for i in range(1, 51):
    nn = clwk.crossfit(X, D, T1, T2, K=5, seed=20261017 + 1000 * i, model="spline", df=3)
    dd.append(clwk.fixed_policy(D, T1, T2, nn, cage(X))["delta"])
seed = dict(min=min(dd), max=max(dd), sd=float(np.std(dd, ddof=1)), median=float(np.median(dd)))
for sl in (0.0, 0.0125, 0.05):
    add("policy slope", f"slope {sl}", clwk.fixed_policy(D, T1, T2, nu, cage(X, slope=sl)))
for ce in (25, 45):
    add("policy centre", f"centre {ce} y", clwk.fixed_policy(D, T1, T2, nu, cage(X, center=ce)))
for c0 in (0.55, 0.75):
    add("policy level", f"c(35) = {c0}", clwk.fixed_policy(D, T1, T2, nu, cage(X, c0=c0)))
boxes = []
for (Lb, Ub) in ((0.40, 0.90), (0.30, 0.90), (0.50, 0.90), (0.40, 0.80), (0.25, 0.75), (0.50, 0.95), (0.10, 0.90)):
    e = clwk.envelope(D, T1, T2, nu, Lb, Ub); rr = clwk.robust_two_direction(e)
    boxes.append(dict(L=Lb, U=Ub, lower=e["lower"], upper=e["upper"], minR1=e["minR1"], minR2=e["minR2"],
                      cert_T1=any(r["reject"] for r in rr if r["direction"] == "T1_over_T2"),
                      cert_T2=any(r["reject"] for r in rr if r["direction"] == "T2_over_T1"),
                      min_ucb=min(r["bound"] for r in rr if r["direction"] == "T2_over_T1"),
                      max_lcb=max(r["bound"] for r in rr if r["direction"] == "T1_over_T2")))
ca = cage(X)
e = clwk.envelope(D, T1, T2, nu, np.clip(ca - .15, 0, 1), np.clip(ca + .15, 0, 1)); rr = clwk.robust_two_direction(e)
agebox = dict(lower=e["lower"], upper=e["upper"], cert_T1=any(r["reject"] for r in rr if r["direction"] == "T1_over_T2"),
              cert_T2=any(r["reject"] for r in rr if r["direction"] == "T2_over_T1"), min_ucb=min(r["bound"] for r in rr if r["direction"] == "T2_over_T1"))
# IUT over alternative constant intervals
iuts = []
for (a, b) in ((0.10, 0.90), (0.20, 0.90), (0.25, 0.90), (0.30, 0.90), (0.40, 0.90)):
    r = clwk.endpoint_iut(D, T1, T2, nu, a, b); iuts.append(dict(L=a, U=b, dL=r["delta_L"], dU=r["delta_U"], pT1=r["p_IUT_T1"], pT2=r["p_IUT_T2"]))
conv = lambda o: json.loads(pd.Series([o]).to_json(orient="values"))[0]
out = dict(sens=sens, seed=seed, boxes=boxes, agebox=agebox, iuts=iuts)
json.dump(conv(out), open(os.path.join(OUT, "cervical_sensitivity.json"), "w"), indent=1)
for s in sens: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()})
print("seed", seed)
for b in boxes: print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in b.items()})
print("agebox", agebox)
for i in iuts: print(i)
