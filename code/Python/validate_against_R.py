"""Re-implementation check: recomputes the cervical analysis from the raw input
(folds, bias-reduced spline nuisances, estimates, benchmark, endpoint test, six
smoothed dominance tests, multiplier band, basis sensitivity) and compares every
number with the archived R output (Supplementary Appendix J.1, item 7)."""
import sys, os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import time, numpy as np, pandas as pd
import clwk
R = os.environ.get("JBS_ARCHIVE", str(ROOT / "results")) + "/JBS_V13_3_RESULTS/"
d = pd.read_csv(R + "03_Out_Of_Fold_Predictions.csv")  # archived R output (also holds X, D, T1, T2)
X, D, T1, T2 = d.X.values.astype(float), d.D.values.astype(float), d.T1.values.astype(float), d.T2.values.astype(float)
t = time.time()
f = clwk.r_folds(len(d), 5, 20261017)
print("folds identical to R:", np.array_equal(f, d.fold.values), "time", round(time.time() - t, 2))
nu = clwk.crossfit(X, D, T1, T2, K=5, seed=20261017, model="spline", df=3)
for a, b in (("p", "p_hat"), ("q1", "q1_hat"), ("q2", "q2_hat")):
    print(a, "max abs diff vs R OOF:", np.abs(nu[a] - d[b].values).max(), "max rel", np.max(np.abs(nu[a] - d[b].values) / d[b].values))
expit = lambda z: 1 / (1 + np.exp(-z)); logit = lambda u: np.log(u / (1 - u))
pol = {"equal": 0.5, "fn_075": 0.75, "age_dependent": expit(logit(.65) + .025 * (X - 35))}
ref = pd.read_csv(R + "06_Integrated_Weighted_Kappa_and_Paired_Comparison.csv").set_index("policy")
mx = 0
for k, c in pol.items():
    r = clwk.fixed_policy(D, T1, T2, nu, c)
    for a, b in (("kappa1", "kappa1"), ("kappa2", "kappa2"), ("delta", "delta"), ("se_delta", "se_delta"), ("ci_low", "ci_delta_low"),
                 ("ci_high", "ci_delta_high"), ("loss_diff", "risk_difference_A1_minus_A2"), ("se_loss_diff", "se_paired_loss_difference")):
        mx = max(mx, abs(r[a] - ref.loc[k, b]))
print("Table 7 primary: max abs diff", mx)
rb = clwk.regression_benchmark(X, D, T1, T2, pol)
ref8 = pd.read_csv(R + "V11_Table8_Regression_Delta_Sandwich.csv").set_index("policy")
print("Regression benchmark: max abs diff", max(abs(rb[k][a] - ref8.loc[k, b]) for k in pol for a, b in (("delta", "delta"), ("se", "se_delta"), ("kappa1", "kappa1"), ("kappa2", "kappa2"))))
iut = clwk.endpoint_iut(D, T1, T2, nu)
r9 = pd.read_csv(R + "V11_Table9_Constant_Loss_Endpoint_IUT.csv")
print("IUT: diffs", abs(iut["delta_L"] - r9.delta_at_L[0]), abs(iut["delta_U"] - r9.delta_at_U[0]), abs(iut["p_IUT_T1"] - r9.p_IUT[0]), abs(iut["p_IUT_T2"] - r9.p_IUT[1]))
env = clwk.envelope(D, T1, T2, nu, 0.4, 0.9)
rows = clwk.robust_two_direction(env)
r10 = pd.read_csv(R + "V11_Table10_Bidirectional_Functional_Dominance.csv")
print("Dominance: plug-in bounds", env["lower"], env["upper"], "diff", abs(env["lower"] - r10.bound_plugin[0]), abs(env["upper"] - r10.bound_plugin[1]))
print("Dominance: max abs diff theta/se/bound", max(max(abs(a["theta"] - b), abs(a["se"] - c), abs(a["bound"] - e)) for a, b, c, e in zip(rows, r10.theta_smooth, r10.se, r10.one_sided_bound)), "rejects", [a["reject"] for a in rows])
t = time.time()
band = clwk.multiplier_band(D, T1, T2, nu)
r11 = pd.read_csv(R + "V11_Table11_Integrated_Contrast_Multiplier_Grid_Band.csv")
print("Band: critical", band["critical"], "R", r11.critical_max_t[0], "diff", abs(band["critical"] - r11.critical_max_t[0]), "time", round(time.time() - t, 1))
print("Band: max abs diff delta/sim_low", np.abs(band["delta"] - r11.delta).max(), np.abs(band["sim_low"] - r11.simultaneous_grid_low).max())
for dfv in (1, 2, 3, 4):
    nn = clwk.crossfit(X, D, T1, T2, K=5, seed=20261017, model="spline", df=dfv)
    r = clwk.fixed_policy(D, T1, T2, nn, pol["age_dependent"])
    print("df", dfv, "delta", round(r["delta"], 6), "se", round(r["se_delta"], 6))
