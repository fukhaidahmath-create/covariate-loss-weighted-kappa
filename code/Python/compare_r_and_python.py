"""Cross-check of the V18 R results (results/V18_R_RESULTS, written by
R/JBS_V18_SECOND_APPLICATION_AND_SENSITIVITY.R) against the independent Python
implementation (results/python_verification). Deterministic analyses must agree
to numerical precision; the two calibrated simulations use different random-number
streams and must agree within Monte Carlo error."""
import json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
W = ROOT / "results" / "V18_R_RESULTS"
P = ROOT / "results" / "python_verification"
h = json.load(open(P / "second_application" / "heart_results.json"))
diffs = {}
def chk(name, a, b): diffs[name] = abs(float(a) - float(b))
est = pd.read_csv(W / "B4_heart_policy_estimates.csv")
for i, k in enumerate(["equal", "fn_075", "age_dependent"]):
    for src, off in (("primary", 0), ("age_free", 3)):
        r = est.iloc[i + off]; p = h[src][k]
        for a, b in (("kappa1", "kappa1"), ("kappa2", "kappa2"), ("delta", "delta"), ("se", "se_delta"), ("ci_low", "ci_low"), ("ci_high", "ci_high"), ("loss_diff", "loss_diff")):
            chk(f"heart.{src}.{k}.{a}", r[a], p[b])
rb = pd.read_csv(W / "B5_heart_regression_benchmark.csv").set_index("label")
for k in ["equal", "fn_075", "age_dependent"]:
    chk(f"heart.benchmark.{k}.delta", rb.loc[k, "delta"], h["benchmark"][k]["delta"]); chk(f"heart.benchmark.{k}.se", rb.loc[k, "se"], h["benchmark"][k]["se"])
iu = pd.read_csv(W / "B7_heart_endpoint_IUT.csv").iloc[0]
for a in ("delta_L", "se_L", "delta_U", "se_U", "p_IUT_T1", "p_IUT_T2"): chk("heart.iut." + a, iu[a], h["iut"][a])
dt = pd.read_csv(W / "B8_heart_dominance_tests.csv")
for i, r in dt.iterrows():
    p = h["dominance"][i]; chk(f"heart.dom{i}.bound", r.bound, p["bound"]); assert bool(r.certificate) == p["reject"]
band = pd.read_csv(W / "B9_heart_constant_c_curve.csv"); chk("heart.band.critical", band.critical[0], h["band_critical"])
info = pd.read_csv(W / "B3_heart_age_information.csv")
for i, k in enumerate(["D", "T1", "T2"]):
    for a, b in (("p_linear", "p_lin"), ("OR_per_10y", "OR10"), ("brier_spline", "brier_spline"), ("brier_intercept", "brier_int")):
        chk(f"heart.info.{k}.{a}", info.loc[i, a], h["age_information"][k][b])
sens = pd.read_csv(W / "B11_heart_sensitivity.csv")
for i, s in enumerate(h["sensitivity"]): chk("heart.sens." + s["label"], sens.delta[i], s["delta"])
c = json.load(open(P / "additional_sensitivity" / "cervical_sensitivity.json"))
a1 = pd.read_csv(W / "A1_cervical_policy_sensitivity.csv")
for i, s in enumerate(c["sens"]): chk("cervical.sens." + s["label"], a1.delta[i], s["delta"])
a3 = pd.read_csv(W / "A3_cervical_box_sensitivity.csv")
for i, b in enumerate(c["boxes"]): chk(f"cervical.box{i}.ucb", a3.smallest_UCB_T2[i], b["min_ucb"])
cr = json.load(open(P / "additional_sensitivity" / "crc_results.json"))
d1 = pd.read_csv(W / "D1_crc_estimates.csv")
for i, k in enumerate(["equal", "fn_075", "diabetes_dependent"]): chk("crc." + k, d1.delta[i], cr["primary"][k]["delta"])
mx = max(diffs, key=diffs.get)
print(f"Deterministic analyses: {len(diffs)} quantities compared; maximum absolute difference {diffs[mx]:.2e} ({mx})")
# calibrated simulations (different random-number streams)
S = pd.read_csv(W / "C2_calibrated_sim_summary.csv")
Q = pd.read_csv(P / "second_application" / "calibrated_sim_summary_reps1000.csv")
rows = []
for _, r in S[S.target.str.startswith("delta:")].iterrows():
    q = Q[(Q.n == r.n) & (Q.policy == r.target.split(":")[1]) & (Q.estimator == r.estimator)].iloc[0]
    pbar = (r.coverage + q.coverage) / 2; mcse = np.sqrt(2 * pbar * (1 - pbar) / 1000)
    rows.append(dict(n=r.n, target=r.target, estimator=r.estimator, cov_R=r.coverage, cov_py=q.coverage, z=(r.coverage - q.coverage) / mcse))
Z = pd.DataFrame(rows)
print("Calibrated simulation, coverage of Delta: max |R - Python| = %.3f; max |z| = %.2f over %d cells (z uses the MCSE of a difference of two independent 1,000-replicate estimates)"
      % (np.max(np.abs(Z.cov_R - Z.cov_py)), np.max(np.abs(Z.z)), len(Z)))
