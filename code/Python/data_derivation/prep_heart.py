"""Derivation of the coronary analysis files from the UCI Heart Disease data.

Input (either):
  (a) the UCI file processed.cleveland.data (https://doi.org/10.24432/C52P4X;
      comma separated, no header, missing values coded "?"), or
  (b) heart_disease_cl.rda from the CRAN data package 'ucidata' (same records).
Usage:  python3 prep_heart.py <processed.cleveland.data | heart_disease_cl.rda> [outdir]
Optional cross-check: set KMED_RDA to the path of heart.rda from the CRAN package
'kmed' (297 complete records) to verify the values against a second copy.
Coding: X = age; D = 1 if num >= 1 (> 50% diameter narrowing in any major vessel);
T1 = 1 if oldpeak >= 1 mm (exercise ECG); T2 = 1 if thal is fixed (6) or reversible
(7) defect (thallium scintigraphy); records with missing thal are excluded.
"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python/data_derivation
NAMES = ["age", "sex", "cp", "trestbps", "chol", "fbs", "restecg", "thalach", "exang", "oldpeak", "slope", "ca", "thal", "num"]
src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else "."
if src.endswith(".rda"):
    from rdaread import read_rda, to_frame
    u = to_frame(read_rda(src)["heart_disease_cl"])
    u["thal"] = u["thal"].map({"normal": 3, "fixed defect": 6, "reversable defect": 7})
    u["slope"] = u["slope"].map({"upsloping": 1, "flat": 2, "downsloping": 3})
    u["sex"] = u["sex"].map({"Female": 0, "Male": 1})
else:
    u = pd.read_csv(src, header=None, names=NAMES, na_values="?")
assert len(u) == 303, len(u)
print("num:", u.num.value_counts().sort_index().to_dict(), "| men:", int(u.sex.sum()), "| mean age %.2f" % u.age.mean())
if os.environ.get("KMED_RDA"):
    from rdaread import read_rda, to_frame
    k = to_frame(read_rda(os.environ["KMED_RDA"])["heart"])
    uc = u.dropna().reset_index(drop=True)
    ok = all(np.allclose(uc[a].astype(float), k[b].astype(float)) for a, b in
             (("age", "age"), ("oldpeak", "oldpeak"), ("num", "class"), ("trestbps", "trestbps"), ("chol", "chol"), ("thalach", "thalach")))
    ok = ok and np.array_equal(uc.thal.astype(int).values, k.thal.astype(int).values)
    print("cross-check against kmed::heart (297 complete records):", "identical" if ok else "DIFFERENT")
u["source_row"] = np.arange(1, len(u) + 1)
a = u.dropna(subset=["thal"]).copy()
a["X"] = a.age.astype(int); a["D"] = (a.num >= 1).astype(int)
a["T1"] = (a.oldpeak >= 1.0).astype(int); a["T2"] = a.thal.isin([6, 7]).astype(int)
a["T1_flat_down"] = ((a.oldpeak >= 1.0) & a.slope.isin([2, 3])).astype(int)
a["sex_male"] = a.sex.astype(int)
a["slope"] = a.slope.map({1: "upsloping", 2: "flat", 3: "downsloping"})
a["thal"] = a.thal.map({3: "normal", 6: "fixed defect", 7: "reversable defect"})
print("analysis records:", len(a), "| CAD:", int(a.D.sum()), "| ECG+:", int(a.T1.sum()), "| thallium+:", int(a.T2.sum()))
a[["X", "D", "T1", "T2", "source_row"]].to_csv(os.path.join(out, "heart_cleveland_301_age_cad_exercise_ecg_thallium.csv"), index=False)
a[["X", "D", "T1", "T2", "T1_flat_down", "sex_male", "oldpeak", "slope", "thal", "num", "source_row"]].to_csv(os.path.join(out, "heart_cleveland_301_extended.csv"), index=False)
