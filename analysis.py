"""Two-way ANOVA and sensitivity checks for the maternal-age Wistar rat pilot.

Input: master_final_endpoint.csv (one row per offspring).
Output: results_table.csv, sensitivity.csv, tukey.csv, and a printed Markdown table.
"""
import csv
from itertools import combinations
import numpy as np
from scipy import stats

SRC = "data/master_final_endpoint.csv"
GROUPS = ["M14", "F14", "M30", "F30"]
MEASURES = [
    ("birth_weight_g", "Birth weight (g)", 1),
    ("weight_3mo_g", "3-month weight (g)", 1),
    ("final_sbp_mmHg", "SBP (mmHg)", 1),
    ("final_dbp_mmHg", "DBP (mmHg)", 1),
    ("final_bpm", "Heart rate (bpm)", 1),
    ("protein", "Cardiac protein (mg/mL)", 1),
    ("mda_nmol_per_mg", "Cardiac MDA (nmol/mg protein)", 2),
    ("catalase", "Cardiac catalase (µmol H2O2/min/mg protein)", 1),
    ("sod_corrected_U_per_mg", "Cardiac SOD (U/mg protein)", 1),
    ("serum_triglyceride", "Serum TAG (mg/dL)", 1),
    ("serum_cholesterol", "Serum total cholesterol (mg/dL)", 1),
]


def load():
    with open(SRC, newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in [m[0] for m in MEASURES]:
            r[k] = float(r[k]) if str(r[k]).strip() else None
    return rows


def anova(rows, key):
    data = [r for r in rows if r[key] is not None]
    y = np.array([r[key] for r in data], float)
    age = np.array([1 if int(r["maternal_age_weeks"]) == 30 else -1 for r in data], float)
    sex = np.array([1 if r["sex"] == "Male" else -1 for r in data], float)
    X = np.column_stack([np.ones(len(y)), age, sex, age * sex])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    dfe = len(y) - 4
    sse = float(res @ res)
    mse = sse / dfe
    out = {}
    for j, name in zip([1, 2, 3], ["age", "sex", "interaction"]):
        Xr = np.delete(X, j, axis=1)
        br = np.linalg.lstsq(Xr, y, rcond=None)[0]
        rr = y - Xr @ br
        ss = float(rr @ rr - sse)
        F = ss / mse
        out[name] = {
            "F": F,
            "p": float(stats.f.sf(F, 1, dfe)),
            "eta2": ss / (ss + sse),
        }
    out["dfe"] = dfe
    out["n"] = len(y)
    return out


def bh(pvals):
    items = sorted(enumerate(pvals), key=lambda x: x[1])
    m = len(items)
    q = [None] * m
    prev = 1.0
    for rank, (idx, p) in reversed(list(enumerate(items, start=1))):
        prev = min(prev, p * m / rank)
        q[idx] = prev
    return q


def desc(rows, key):
    out = {}
    for g in GROUPS:
        vals = [r[key] for r in rows if r["group"] == g and r[key] is not None]
        out[g] = (len(vals), float(np.mean(vals)), float(stats.sem(vals)))
    return out


def sensitivity(rows, key):
    data = [r for r in rows if r[key] is not None]
    res = {e: [] for e in ["age", "sex", "interaction"]}
    for i in range(len(data)):
        sub = [r for j, r in enumerate(data) if j != i]
        a = anova(sub, key)
        for e in res:
            res[e].append(a[e]["p"])
    return {e: (min(v), max(v)) for e, v in res.items()}


def tukey(rows, key):
    data = [r for r in rows if r[key] is not None]
    y = np.array([r[key] for r in data], float)
    age = np.array([1 if int(r["maternal_age_weeks"]) == 30 else -1 for r in data], float)
    sex = np.array([1 if r["sex"] == "Male" else -1 for r in data], float)
    X = np.column_stack([np.ones(len(y)), age, sex, age * sex])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    dfe = len(y) - 4
    mse = float(res @ res) / dfe
    means = {}
    ns = {}
    for g in GROUPS:
        vals = [r[key] for r in data if r["group"] == g]
        means[g] = float(np.mean(vals))
        ns[g] = len(vals)
    out = []
    for g1, g2 in combinations(GROUPS, 2):
        q = abs(means[g1] - means[g2]) / np.sqrt(0.5 * mse * (1 / ns[g1] + 1 / ns[g2]))
        p = float(stats.studentized_range.sf(q, len(GROUPS), dfe))
        out.append((g1, g2, means[g1] - means[g2], q, p))
    return out


def main():
    rows = load()
    table = []
    for key, label, nd in MEASURES:
        a = anova(rows, key)
        d = desc(rows, key)
        table.append((key, label, nd, d, a))
    # BH within each effect family
    for effect in ["age", "sex", "interaction"]:
        qs = bh([t[4][effect]["p"] for t in table])
        for t, q in zip(table, qs):
            t[4][effect]["q"] = q
    print("| Measure | M14 | F14 | M30 | F30 | P age | P sex | P age x sex |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    with open("data/results_table.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["measure", "unit_label", "n_M14", "M14_mean", "M14_sem", "n_F14", "F14_mean", "F14_sem",
                    "n_M30", "M30_mean", "M30_sem", "n_F30", "F30_mean", "F30_sem",
                    "F_age", "p_age", "eta2_age", "q_age", "F_sex", "p_sex", "eta2_sex", "q_sex",
                    "F_int", "p_int", "eta2_int", "q_int", "dfe", "n_total"])
        for key, label, nd, d, a in table:
            cells = []
            for g in GROUPS:
                n, m, sem = d[g]
                cells.append(f"{m:.{nd}f} ± {sem:.{nd}f}")
            def fmt(p):
                return "<0.001" if p < 0.001 else f"{p:.3f}"
            print(f"| {label} | " + " | ".join(cells) + f" | {fmt(a['age']['p'])} | {fmt(a['sex']['p'])} | {fmt(a['interaction']['p'])} |")
            w.writerow([key, label,
                        d["M14"][0], f"{d['M14'][1]:.6f}", f"{d['M14'][2]:.6f}",
                        d["F14"][0], f"{d['F14'][1]:.6f}", f"{d['F14'][2]:.6f}",
                        d["M30"][0], f"{d['M30'][1]:.6f}", f"{d['M30'][2]:.6f}",
                        d["F30"][0], f"{d['F30'][1]:.6f}", f"{d['F30'][2]:.6f}",
                        f"{a['age']['F']:.3f}", f"{a['age']['p']:.6f}", f"{a['age']['eta2']:.4f}", f"{a['age']['q']:.6f}",
                        f"{a['sex']['F']:.3f}", f"{a['sex']['p']:.6f}", f"{a['sex']['eta2']:.4f}", f"{a['sex']['q']:.6f}",
                        f"{a['interaction']['F']:.3f}", f"{a['interaction']['p']:.6f}", f"{a['interaction']['eta2']:.4f}", f"{a['interaction']['q']:.6f}",
                        a["dfe"], a["n"]])
    with open("data/sensitivity.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["measure", "effect", "loo_min_p", "loo_max_p"])
        for key, label, nd, d, a in table:
            s = sensitivity(rows, key)
            for e in ["age", "sex", "interaction"]:
                lo, hi = s[e]
                w.writerow([key, e, f"{lo:.6f}", f"{hi:.6f}"])
    with open("data/tukey.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["measure", "group_1", "group_2", "mean_difference", "q_statistic", "p_value"])
        for key, label, nd, d, a in table:
            for g1, g2, diff, q, p in tukey(rows, key):
                w.writerow([key, g1, g2, f"{diff:.6f}", f"{q:.6f}", f"{p:.6f}"])
    print("\nBH q values (nominal P<0.05):")
    for key, label, nd, d, a in table:
        if any(a[e]["p"] < 0.05 for e in ["age", "sex", "interaction"]):
            print(label, {e: (round(a[e]["p"], 4), round(a[e]["q"], 4)) for e in ["age", "sex", "interaction"]})


if __name__ == "__main__":
    main()
