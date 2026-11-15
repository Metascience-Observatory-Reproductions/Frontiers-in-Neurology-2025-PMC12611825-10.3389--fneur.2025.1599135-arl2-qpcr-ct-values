"""Consistency checks on the published RT-qPCR sheet that need no random-number generator.
Reads only the transcribed CSVs. Needs numpy and scipy (>= 1.8 for tukey_hsd)."""
import csv
import warnings
from pathlib import Path

import numpy as np
from scipy import stats

warnings.filterwarnings("ignore")   # scipy warns about the constant Control column

HERE = Path(__file__).resolve().parent
NAME = "Frontiers-in-Neurology-2025-PMC12611825-10.3389--fneur.2025.1599135-arl2-qpcr-ct-values"
rows = list(csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8")))
S2 = list(csv.reader(open(HERE / f"{NAME}_sheet2.csv", encoding="utf-8")))
col = lambda c: np.array([float(r[c]) if r[c] != "" else np.nan for r in rows])
T, G, DCT, DD, FC = (col(c) for c in ["Target Gene Ct", "GAPDH Ct", "△Ct", "△△Ct", "2^-△△Ct"])
MEAN = float(rows[17]["Mean ΔCt"])
grp = lambda a: [a[18 * i:18 * i + 18] for i in range(4)]
NAMES = ["Control", "SD", "Stroke", "SD+Stroke"]

print("1. Layout")
print("   groups:", {n: sum(r["Sample Type"] == n for r in rows) for n in NAMES})
print("   Control rows: 2^-ddCt all 1:", bool((FC[:18] == 1).all()), "; ddCt all 0:", bool((DD[:18] == 0).all()),
      "; 'Mean ΔCt' filled only in row", [i + 2 for i, r in enumerate(rows) if r["Mean ΔCt"] != ""])

print("2. Precision of the raw Ct cells (significant digits as stored)")
def sig(s):
    s = s.lstrip("-").replace(".", "").lstrip("0")
    return len(s)
for c in ["Target Gene Ct", "GAPDH Ct"]:
    d = [sig(r[c]) for r in rows]
    print(f"   {c}: {min(d)}-{max(d)} significant digits (72 cells); decimals {min(len(r[c].split('.')[1]) for r in rows)}-{max(len(r[c].split('.')[1]) for r in rows)}")

print("3. Is dCt = Target Gene Ct - GAPDH Ct in each group?")
raw = T - G
for n, a, b in zip(NAMES, grp(raw), grp(DCT)):
    d = b - a
    print(f"   {n:10s} max |dCt - (Target-GAPDH)| = {np.abs(d).max():.3g}; mean Target-GAPDH = {a.mean():.4f}; mean published dCt = {b.mean():.4f}")

print("4. Chain inside the sheet: 2^-ddCt -> ddCt -> dCt")
g = slice(18, 72)
print("   ddCt == round(-log2(2^-ddCt), 6):", int((np.round(-np.log2(FC[g]), 6) == DD[g]).sum()), "of 54")
print("   dCt  == round(ddCt + Mean dCt, 6):", int((np.round(DD[g] + MEAN, 6) == DCT[g]).sum()), "of 54")
print("   Mean dCt == mean of the 18 Control (Target-GAPDH):", abs(MEAN - raw[:18].mean()) < 1e-12)
print("   2^-ddCt == 2^-ddCt(published ddCt) within 1e-6:", bool(np.abs(2.0 ** -DD[g] - FC[g]).max() < 1e-6),
      f"(max {np.abs(2.0 ** -DD[g] - FC[g]).max():.2e})")

print("5. Sheet2 'Summary_Stats (± SD)' = sample SD (n-1) of 2^-ddCt per group")
for (n, v), f in zip([(r[0], float(r[1])) for r in S2[2:]], grp(FC)):
    print(f"   {n:10s} sheet {v:.12f}  recomputed {f.std(ddof=1):.12f}  diff {v - f.std(ddof=1):.1e}")

print("6. Group means")
print("   2^-ddCt  mean:", [round(float(f.mean()), 4) for f in grp(FC)])
print("   Target Ct mean:", [round(float(f.mean()), 4) for f in grp(T)], " ANOVA p =", round(stats.f_oneway(*grp(T)).pvalue, 3))
print("   GAPDH Ct mean:", [round(float(f.mean()), 4) for f in grp(G)], " ANOVA p =", round(stats.f_oneway(*grp(G)).pvalue, 3))
fc_raw = 2.0 ** -(raw - raw[:18].mean())
print("   fold change recomputed from the published raw Ct (2^-(Target-GAPDH - Control mean)):",
      [round(float(f.mean()), 3) for f in grp(fc_raw)])
print("   ... one-way ANOVA across groups p =", round(stats.f_oneway(*grp(fc_raw)).pvalue, 3),
      "(published 2^-ddCt: p = %.2e)" % stats.f_oneway(*grp(FC)).pvalue)
print("   corr(published dCt, Target-GAPDH) in the 54 non-Control rows: %.3f" % np.corrcoef(DCT[g], raw[g])[0, 1])

print("7. The paper's p-values (Results, human cohort: Stroke p = 0.0000198, SD p = 0.00121; others 'all p < 0.001')")
r = stats.tukey_hsd(*grp(FC))
print("   Tukey HSD on the published 2^-ddCt, vs Control: SD %.3g, Stroke %.3g, SD+Stroke %.3g (0 = below float precision)" % (r.pvalue[0, 1], r.pvalue[0, 2], r.pvalue[0, 3]))
print("   Tukey SD+Stroke vs SD %.3g, vs Stroke %.3g" % (r.pvalue[3, 1], r.pvalue[3, 2]))
for lab, a in (("Welch t vs Control", lambda k: stats.ttest_ind(grp(FC)[k], grp(FC)[0], equal_var=False).pvalue),
               ("one-sample t vs 1", lambda k: stats.ttest_1samp(grp(FC)[k], 1.0).pvalue),
               ("Student t on dCt vs Control", lambda k: stats.ttest_ind(grp(DCT)[k], grp(DCT)[0]).pvalue)):
    print(f"   {lab}: SD {a(1):.3g}, Stroke {a(2):.3g}, SD+Stroke {a(3):.3g}")

print("8. Constants of the generating recipe")
print("   The Target Gene Ct constant used by the recipe, 35.7867431640625, is exactly representable as a float32:", float(np.float32(35.7867431640625)) == 35.7867431640625)
