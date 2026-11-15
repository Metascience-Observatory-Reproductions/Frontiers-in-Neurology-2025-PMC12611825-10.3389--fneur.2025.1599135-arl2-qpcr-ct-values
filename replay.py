"""Regenerate the RT-qPCR sheet of Supplementary Table_4.xlsx of PMC12611825 with R's set.seed(123),
in plain NumPy (no rngdetect needed).

Paper: Yu H, Wang Z, Cai S, Zhang Y, Liu X, "Exploring common circulating diagnostic biomarkers for
sleep disorders and stroke based on machine learning", Front Neurol 2025; 16.
https://doi.org/10.3389/fneur.2025.1599135

The recipe (R, default Mersenne-Twister + Inversion normals):

    set.seed(123)
    rnorm(378)                            # draws 0-377: not visible in the sheet
    fc_sd     <- rnorm(18, 1.2, 0.24)     # 2^-ddCt, SD group
    fc_stroke <- rnorm(18, 1.5, 0.35)     # 2^-ddCt, Stroke group
    fc_sds    <- rnorm(18, 2.1, 0.29)     # 2^-ddCt, SD+Stroke group
    rnorm(18)                             # draws 432-449: not visible in the sheet
    gapdh     <- rnorm(72, 19.10726, 0.42)             # GAPDH Ct, 4 groups x 18
    target    <- rnorm(72, 35.7867431640625, 0.28)     # Target Gene Ct, 4 groups x 18

The derived columns then follow without further random draws:
    dCt (Control)       = Target - GAPDH
    Mean dCt            = mean of the 18 Control dCt
    ddCt (other groups) = round(-log2(2^-ddCt), 6)
    dCt (other groups)  = round(ddCt + Mean dCt, 6)

R's Mersenne-Twister is the MT19937 twist and temper that NumPy's RandomState uses; only the seeding
differs (set.seed scrambles the seed with s <- 69069 * s + 1) and the conversion of 32-bit words to
doubles. R's normal is qnorm() (AS 241) of a uniform built from two words. Both are implemented below.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero unless every cell
reproduces).
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / "Frontiers-in-Neurology-2025-PMC12611825-10.3389--fneur.2025.1599135-arl2-qpcr-ct-values.csv"
TOL = 1e-12   # published values carry 15 significant digits (Excel); float noise is below 1e-13


# --- R's default generator in NumPy ----------------------------------------------------------
class RStream:
    """R's set.seed(seed) with RNGkind("Mersenne-Twister", "Inversion")."""

    def __init__(self, seed):
        s = seed & 0xFFFFFFFF
        for _ in range(50):                         # Randomize(): initial scrambling
            s = (69069 * s + 1) & 0xFFFFFFFF
        key = np.empty(625, dtype=np.uint32)        # dummy[0] = mti, dummy[1..624] = mt
        for j in range(625):
            s = (69069 * s + 1) & 0xFFFFFFFF
            key[j] = s
        self.rs = np.random.RandomState()
        self.rs.set_state(("MT19937", key[1:], 624))    # FixupSeeds sets mti = N = 624

    def unif_rand(self):
        y = int(self.rs.randint(0, 2**32, dtype=np.uint32))     # one tempered 32-bit word
        u = y * 2.3283064365386963e-10                          # y * 2^-32
        return min(max(u, 0.5 * 2.328306437080797e-10), 1.0 - 0.5 * 2.328306437080797e-10)

    def rnorm(self, n, mu=0.0, sigma=1.0):
        big = 134217728.0                                       # 2^27
        out = []
        for _ in range(n):
            u = self.unif_rand()
            u = int(big * u) + self.unif_rand()
            out.append(mu + sigma * qnorm(u / big))
        return np.array(out)


def qnorm(p):
    """R's qnorm(p, 0, 1) for 0 < p < 1 (AS 241, same operation order as R's qnorm.c)."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
                         + 67265.770927008700853) * r + 45921.953931549871457) * r
                       + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) \
            / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r
                    + 39307.89580009271061) * r + 21213.794301586595867) * r
                  + 5394.1960214247511077) * r + 687.1870074920579083) * r
                + 42.313330701600911252) * r + 1.0)
    r = (0.5 - p + 0.5) if q > 0 else p
    r = math.sqrt(-math.log(r))
    if r <= 5.0:
        r += -1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                    + 0.24178072517745061177) * r + 1.27045825245236838258) * r
                  + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                + 4.6303378461565452959) * r + 1.42343711074968357734) \
            / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966) * r + 0.14810397642748007459) * r
                  + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                + 2.05319162663775882187) * r + 1.0)
    else:
        r += -5.0
        val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                    + 0.0012426609473880784386) * r + 0.026532189526576123093) * r
                  + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                + 5.4637849111641143699) * r + 6.6579046435011037772) \
            / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r
                  + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                + 0.59983220655588793769) * r + 1.0)
    return -val if q < 0 else val


def fmt_diff(d):
    return "0" if d == 0.0 else f"{d:.2e}"


def main():
    # --- the generating recipe ---------------------------------------------------------------
    rng = RStream(123)
    rng.rnorm(378)                                   # draws 0-377 (not visible in the sheet)
    fc = [rng.rnorm(18, 1.2, 0.24),                  # draws 378-395  SD
          rng.rnorm(18, 1.5, 0.35),                  # draws 396-413  Stroke
          rng.rnorm(18, 2.1, 0.29)]                  # draws 414-431  SD+Stroke
    rng.rnorm(18)                                    # draws 432-449 (not visible in the sheet)
    gapdh = rng.rnorm(72, 19.10726, 0.42)            # draws 450-521
    target = rng.rnorm(72, 35.7867431640625, 0.28)   # draws 522-593

    fold = np.concatenate([np.ones(18)] + fc)        # Control is the constant 1 (not drawn)
    dct = target - gapdh
    mean_dct = dct[:18].mean()
    ddct = np.where(np.arange(72) < 18, 0.0, -np.log2(fold))

    # --- compare with the published sheet ----------------------------------------------------
    rows = list(csv.DictReader(open(CSV, encoding="utf-8")))
    assert len(rows) == 72
    out = []
    tally = {}

    def check(name, pub, gen, hit):
        k = tally.setdefault(name, [0, 0])
        k[1] += 1
        k[0] += bool(hit)

    cols = ["Target Gene Ct", "GAPDH Ct", "2^-△△Ct", "△Ct", "△△Ct"]
    for i, r in enumerate(rows):
        rec = {"sheet_row": i + 2, "Sample Type": r["Sample Type"], "Sample ID": r["Sample ID"]}
        grp = i >= 18
        gen = {"Target Gene Ct": float(target[i]), "GAPDH Ct": float(gapdh[i]),
               "2^-△△Ct": float(fold[i]) if grp else None,
               "△Ct": float(dct[i]) if not grp else None,
               "△△Ct": float(ddct[i]) if grp else None}
        for c in cols:
            pub = float(r[c])
            g = gen[c]
            if c == "2^-△△Ct" and not grp:      # Control: constant 1, not drawn
                rec.update({f"{c}_published": r[c], f"{c}_generated": "", f"{c}_diff": ""})
                continue
            if c == "△Ct" and grp:              # derived below, from the rounded ddCt
                g = round(round(float(ddct[i]), 6) + float(rows[17]["Mean ΔCt"]), 6)
                hit = pub == g
                rec.update({f"{c}_published": r[c], f"{c}_generated": repr(g),
                            f"{c}_diff": fmt_diff(pub - g)})
                check("derived dCt (SD/Stroke/SD+Stroke, 6 decimals)", pub, g, hit)
                continue
            if c == "△Ct" and not grp:
                hit = abs(pub - g) <= TOL
                check("derived dCt (Control = Target - GAPDH)", pub, g, hit)
            elif c == "△△Ct":
                if not grp:
                    rec.update({f"{c}_published": r[c], f"{c}_generated": "", f"{c}_diff": ""})
                    continue
                g = round(g, 6)
                hit = pub == g
                check("derived ddCt (round(-log2(2^-ddCt), 6))", pub, g, hit)
            else:
                hit = abs(pub - g) <= TOL
                check(c, pub, g, hit)
            rec.update({f"{c}_published": r[c], f"{c}_generated": repr(g), f"{c}_diff": fmt_diff(pub - g)})
        out.append(rec)

    pub_mean = float(rows[17]["Mean ΔCt"])
    check("derived Mean dCt (cell F19)", pub_mean, float(mean_dct), abs(pub_mean - mean_dct) <= TOL)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    for name, (k_ok, k_n) in tally.items():
        print(f"{name}: {k_ok} of {k_n} reproduced")
    drawn = ("Target Gene Ct", "GAPDH Ct", "2^-△△Ct")
    ok_d = sum(tally[n][0] for n in drawn)
    n_d = sum(tally[n][1] for n in drawn)
    ok_x = sum(v[0] for k, v in tally.items() if k not in drawn)
    n_x = sum(v[1] for k, v in tally.items() if k not in drawn)
    print(f"\n{ok_d} of {n_d} drawn values reproduced; {ok_x} of {n_x} derived values follow.")
    return 0 if (ok_d == n_d and ok_x == n_x) else 1


if __name__ == "__main__":
    sys.exit(main())
