# Reproducing data in "Exploring common circulating diagnostic biomarkers for sleep disorders and stroke based on machine learning" with a random number generator

**Summary**

- 198 cells of the RT-qPCR sheet in the paper's supplementary `Table_4.xlsx` equal the output of R's default generator seeded with `set.seed(123)`: `Target Gene Ct` (72 cells), `GAPDH Ct` (72) and `2^-△△Ct` for the SD, Stroke and SD+Stroke groups (3 × 18).
- The recipe is six consecutive `rnorm` calls with round means and SDs (e.g. `rnorm(18, 1.2, 0.24)`). The other numeric columns (`△Ct`, `Mean ΔCt`, `△△Ct`, and the SDs on `Sheet2`) are computed from them, 127 more cells.
- The paper presents these as qPCR results from a 72-participant cohort (n = 18 per group) and uses them for its ARL2 validation. It does not say they were simulated.
- In the three non-Control groups the published `△Ct` does not equal `Target Gene Ct − GAPDH Ct` printed in the same rows (differences up to 2.1 Ct units); it equals `△△Ct` plus the Control mean, and `△△Ct` is `−log2` of the generated column.

## Paper

Hanlin Yu, Zhen Wang, Shuya Cai, Yingle Zhang, Xiangzhe Liu. "Exploring common circulating diagnostic biomarkers for sleep disorders and stroke based on machine learning." *Frontiers in Neurology* 2025, volume 16. DOI: [10.3389/fneur.2025.1599135](https://doi.org/10.3389/fneur.2025.1599135). Europe PMC: [PMC12611825](https://europepmc.org/article/PMC/PMC12611825).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

`Table_4.xlsx` (the supplementary spreadsheet; copy in `sources/`, not committed) has `Sheet1`, 72 rows in four groups of 18 (Control, SD, Stroke, SD+Stroke) with the columns `Target Gene Ct`, `GAPDH Ct`, `△Ct`, `Mean ΔCt`, `△△Ct`, `2^-△△Ct`, and `Sheet2`, "Summary_Stats（± SD）". Both are transcribed in the two CSV files listed under Files.

What the paper says about such values:

- Methods 2.8.1, "Data source and study participants": "We retrospectively enrolled 72 participants admitted between 2024 and 2025, dividing them into four groups of 18 each."
- Methods 2.8.2: "GAPDH was chosen as the reference gene due to its well-documented stability in human blood transcriptomics studies" and "Relative expression was calculated using the 2^(−ΔΔCt) method."
- Results 3.7, citing Figure 6E: "qRT-PCR analysis revealed that the relative expression levels of ARL2 were significantly up-regulated in the Stroke group and the SD group compared to the Control group (p = 0.0000198 and p = 0.00121, respectively)." The Figure 6E caption: "Relative expression of ARL2 in peripheral blood from Control, Stroke, SD, and SD + Stroke groups (n = 18 per group)."
- Methods 2.7 (the mouse experiment, β-actin reference): "Raw Ct values for each group with their mean, standard deviation (SD) and more specific information are detailed in Supplementary Table 2."
- Data availability statement: "The original contributions presented in the study are included in the article/Supplementary material, further inquiries can be directed to the corresponding author/s."

The article text does not cite a "Supplementary Table 4" (it cites 2, 3 and 5). I matched the sheet to the human cohort because it has a GAPDH reference column and 18 samples in each of four groups, whereas the mouse experiment has 6 animals per group and uses β-actin. That match is an inference; see Open checks.

## Finding

```r
set.seed(123)
invisible(rnorm(378))                       # draws 0-377: not visible in the sheet
fc_sd     <- rnorm(18, 1.2, 0.24)           # 2^-ddCt, SD            (draws 378-395)
fc_stroke <- rnorm(18, 1.5, 0.35)           # 2^-ddCt, Stroke        (draws 396-413)
fc_sds    <- rnorm(18, 2.1, 0.29)           # 2^-ddCt, SD+Stroke     (draws 414-431)
invisible(rnorm(18))                        # draws 432-449: not visible in the sheet
gapdh     <- rnorm(72, 19.10726, 0.42)             # GAPDH Ct, 4 groups x 18  (draws 450-521)
target    <- rnorm(72, 35.7867431640625, 0.28)     # Target Gene Ct            (draws 522-593)
```

- The published cells of the three drawn columns carry 15 significant digits and agree with the generated values to within 5 × 10⁻¹⁴ (`compare.csv`).
- The Control rows of `2^-△△Ct` (1) and `△△Ct` (0) are constants, not draws. They are not counted.
- Derived columns, computed without any further draw: Control `△Ct` = `Target Gene Ct − GAPDH Ct` (unrounded, 18 cells); `Mean ΔCt` = their mean (cell F19); `△△Ct` = `round(−log2(2^-△△Ct), 6)`; `△Ct` of the other groups = `round(△△Ct + Mean ΔCt, 6)`. The 6-decimal rounding is applied to the generated, unrounded `2^-△△Ct`. All 127 follow.
- The paper does not say the values were simulated or generated.

Replay (`python replay.py`, NumPy only, no detector needed) ends with:

`198 of 198 drawn values reproduced; 127 of 127 derived values follow.`

`Rscript replay.R` prints the same line with "in R" after "reproduced".

## Published vs generated values

First and last row of each group, rounded as shown (full values and the 15-digit differences are in `compare.csv`; `2^-△△Ct` generated is blank for Control, which is constant).

<table>
<tr><th rowspan="2">Sample</th><th colspan="2">Target Gene Ct</th><th colspan="2">GAPDH Ct</th><th colspan="2">2^-△△Ct</th><th colspan="2">△△Ct</th><th colspan="2">△Ct</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Control 1</td><td>35.5911853771</td><td>35.5911853771</td><td>19.7080289833</td><td>19.7080289833</td><td>1.000000</td><td>(constant 1)</td><td>0.000000</td><td>(constant 0)</td><td>15.883156</td><td>15.883156</td></tr>
<tr><td>Control 18</td><td>35.7301157246</td><td>35.7301157246</td><td>19.8314501404</td><td>19.8314501404</td><td>1.000000</td><td>(constant 1)</td><td>0.000000</td><td>(constant 0)</td><td>15.898666</td><td>15.898666</td></tr>
<tr><td>SD 1</td><td>35.7102336942</td><td>35.7102336942</td><td>19.1346246517</td><td>19.1346246517</td><td>1.196566</td><td>1.196566</td><td>-0.258900</td><td>-0.258900</td><td>16.353184</td><td>16.353184</td></tr>
<tr><td>SD 18</td><td>35.6392041147</td><td>35.6392041147</td><td>19.4343812125</td><td>19.4343812125</td><td>1.560936</td><td>1.560936</td><td>-0.642412</td><td>-0.642412</td><td>15.969672</td><td>15.969672</td></tr>
<tr><td>Stroke 1</td><td>35.7315090007</td><td>35.7315090007</td><td>19.4914647738</td><td>19.4914647738</td><td>1.229049</td><td>1.229049</td><td>-0.297543</td><td>-0.297543</td><td>16.314541</td><td>16.314541</td></tr>
<tr><td>Stroke 18</td><td>36.1703442824</td><td>36.1703442824</td><td>19.4227057471</td><td>19.4227057471</td><td>1.457052</td><td>1.457052</td><td>-0.543052</td><td>-0.543052</td><td>16.069032</td><td>16.069032</td></tr>
<tr><td>SD+Stroke 1</td><td>35.9752542458</td><td>35.9752542458</td><td>18.4734100543</td><td>18.4734100543</td><td>1.980034</td><td>1.980034</td><td>-0.985525</td><td>-0.985525</td><td>15.626559</td><td>15.626559</td></tr>
<tr><td>SD+Stroke 18</td><td>35.7067064455</td><td>35.7067064455</td><td>19.0617823617</td><td>19.0617823617</td><td>2.209743</td><td>2.209743</td><td>-1.143879</td><td>-1.143879</td><td>15.468205</td><td>15.468205</td></tr>
</table>
## Supporting observations (`python checks.py`)

1. **Layout.** 4 groups × 18 rows; Control rows hold the constants 1 (`2^-△△Ct`) and 0 (`△△Ct`); `Mean ΔCt` is filled only in sheet row 19.
2. **Precision.** Every raw Ct cell is stored with 12–15 significant digits (10–13 decimals).
3. **`△Ct` is not `Target Gene Ct − GAPDH Ct` outside Control.** Control matches to 4 × 10⁻¹⁵. For SD, Stroke and SD+Stroke the largest row differences are 1.18, 1.38 and 2.10. Group means of `Target − GAPDH` are 16.61, 16.58, 16.61, 16.70; group means of the published `△Ct` are 16.61, 16.43, 16.11, 15.53.
4. **Chain inside the sheet.** `△△Ct` = `round(−log2(2^-△△Ct), 6)` in 54 of 54 rows; `△Ct` = `round(△△Ct + Mean ΔCt, 6)` in 54 of 54.
5. **`Sheet2`.** The "± SD" values are the sample SDs (n − 1) of `2^-△△Ct` per group (0.2392, 0.2583, 0.3439; 0 for Control), matching to 4 × 10⁻¹⁶.
6. **Raw Ct versus fold change.** `Target Gene Ct` and `GAPDH Ct` do not differ between groups (ANOVA p = 0.27 and 0.17). Fold changes recomputed from them with the 2^-ΔΔCt formula have group means 1.06, 1.05, 1.06, 0.97 (ANOVA p = 0.81), whereas the published `2^-△△Ct` has means 1.00, 1.16, 1.44, 2.14 (ANOVA p = 1.4 × 10⁻²¹).
7. **The paper's p-values.** Tukey HSD on the published `2^-△△Ct`, versus Control: SD 0.23, Stroke 6.0 × 10⁻⁶, SD+Stroke indistinguishable from 0. The paper reports p = 0.00121 (SD) and p = 0.0000198 (Stroke). Welch t-tests give 0.0125, 1.4 × 10⁻⁶, 8.8 × 10⁻¹¹; I found no common test that gives the paper's values. The test used is not identified, so this may reflect a different analysis or data.
8. **Constant.** The fitted `Target Gene Ct` mean, 35.7867431640625, is exactly representable as a 32-bit float.

## Not explained

- **Draws 0–377 and 432–449.** The stream is consumed from draw 0 and there is an unused 18-draw gap between the fold-change and GAPDH blocks. Nothing in the sheet matches them. A Control block of 18 values drawn and then replaced by the constant 1 would fit the gap, but I could not verify it. The 378 earlier draws could belong to other data.
- **Control `2^-△△Ct` and `△△Ct`** are constants (1 and 0), as expected for a calibrator group; nothing to reproduce.
- **Why `△Ct` of the other groups does not follow from the printed Ct values** (observation 3), and why the paper's p-values are not reproduced (observation 7).
- **How the values entered the sheet.** The match does not show it.

## Open checks

- Which supplementary table is `Table_4.xlsx`, and whether it is the human cohort (Figure 6E) rather than the mouse experiment (Supplementary Table 2). The Frontiers file naming and the article's table list were not checked against the publisher's page.
- Whether Figure 6E's plotted means and SDs equal the `Sheet2` values and `2^-△△Ct` group means (not checked; the figure was not digitised).
- Whether the Supplementary Table 2 (mouse) file has the same structure; it was not in the folder screened.
- No earlier version (thesis, preprint) of this work was searched for.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- R's `rnorm` (inversion) takes two 32-bit Mersenne-Twister words per normal, so draw *k* uses words 2k and 2k + 1. `replay.py` re-implements `set.seed` scrambling and `qnorm` (AS 241) in NumPy; draw numbers above are normal-draw indices, 0-based. The screen's generator name is `r_mt:normal:even`.
- Recipe constants are the roundest values reproducing every cell; the `Target Gene Ct` mean is fitted as 35.7867431640625 (agreement 5 × 10⁻¹⁴; the kit below uses the rounded 35.786743164, which agrees to 6 × 10⁻¹¹ and is within its own tolerance), the other constants have at most 7 significant digits (19.10726).
- Tolerance in `replay.py` is 10⁻¹² for the full-precision cells (the stored values carry 15 significant digits); the 6-decimal columns must match exactly after rounding.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table_4.xlsx [Sheet1], column 'Target Gene Ct' | — (R's generator) | R: `set.seed(123)`, then `rnorm(594, 35.786743164, 0.28)` | 522–593 | 72 of 72 |
| F1B2 | Table_4.xlsx [Sheet1], column 'GAPDH Ct' | — (R's generator) | R: `set.seed(123)`, then `rnorm(522, 19.10726, 0.42)` | 450–521 | 72 of 72 |
| F1B3 | Table_4.xlsx [Sheet1], column '2^-△△Ct' | — (R's generator) | R: `set.seed(123)`, then `rnorm(396, 1.2, 0.24)` | 378–395 | 18 of 18 |
| F1B4 | Table_4.xlsx [Sheet1], column '2^-△△Ct' | — (R's generator) | R: `set.seed(123)`, then `rnorm(414, 1.5, 0.35)` | 396–413 | 18 of 18 |
| F1B5 | Table_4.xlsx [Sheet1], column '2^-△△Ct' | — (R's generator) | R: `set.seed(123)`, then `rnorm(432, 2.1, 0.29)` | 414–431 | 18 of 18 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Frontiers-in-Neurology-2025-PMC12611825-10.3389--fneur.2025.1599135-arl2-qpcr-ct-values.csv` | `Sheet1` of `Table_4.xlsx`, transcribed |
| `Frontiers-in-Neurology-2025-PMC12611825-10.3389--fneur.2025.1599135-arl2-qpcr-ct-values_sheet2.csv` | `Sheet2`, transcribed |
| `replay.py` | NumPy replay of R's `set.seed(123)` stream; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | checks that need no generator |
| `compare.csv` | published, generated and difference for every value |
| `requirements.txt` | `numpy`, `scipy`, `openpyxl` (the last only for transcribing; not needed to run) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding statement). "The author(s) declare that financial support was received for the research and/or publication of this article. This research project was supported by grants 242102311277, “Exploring the Effective Components and Mechanisms of the Jianpi Bushen Huoxue Recipe for the Treatment of Ischemic Stroke Based on the PI3K/Akt/HIF-1α Signaling Pathway”; 2024ZXZX1017, “Exploring the key substances and mechanisms of action of the Jianpi Bushen Huoxue prescription in the treatment of ischemic stroke based on liquid chromatography-mass spectrometry and transcriptome sequencing”; and Henan Province Traditional Chinese Medicine Inheritance and Innovation Talent Project (Zhongjing Project), Leading Talent in Traditional Chinese Medicine [Yuwei Zhongyi Letter (2021) No. 8]."
