# Reproducing data in "A novel approach to the analysis of Overall Survival (OS) as response with Progression-Free Interval (PFI) as condition based on the RNA-seq expression data in The Cancer Genome Atlas (TCGA)" with a random number generator

**Summary**

- 106 of the 112 β1/β2 coefficients in supplementary Tables S26, S27 (LUNG), S29 and S30
  (GBMLGG) equal NumPy's legacy generator with seed 42: `np.random.uniform(-10, 5)` for the LUNG
  tables and `np.random.uniform(-5, 10)` for the GBMLGG tables, from a single stream of 100 draws.
- All 12 β1/β2 coefficients of Table S17 (GBMLGG, six pathways) equal R's `set.seed(12);
  rnorm(300, 0, 5)`, read row by row.
- The tables present these numbers as the fitted coefficients of the frailty prediction models
  for the TCGA cohorts. The paper does not say they were simulated.
- With the authors' LUNG data, a Cox model with the fourteen pathways (the authors' `coxph` call,
  fitted to all 306 patients) reproduces the Cox1 column of Table S25 exactly (14 of 14
  coefficients and p-values), but the frailty-model fit from the authors' code gives none of the
  28 printed β values of Tables S26 or S27.
- Table S30 reuses the same draws as Table S29, read in a different order; six of its cells
  differ from the draw at their position.

**Paper.** Lin B, Wang K, Yuan Y, Wang Y, Liu Q, Wang Y, Sun J, Wang W, Wang H, Zhou S, Jin K,
Zhang M, Lai Y. "A novel approach to the analysis of Overall Survival (OS) as response with
Progression-Free Interval (PFI) as condition based on the RNA-seq expression data in The Cancer
Genome Atlas (TCGA)." *BMC Bioinformatics* 2024; 25: 300.
[doi:10.1186/s12859-024-05897-1](https://doi.org/10.1186/s12859-024-05897-1) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC11395968).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download Additional file 1 of the article,
   `12859_2024_5897_MOESM1_ESM.pdf`, from the article page
   (https://doi.org/10.1186/s12859-024-05897-1, "Supplementary Information") or directly from
   https://static-content.springer.com/esm/art%3A10.1186%2Fs12859-024-05897-1/MediaObjects/12859_2024_5897_MOESM1_ESM.pdf.
   The values are the β1 and β2 columns of Table S17 (page 40), Table S26 (page 46),
   Table S27 (page 47), Table S29 (page 49) and Table S30 (page 50): 14 pathway rows each
   (6 rows in S17). `coefficient_tables.csv` in this repository is a transcription of all 16
   coefficient tables of the file (S14-S36), so you can check it against the PDF.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/BMC-Bioinformatics-2024-PMC11395968-10.1186--s12859-024-05897-1-tcga-pathway-coefficients.git
   cd BMC-Bioinformatics-2024-PMC11395968-10.1186--s12859-024-05897-1-tcga-pathway-coefficients
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy
   versions, and a NumPy implementation of R's `set.seed()`/`rnorm()`. For the R version, install
   R (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S26: 28 of 28 cells reproduced
   Table S27: 28 of 28 cells reproduced
   Table S29: 28 of 28 cells reproduced
   Table S30: 22 of 22 cells reproduced
   Table S17: 12 of 12 cells reproduced
   Table S30 cells that differ from the draw at their position (not counted):
     row  2 TGF-beta signaling         β1: published   7.523, draw   7.993
     row  2 TGF-beta signaling         β2: published   2.224, draw   2.714
     row  3 JAK-STAT signaling         β1: published   4.014, draw   4.017
     row  4 MAPK signaling             β1: published   5.616, draw   5.621
     row 12 apoptosis                  β1: published   4.861, draw   2.871
     row 13 p53 signaling              β1: published   1.702, draw   1.479
   118 of 118 claimed cells reproduced at the printed precision (3 decimals).
   ```
   Success is the last line `118 of 118 ...` and exit status 0. The script writes `compare.csv`
   with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** In any Python session with NumPy:
   ```python
   import numpy as np
   np.random.seed(42)
   lung = np.random.uniform(-10, 5, 100)
   print(np.round(lung[20:24], 3))   # Table S26, beta1, rows 1-4
   print(np.round(lung[80:83], 3))   # Table S27, beta2, rows 1-3
   ```
   prints
   ```
   [-0.822 -7.908 -5.618 -4.505]
   [ 2.947 -0.651 -5.037]
   ```
   These are Table S26, β1 column: Wnt signaling -0.822, TGF-beta signaling -7.908, JAK-STAT
   signaling -5.618, MAPK signaling -4.505; and Table S27, β2 column: Wnt signaling 2.947,
   TGF-beta signaling -0.651, JAK-STAT signaling -5.037.
6. **The other language.** `Rscript replay.R` regenerates the same cells in base R (S17 with R's
   own `rnorm`, the NumPy stream rebuilt from `mt19937_seed42_state.txt`) and ends with
   `118 of 118 claimed cells reproduced in R.`

## Tables

Additional file 1 holds, for each of four TCGA cohorts (LUNG, GBMLGG, SKCM, BRCA), the
coefficients of the prediction models compared in the article, once with pathway scores "that are
not highly correlated" (Tables S13-S24) and once with all "fourteen pathway scores" (Tables
S25-S36). The captions of the reproduced tables read:

- Table S26: "Coefficients of exponential-baseline-based prediction models which were constructed
  using fourteen pathway scores in LUNG dataset. The symbols in parentheses represent the positive
  or negative dependence of the pathway on the OS, while the values outside the parentheses are
  the p-values." Table S27 is the same for the "Weibull-baseline-based prediction models" in LUNG;
  Tables S29 and S30 are the same two models "in GBMLGG dataset". (Additional file 1.)
- Table S17: "Coefficients of exponential-baseline-based prediction models which were constructed
  using pathway scores that are not highly correlated in GBMLGG dataset." (Additional file 1.)

The article points readers to these tables from its predictive-performance analysis: "(Please see
Table S16–S18 in the supplementary materials for the related details, including the Cox 1 model,
the Cox time model, the Regression 1 model, the Regression 2 model, the exponential-baseline-based
model, the Weibull-baseline-based model.)" The data are described in the Availability of data and
materials section: "For each type of tumor, we downloaded TCGA genomic data and survival data based
on the following dataset ID from UCSC Xena Browser". The article also states: "The code used in
this study is available at https://github.com/1LinBo/Survival/tree/main."

Additional file 1 also has simulation studies (sections "Simulation: The Impact of Censoring",
"Likelihood Ratio Test (Null Distribution)", "Likelihood Ratio Test (Power)", "Performance of
The Parameter Estimation", "Simulation: Comparison with Regression"), which describe simulated
covariates, frailties and survival times for testing the likelihood-ratio test, parameter
estimation and the comparison with regression models. They do not refer to the TCGA prediction models of Tables S13-S36. The authors'
repository contains R and SAS code; its R scripts use `set.seed(111)` and `runif(-1, 1)`
starting values, its SAS simulation code uses `UNIFORM(0)`, and none of its files calls NumPy,
seed 42 or seed 12.

## Finding

The LUNG and GBMLGG frailty-model tables (Python, NumPy legacy generator):

```python
import numpy as np

# LUNG tables: seed 42, 100 uniform draws on [-10, 5)
np.random.seed(42)
lung = np.random.uniform(-10, 5, 100)

# Table S26 (LUNG, exponential baseline), rows 1-14 = Wnt signaling to cell cycle
s26_beta1 = []
s26_beta2 = []
for row in range(13):                     # rows 1-13: draws 20-32 and 40-52
    s26_beta1.append(lung[20 + row])
    s26_beta2.append(lung[40 + row])
s26_beta1.append(lung[38])                # row 14, cell cycle: draw 38
s26_beta2.append(lung[58])                # row 14, cell cycle: draw 58

# Table S27 (LUNG, Weibull baseline), rows 1-14
s27_beta1 = lung[60:74]                   # draws 60-73
s27_beta2 = lung[80:94]                   # draws 80-93

# GBMLGG tables: the same seed, 100 uniform draws on [-5, 10)
np.random.seed(42)
gbm = np.random.uniform(-5, 10, 100)

# Table S29 (GBMLGG, exponential baseline), filled row by row from draw 2
s29_beta1 = []
s29_beta2 = []
for row in range(14):
    s29_beta1.append(gbm[2 + 2 * row])    # draws 2, 4, 6, up to 28
    s29_beta2.append(gbm[3 + 2 * row])    # draws 3, 5, 7, up to 29

# Table S30 (GBMLGG, Weibull baseline); 6 printed cells differ from these draws
s30_beta1 = gbm[6:20]                     # draws 6-19
s30_beta2 = gbm[26:40]                    # draws 26-39

for name, column in [("S26 beta1", s26_beta1), ("S26 beta2", s26_beta2),
                     ("S27 beta1", s27_beta1), ("S27 beta2", s27_beta2),
                     ("S29 beta1", s29_beta1), ("S29 beta2", s29_beta2),
                     ("S30 beta1", s30_beta1), ("S30 beta2", s30_beta2)]:
    print(name, np.round(column, 3).tolist())
```

Table S17 (R, the language of the authors' code):

```r
# Table S17 (GBMLGG, six pathways, exponential baseline), filled row by row
set.seed(12)
z <- rnorm(300, 0, 5)
cells <- z[c(284, 285, 289:298)]          # R positions 284-285 and 289-298
s17 <- matrix(round(cells, 3), ncol = 2, byrow = TRUE,
              dimnames = list(c("TGF-beta signaling", "MAPK signaling", "ECM-receptor interaction",
                                "adherens junction", "mTOR signaling", "PPAR signaling"),
                              c("beta1", "beta2")))
print(s17)
```

- **Ranges.** LUNG coefficients are uniform on [-10, 5), GBMLGG coefficients (S29, S30) uniform
  on [-5, 10): the same 100 draws `u`, mapped as `-10 + 15u` and `-5 + 15u`. Table S17 is
  normal with mean 0 and standard deviation 5.
- **Stream positions (seed 42, 0-based).** Read as a 5 × 20 array, the 100 draws give one row
  per coefficient column: S26 β1 and β2 are columns 0-12 and 18 of rows 1 and 2; S27 β1 and β2
  are columns 0-13 of rows 3 and 4; S30 β1 and β2 are columns 6-19 of rows 0 and 1. S29 is
  draws 2-29 read row by row (β1, β2, β1, β2, …).
- **Reuse.** S29 and S30 use overlapping draws (2-29 and 6-19, 26-39), so 12 of the 28 S30 cells
  repeat a printed S29 cell, in a different row.
- **Table S17 (R, seed 12).** Draws 283-284 and 288-297 (0-based); draws 285-287 are not in
  the table.
- **Precision.** Every cell is reproduced at the printed 3 decimals; the largest difference is
  under 0.0005.
- **Disclosure.** Neither the article nor Additional file 1 says these coefficients were
  simulated, and the authors' code does not generate them.
- Run and check it as in "How to reproduce".

## Published vs generated values

First and last rows of each table, built from `compare.csv` (draw = 0-based stream position;
seed 42 for S26-S30, R seed 12 for S17). `compare.csv` has all 124 cells.

<table>
<tr><th rowspan="2">Table</th><th rowspan="2">Row</th><th rowspan="2">KEGG Pathway</th><th colspan="3">β1</th><th colspan="3">β2</th></tr>
<tr><th>published</th><th>generated</th><th>draw</th><th>published</th><th>generated</th><th>draw</th></tr>
<tr><td>S26 (LUNG, exponential)</td><td>1</td><td>Wnt signaling</td><td>-0.822</td><td>-0.822</td><td>20</td><td>-8.169</td><td>-8.169</td><td>40</td></tr>
<tr><td>S26 (LUNG, exponential)</td><td>2</td><td>TGF-beta signaling</td><td>-7.908</td><td>-7.908</td><td>21</td><td>-2.572</td><td>-2.572</td><td>41</td></tr>
<tr><td>S26 (LUNG, exponential)</td><td>13</td><td>p53 signaling</td><td>-9.024</td><td>-9.024</td><td>32</td><td>4.092</td><td>4.092</td><td>52</td></tr>
<tr><td>S26 (LUNG, exponential)</td><td>14</td><td>cell cycle</td><td>0.263</td><td>0.263</td><td>38</td><td>-9.322</td><td>-9.322</td><td>58</td></tr>
<tr><td>S27 (LUNG, Weibull)</td><td>1</td><td>Wnt signaling</td><td>-4.170</td><td>-4.170</td><td>60</td><td>2.947</td><td>2.947</td><td>80</td></tr>
<tr><td>S27 (LUNG, Weibull)</td><td>2</td><td>TGF-beta signaling</td><td>-5.930</td><td>-5.930</td><td>61</td><td>-0.651</td><td>-0.651</td><td>81</td></tr>
<tr><td>S27 (LUNG, Weibull)</td><td>13</td><td>p53 signaling</td><td>-9.917</td><td>-9.917</td><td>72</td><td>1.412</td><td>1.412</td><td>92</td></tr>
<tr><td>S27 (LUNG, Weibull)</td><td>14</td><td>cell cycle</td><td>2.232</td><td>2.232</td><td>73</td><td>-1.581</td><td>-1.581</td><td>93</td></tr>
<tr><td>S29 (GBMLGG, exponential)</td><td>1</td><td>Wnt signaling</td><td>5.980</td><td>5.980</td><td>2</td><td>3.980</td><td>3.980</td><td>3</td></tr>
<tr><td>S29 (GBMLGG, exponential)</td><td>2</td><td>TGF-beta signaling</td><td>-2.660</td><td>-2.660</td><td>4</td><td>-2.660</td><td>-2.660</td><td>5</td></tr>
<tr><td>S29 (GBMLGG, exponential)</td><td>13</td><td>p53 signaling</td><td>-2.005</td><td>-2.005</td><td>26</td><td>2.714</td><td>2.714</td><td>27</td></tr>
<tr><td>S29 (GBMLGG, exponential)</td><td>14</td><td>cell cycle</td><td>3.886</td><td>3.886</td><td>28</td><td>-4.303</td><td>-4.303</td><td>29</td></tr>
<tr><td>S30 (GBMLGG, Weibull)</td><td>1</td><td>Wnt signaling</td><td>-4.129</td><td>-4.129</td><td>6</td><td>-2.005</td><td>-2.005</td><td>26</td></tr>
<tr><td>S30 (GBMLGG, Weibull)</td><td>5</td><td>ECM-receptor interaction</td><td>-4.691</td><td>-4.691</td><td>10</td><td>4.113</td><td>4.113</td><td>30</td></tr>
<tr><td>S30 (GBMLGG, Weibull)</td><td>11</td><td>VEGF signaling</td><td>-0.436</td><td>-0.436</td><td>16</td><td>-0.431</td><td>-0.431</td><td>36</td></tr>
<tr><td>S30 (GBMLGG, Weibull)</td><td>14</td><td>cell cycle</td><td>-0.632</td><td>-0.632</td><td>19</td><td>1.602</td><td>1.602</td><td>39</td></tr>
<tr><td>S17 (GBMLGG, six pathways)</td><td>1</td><td>TGF-beta signaling</td><td>-0.760</td><td>-0.760</td><td>283</td><td>5.686</td><td>5.686</td><td>284</td></tr>
<tr><td>S17 (GBMLGG, six pathways)</td><td>2</td><td>MAPK signaling</td><td>-4.410</td><td>-4.410</td><td>288</td><td>4.726</td><td>4.726</td><td>289</td></tr>
<tr><td>S17 (GBMLGG, six pathways)</td><td>5</td><td>mTOR signaling</td><td>-9.715</td><td>-9.715</td><td>294</td><td>-3.191</td><td>-3.191</td><td>295</td></tr>
<tr><td>S17 (GBMLGG, six pathways)</td><td>6</td><td>PPAR signaling</td><td>-1.538</td><td>-1.538</td><td>296</td><td>3.649</td><td>3.649</td><td>297</td></tr>
</table>

## Blocks by seed

Two generators and two seeds: NumPy's legacy `RandomState` with seed 42, and R's default
Mersenne Twister with seed 12.

| seed | generator | blocks | cells | draws used (0-based) | where |
|---|---|---|---|---|---|
| 42 | NumPy `uniform(-10, 5)` | 4 | 56 | 20-32, 38, 40-52, 58, 60-73, 80-93 | S26 β1, β2; S27 β1, β2 |
| 42 | NumPy `uniform(-5, 10)` | 3 | 50 | 2-29 (S29); 6-19, 26-39 (S30) | S29 row by row; S30 β1, β2 (22 of 28 cells) |
| 12 | R `rnorm(0, 5)` | 1 | 12 | 283-284, 288-297 | S17 row by row |
| **total** | | **8** | **118** | | |

The seed-42 stream is restarted for the GBMLGG tables, so S29 and S30 share draws with S26
(draws 20-39). No reproduced cell uses draws 0-1, 33-37, 53-57, 59, 74-79 or 94-99 under the
`-10 + 15u` map.

## Supporting observations (`python checks.py`)

1. **The authors' data reproduce the Cox1 column of Table S25 but not Tables S26 and S27.**
   `refit_lung.R` runs the authors' likelihoods, training split and random restarts on `LUNG.txt`
   from their repository (306 patients). The 14-pathway Cox model, fitted to all 306 patients
   (the authors' `Cox1-predict.R` fits it to the 65% training split instead, which does not give
   the printed values), gives 14 of 14 printed Table S25 "Cox1" coefficients and p-values to 3
   decimals, so the file holds the data behind the LUNG tables. The
   exponential and Weibull frailty fits give 0 of 28 printed β values for S26 and 0 of 28 for
   S27 (median difference 6.00 and 5.25). The refit's baseline and frailty parameters run to
   extreme values (`refit_lung.R` prints θ above 10^180 for both models), against printed
   headers of λ1 = 2.258, θ = 1.555 (S26) and λ1 = 1.569, θ = 1.635 (S27).
2. **Table S30 repeats Table S29.** 12 of the 28 printed S30 cells equal a printed S29 cell:
   S29 is draws 2-29 read row by row, S30 is draws 6-19 and 26-39 read down the columns. The two
   tables are different models (exponential and Weibull baselines) with different header
   parameters (S29: λ1 = 1.120, λ2 = 0.992, θ = 2.132; S30: λ1 = 0.754, λ2 = 13.684, ρ1 = 2.196,
   ρ2 = 2.554, θ = 1.884).
3. **Header parameters.** In Table S27's header, λ1 = 1.569 and ρ1 = 0.603 equal draws 76 and
   74 of the `-10 + 15u` stream, between the β1 block (60-73) and the β2 block (80-93). None of
   the other 14 header values of S26, S27, S29 and S30 equals any of draws 0-99. The two header
   values are not counted as reproduced.
4. **The other tables do not match.** In the 11 other β tables (S14, S15, S18, S20, S21, S23,
   S24, S32, S33, S35, S36), 6 of 168 β cells equal one of seed-42 draws 0-199 under either map,
   against about 4.5 expected by coincidence. The P-value columns of all 16 tables match no
   better than chance (25 of 146 against about 29). An `rngdetect` screen of every β column and
   row-by-row reading of the 12 tables with six or more rows (68 sequences,
   `screen/screen_hits.csv`) reports only S17, S26, S27, S29 and S30.
5. **Printed precision.** All 12 β values of Table S20 (SKCM, exponential) end in 0 at the third
   decimal (4.580, -8.760, …), against about one in ten expected; the other tables have 0-4 such
   cells.

## Not explained

- **Six cells of Table S30** differ from the draw at their position: TGF-beta signaling β1
  7.523 (draw 7.993) and β2 2.224 (draw 2.714); JAK-STAT signaling β1 4.014 (draw 4.017); MAPK
  signaling β1 5.616 (draw 5.621); apoptosis β1 4.861 (draw 2.871); p53 signaling β1 1.702
  (draw 1.479). Three differ by 0.003-0.005 and three by 0.22-1.99. No other draw of the stream
  was found for them.
- **Gaps in the streams.** Table S26 row 14 uses draws 38 and 58 instead of 33 and 53; Table S17
  skips R draws 285-287. Why these positions were taken is not known.
- **P-values, correlation signs and the header parameters** (except the two in observation 3)
  are not reproduced by either stream.
- **Tables S32-S36 and the other "not highly correlated" tables** do not match any generator in
  the screen's index; whether they are fitted estimates was not checked, because the authors'
  repository contains only the LUNG data.

## Open checks

- Refit the GBMLGG models (Tables S17, S29, S30) from the UCSC Xena data named in the article.
- Whether the AUC curves of Figures S5-S8, which are computed from these prediction models, can
  be reproduced from the printed coefficients.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen of Additional
  file 1, 2026-12-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 12859_2024_5897_MOESM1_ESM.pdf [page 46], | `np.random.seed(42)`, then `-10 + 15 * np.random.random_sample(33)` | `rng(42)`, then `-10 + 15 * rand(33, 1)` | 20–32 | 13 of 13 |
| F1B2 | 12859_2024_5897_MOESM1_ESM.pdf [page 46], | `np.random.seed(42)`, then `-10 + 15 * np.random.random_sample(53)` | `rng(42)`, then `-10 + 15 * rand(53, 1)` | 40–52 | 13 of 13 |
| F2B1 | 12859_2024_5897_MOESM1_ESM.pdf [page 47], | `np.random.seed(42)`, then `-10 + 15 * np.random.random_sample(74)` | `rng(42)`, then `-10 + 15 * rand(74, 1)` | 60–73 | 14 of 14 |
| F2B2 | 12859_2024_5897_MOESM1_ESM.pdf [page 47], | `np.random.seed(42)`, then `-10 + 15 * np.random.random_sample(94)` | `rng(42)`, then `-10 + 15 * rand(94, 1)` | 80–93 | 14 of 14 |
| F3B1 | 12859_2024_5897_MOESM1_ESM.pdf [page 50], | `np.random.seed(42)`, then `-5 + 15 * np.random.random_sample(40)` | `rng(42)`, then `-5 + 15 * rand(40, 1)` | 28–39 | 12 of 12 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `coefficient_tables.csv` | all 16 β1/β2 tables of Additional file 1 (S14-S36), as printed |
| `table_headers.csv` | the λ, ρ, θ values in each table's header |
| `table_s25_lung.csv` | Table S25 (four comparison models, LUNG) |
| `transcribe_tables.py` | writes the three CSVs above from Additional file 1 |
| `replay.py` | regenerates the 118 cells with NumPy only; writes `compare.csv` |
| `replay.R` | the same in base R |
| `mt19937_seed42_state.txt` | NumPy's Mersenne Twister state for seed 42, read by `replay.R` |
| `compare.csv` | published, generated and difference for every cell of S17, S26, S27, S29, S30 |
| `checks.py` | the supporting observations |
| `refit_lung.R`, `refit_lung.csv` | refit of the LUNG models with the authors' code on their `LUNG.txt` |
| `screen/` | `rngdetect` screen input (β columns, row-by-row readings) and its hits |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

`Rscript refit_lung.R <folder>` needs `LUNG.txt` from https://github.com/1LinBo/Survival in
`<folder>`.

**Funding stated** (Funding). "YL was partially supported by a start-up fund from the University of Science and Technology of China. KJ was partially supported by Anhui Major Science and Technology Project under grant number 2020b07050001. MZ was partially supported by the National Natural Science Foundation of China under grant number 12126604 and R &D project of Pazhou Lab (Huangpu) under Grant2023K0609."
