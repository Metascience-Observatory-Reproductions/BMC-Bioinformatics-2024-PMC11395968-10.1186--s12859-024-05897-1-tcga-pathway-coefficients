"""Regenerate the beta coefficients of Tables S17, S26, S27, S29 and S30 of Additional file 1.

Paper: Lin B, Wang K, Yuan Y, et al. "A novel approach to the analysis of Overall Survival (OS) as
response with Progression-Free Interval (PFI) as condition based on the RNA-seq expression data
in The Cancer Genome Atlas (TCGA)". BMC Bioinformatics 25, 300 (2024).
https://doi.org/10.1186/s12859-024-05897-1

The printed tables are transcribed in coefficient_tables.csv. This script needs only NumPy:

  * Tables S26, S27 (LUNG), S29, S30 (GBMLGG): one NumPy legacy stream, seed 42,
        u = np.random.RandomState(42).random_sample(100)
    LUNG tables use -10 + 15 u  (np.random.uniform(-10, 5)),
    GBMLGG tables use -5 + 15 u (np.random.uniform(-5, 10)).
  * Table S17 (GBMLGG, six pathways): R's set.seed(12); rnorm(n, 0, 5), implemented below from
    R's documented algorithm (Rscript replay.R gives the same numbers from R itself).

Every cell is compared with the printed value at the printed precision (3 decimals). Six cells
of Table S30 are listed in S30_NOT_REPRODUCED; they differ from the draw at their position and
are reported, not counted. Writes compare.csv; exits non-zero if any other cell differs.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 0.5e-3 + 1e-12          # half the printed rounding step (3 decimals)


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
# NumPy, seed 42: draws 0-99 of the legacy stream (positions are 0-based).
u = np.random.RandomState(42).random_sample(100)
lung = -10 + 15 * u          # np.random.uniform(-10, 5, 100) after np.random.seed(42)
gbm = -5 + 15 * u            # np.random.uniform(-5, 10, 100) after np.random.seed(42)

# R, seed 12: rnorm(300, 0, 5); positions here are 0-based (R's x[284] is draw 283).
z5 = 5 * rnorm_std(r_set_seed(12), 300)

ROWS = range(1, 15)
# (table, row, column) -> (stream, 0-based draw)
RECIPE = {}
for r in ROWS:
    RECIPE[('S26', r, 'β1')] = ('numpy42', 'lung', 20 + r - 1 if r <= 13 else 38)
    RECIPE[('S26', r, 'β2')] = ('numpy42', 'lung', 40 + r - 1 if r <= 13 else 58)
    RECIPE[('S27', r, 'β1')] = ('numpy42', 'lung', 60 + r - 1)
    RECIPE[('S27', r, 'β2')] = ('numpy42', 'lung', 80 + r - 1)
    RECIPE[('S29', r, 'β1')] = ('numpy42', 'gbm', 2 * r)          # read row by row: draws 2-29
    RECIPE[('S29', r, 'β2')] = ('numpy42', 'gbm', 2 * r + 1)
    RECIPE[('S30', r, 'β1')] = ('numpy42', 'gbm', 6 + r - 1)
    RECIPE[('S30', r, 'β2')] = ('numpy42', 'gbm', 26 + r - 1)
S17_DRAWS = [283, 284, 288, 289, 290, 291, 292, 293, 294, 295, 296, 297]   # read row by row
for k, d in enumerate(S17_DRAWS):
    RECIPE[('S17', k // 2 + 1, 'β1' if k % 2 == 0 else 'β2')] = ('r12', 'z5', d)

# Cells of Table S30 that differ from the draw at their position (reported, not counted).
S30_NOT_REPRODUCED = {('S30', 2, 'β1'), ('S30', 3, 'β1'), ('S30', 4, 'β1'),
                      ('S30', 12, 'β1'), ('S30', 13, 'β1'), ('S30', 2, 'β2')}

STREAMS = {'lung': lung, 'gbm': gbm, 'z5': z5}
MAPS = {'lung': '-10 + 15*u', 'gbm': '-5 + 15*u', 'z5': '5*z'}

rows = list(csv.DictReader(open(HERE / 'coefficient_tables.csv', encoding='utf-8')))
out, tally, bad, other = [], {}, [], []
for row in rows:
    for col in ('β1', 'β2'):
        key = (row['table'], int(row['row']), col)
        if key not in RECIPE:
            continue
        gen_name, stream, draw = RECIPE[key]
        g = float(STREAMS[stream][draw])
        pub = float(row[col])
        d = pub - g
        ok = abs(d) <= TOL
        claimed = key not in S30_NOT_REPRODUCED
        t = tally.setdefault(row['table'], [0, 0])
        if claimed:
            t[1] += 1
            t[0] += ok
            if not ok:
                bad.append((key, pub, g))
        else:
            other.append((key, row['KEGG Pathway'], pub, g, ok))
        out.append({'table': row['table'], 'page': row['page'], 'row': row['row'],
                    'KEGG Pathway': row['KEGG Pathway'], 'column': col,
                    'generator': {'numpy42': 'NumPy RandomState(42)', 'r12': 'R set.seed(12)'}[gen_name],
                    'draw': draw, 'map': MAPS[stream],
                    'published': row[col], 'generated': repr(g),
                    'diff': '0' if d == 0 else f'{d:.2e}'})

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

for tab in ('S26', 'S27', 'S29', 'S30', 'S17'):
    ok, n = tally[tab]
    print(f'Table {tab}: {ok} of {n} cells reproduced')
print('Table S30 cells that differ from the draw at their position (not counted):')
for (tab, r, col), name, pub, g, ok in other:
    print(f'  row {r:2d} {name:<26s} {col}: published {pub:7.3f}, draw {g:7.3f}')
for (tab, r, col), pub, g in bad:
    print(f'MISMATCH {tab} row {r} {col}: published {pub}, generated {g}')
n_ok = sum(t[0] for t in tally.values())
n_all = sum(t[1] for t in tally.values())
print(f'{n_ok} of {n_all} claimed cells reproduced at the printed precision (3 decimals).')
sys.exit(0 if n_ok == n_all else 1)
