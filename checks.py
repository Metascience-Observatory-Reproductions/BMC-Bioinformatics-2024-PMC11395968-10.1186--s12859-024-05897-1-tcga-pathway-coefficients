"""Consistency checks on the coefficient tables of Additional file 1 (no generator needed
except where a check compares with the same seed-42 / seed-12 draws replay.py uses).

Reads coefficient_tables.csv, table_headers.csv, table_s25_lung.csv, refit_lung.csv and
compare.csv (run replay.py first). Prints numbered observations.
"""
import csv
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def load(name):
    return list(csv.DictReader(open(HERE / name, encoding='utf-8')))


coef = load('coefficient_tables.csv')
headers = load('table_headers.csv')
s25 = load('table_s25_lung.csv')
refit = load('refit_lung.csv')
compare = load('compare.csv')
by_table = {}
for r in coef:
    by_table.setdefault(r['table'], []).append(r)

u = np.random.RandomState(42).random_sample(400)
lung = np.round(-10 + 15 * u, 3)
gbm = np.round(-5 + 15 * u, 3)

print('1. Where the reproduced cells sit in the seed-42 stream (draws 0-99 as a 5 x 20 array)')
for tab in ('S26', 'S27', 'S29', 'S30'):
    for col in ('β1', 'β2'):
        draws = [int(c['draw']) for c in compare if c['table'] == tab and c['column'] == col]
        if tab == 'S29':
            print(f'   {tab} {col}: draws {draws} (the table read row by row is draws 2-29)')
            continue
        print(f'   {tab} {col}: draws {draws[0]}-{draws[-1]} ({len(draws)} cells): array row {draws[0] // 20}, '
              f'columns {[d % 20 for d in draws]}')
print('   S26 row 14 (cell cycle) takes draw 38 (beta1) and 58 (beta2): column 18 of array rows 1 and 2.')
print('   S30 takes columns 6-19 of array rows 0 and 1; S26 and S27 start at column 0 of rows 1-4.')

print('\n2. Table S30 repeats Table S29: the same draws, read in another order')
s29_vals = [v for r in by_table['S29'] for v in (r['β1'], r['β2'])]
s30_cells = [(r['row'], col, r[col]) for r in by_table['S30'] for col in ('β1', 'β2')]
same = [c for c in s30_cells if c[2] in s29_vals]
print(f'   {len(same)} of {len(s30_cells)} printed S30 beta cells equal a printed S29 beta cell '
      f'(S29 is read row by row from draw 2, S30 column by column from draws 6 and 26).')
print(f'   S29 and S30 are different models (exponential and Weibull baselines) fitted to the same '
      f'GBMLGG data; their headers differ: S29 {[h["value"] for h in headers if h["table"] == "S29"]}, '
      f'S30 {[h["value"] for h in headers if h["table"] == "S30"]}.')

print('\n3. The six S30 cells that differ from the draw at their position')
gbm_full = -5 + 15 * u
for r in by_table['S30']:
    k = int(r['row'])
    for col, d in (('β1', 6 + k - 1), ('β2', 26 + k - 1)):
        pub = float(r[col])
        if abs(pub - gbm_full[d]) > 0.0005:
            near = int(np.argmin(np.abs(gbm_full[:100] - pub)))
            print(f'   row {k:2d} {r["KEGG Pathway"]:<22s} {col}: printed {pub:6.3f}; draw {d} = '
                  f'{gbm_full[d]:6.3f} (difference {pub - gbm_full[d]:+.3f}); closest of draws 0-99 is '
                  f'draw {near} = {gbm_full[near]:.3f}')

print('\n4. Header parameters of the four tables')
lung_full = -10 + 15 * u
for h in headers:
    if h['table'] not in ('S26', 'S27', 'S29', 'S30'):
        continue
    v = float(h['value'])
    hits = [(m, int(i)) for m, arr in (('-10+15u', lung[:100]), ('-5+15u', gbm[:100]))
            for i in np.where(np.isclose(arr, v))[0]]
    print(f'   {h["table"]} {h["parameter"]} = {h["value"]}: '
          + (', '.join(f'equals draw {i} as {m}' for m, i in hits) if hits else 'equals none of draws 0-99'))

print('\n5. Other coefficient tables against the same streams (all beta and P-value cells)')
other = [t for t in by_table if t not in ('S17', 'S26', 'S27', 'S29', 'S30')]
n_cells = n_hit = 0
for t in other:
    for r in by_table[t]:
        for col in ('β1', 'β2'):
            v = float(r[col])
            n_cells += 1
            n_hit += bool(np.isclose(lung[:200], v).any() or np.isclose(gbm[:200], v).any())
expected = n_cells * 2 * 200 * 0.001 / 15
print(f'   Tables {", ".join(other)}: {n_hit} of {n_cells} beta cells equal one of seed-42 draws 0-199 '
      f'under -10+15u or -5+15u; about {expected:.1f} expected by coincidence.')
pv = [float(r['P-value']) for r in coef]
pv_hit = sum(np.isclose(np.round(u[:200], 3), v).any() for v in pv)
print(f'   P-value column, all 16 tables: {pv_hit} of {len(pv)} cells equal one of draws 0-199 as u; '
      f'about {len(pv) * 200 * 0.001:.0f} expected by coincidence.')
print('   rngdetect screen of every beta column (and row-by-row reading) of the 12 tables with 6 or '
      'more rows: see screen/screen_hits.csv; only S17, S26, S27, S29, S30 are reported.')

print('\n6. Printed precision')
for t in sorted(by_table, key=lambda x: int(x[1:])):
    vals = [r[col] for r in by_table[t] for col in ('β1', 'β2')]
    zeros = sum(v.endswith('0') for v in vals)
    print(f'   {t}: {zeros} of {len(vals)} beta cells end in 0 at the third decimal')
print('   (about one in ten expected).')

print('\n7. Refit with the authors\' code and data (refit_lung.R on LUNG.txt from their repository)')
cox_pub = {r['KEGG Pathway']: r for r in s25 if r['model'] == 'Cox1'}
order = [r['KEGG Pathway'] for r in by_table['S26']]
n_coef = n_p = 0
for name, rf in zip(order, refit):
    pub = cox_pub[name]
    n_coef += f'{float(rf["cox1_coef"]):.3f}' == pub['coefficient']
    n_p += f'{float(rf["cox1_p"]):.3f}' == pub['P-value']
print(f'   Table S25 Cox1 (14-pathway Cox model, LUNG): {n_coef} of 14 coefficients and {n_p} of 14 '
      f'p-values equal the refit to 3 decimals, so LUNG.txt holds the data behind the LUNG tables.')
for tab, c1, c2 in (('S26', 'exp_beta1', 'exp_beta2'), ('S27', 'weibull_beta1', 'weibull_beta2')):
    d = [abs(float(r['β1']) - float(f[c1])) for r, f in zip(by_table[tab], refit)] + \
        [abs(float(r['β2']) - float(f[c2])) for r, f in zip(by_table[tab], refit)]
    eq = sum(x < 0.0005 for x in d)
    print(f'   Table {tab}: {eq} of 28 printed betas equal the refit; median |printed - refit| = '
          f'{np.median(d):.2f}, largest {max(d):.2f}.')

print('\n8. Correlation signs printed beside the betas')
for t in sorted(by_table, key=lambda x: int(x[1:])):
    rows_ = by_table[t]
    a1 = sum((float(r['β1']) > 0) == (r['Correlation'] == '+') for r in rows_)
    a2 = sum((float(r['β2']) > 0) == (r['Correlation'] == '+') for r in rows_)
    print(f'   {t}: the sign in parentheses agrees with the sign of beta1 in {a1} of {len(rows_)} rows, '
          f'with beta2 in {a2} of {len(rows_)}.')

print('\n9. Table S17 and R set.seed(12)')
s17 = [c for c in compare if c['table'] == 'S17']
print(f'   {len(s17)} cells, read row by row, equal 5 * rnorm draws {[int(c["draw"]) for c in s17]} '
      f'(0-based; R positions {[int(c["draw"]) + 1 for c in s17]}). Draws 285-287 are not in the table.')
print(f'   Largest |printed - generated| in S17: {max(abs(float(c["diff"])) for c in s17):.2e}.')
