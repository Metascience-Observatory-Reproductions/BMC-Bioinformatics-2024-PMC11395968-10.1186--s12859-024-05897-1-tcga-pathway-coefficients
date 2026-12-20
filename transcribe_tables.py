"""Transcribe the frailty-model coefficient tables (S14-S36) and Table S25 from Additional file 1.

Reads sources/12859_2024_5897_MOESM1_ESM.pdf (Additional file 1 of the article, from the journal
or Europe PMC) with PyMuPDF and writes
  coefficient_tables.csv  one row per pathway of every beta1/beta2 table (S14-S36), printed text
  table_headers.csv       the lambda/rho/theta values printed in each table's header line
  table_s25_lung.csv      Table S25 (four comparison models, LUNG), p-value and coefficient
The committed CSVs were written by this script and checked against the PDF by eye.
"""
import csv
import re
import sys
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PDF = HERE / 'sources' / '12859_2024_5897_MOESM1_ESM.pdf'


def caption_info(caption):
    model = 'exponential' if 'exponential-baseline' in caption else 'Weibull'
    dataset = re.search(r'in (LUNG|GBMLGG|SKCM|BRCA) dataset', caption.replace('\n', ' ')).group(1)
    pathways = 'fourteen' if 'fourteen' in caption.replace('-\n', '').replace('\n', ' ') else 'not highly correlated'
    return model, dataset, pathways


def main():
    if not PDF.exists():
        sys.exit(f'{PDF.relative_to(HERE)} not found: download Additional file 1 first')
    doc = fitz.open(PDF)
    coef, headers, s25 = [], [], []
    for pno, page in enumerate(doc, start=1):
        lines = [x.strip() for x in page.get_text().split('\n')]
        i = 0
        while i < len(lines):
            if lines[i].startswith('KEGG Pathway (') and lines[i + 1] == 'β1':
                header = lines[i]
                i += 4
                rows = []
                while not lines[i].startswith('Table S'):
                    rows.append(lines[i:i + 4])
                    i += 4
                table = re.match(r'Table (S\d+)', lines[i]).group(1)
                caption = '\n'.join(lines[i:i + 4])
                model, dataset, pathways = caption_info(caption)
                for k, (name, b1, b2, pc) in enumerate(rows, start=1):
                    p, sign = re.match(r'(\d+\.\d+)\(([+-])\)', pc).groups()
                    coef.append({'table': table, 'page': pno, 'dataset': dataset, 'model': model,
                                 'pathways': pathways, 'row': k, 'KEGG Pathway': name,
                                 'β1': b1, 'β2': b2, 'P-value': p, 'Correlation': sign})
                for par, val in re.findall(r'(λ1|λ2|ρ1|ρ2|θ) = (\d+\.\d+)', header):
                    headers.append({'table': table, 'page': pno, 'parameter': par, 'value': val})
            i += 1
        if 'Table S25:' in page.get_text():
            cols = ['Cox1', 'Coxtime', 'Regression1', 'Regression2']
            j = lines.index('Regression2') + 1
            k = 1
            while not lines[j].startswith('Table S25'):
                name = lines[j]
                for c, cell in zip(cols, lines[j + 1:j + 5]):
                    p, b = re.match(r'(\d+\.\d+)\((-?\d+\.\d+)\)', cell).groups()
                    s25.append({'row': k, 'KEGG Pathway': name, 'model': c, 'P-value': p, 'coefficient': b})
                j += 5
                k += 1
    for name, rows in (('coefficient_tables.csv', coef), ('table_headers.csv', headers),
                       ('table_s25_lung.csv', s25)):
        with open(HERE / name, 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f'{name}: {len(rows)} rows')


if __name__ == '__main__':
    main()
