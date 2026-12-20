#!/usr/bin/env python3
"""Exact numeric sign/arithmetic replay from P7.1 recorded facts. NOT primary prediction reproduction."""
import argparse,csv,math,hashlib
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--project-root',required=True);a=p.parse_args()
root=Path(a.project_root)
file=root/'outputs/phase7/tables/phase7_cell2_p71_quantitative_comparison_facts_v1.csv'
if not file.is_file():raise SystemExit('Missing original P7.1 frozen comparison facts')
n=0;wrong=[]
with file.open(newline='') as f:
 for row in csv.DictReader(f):
  direction=row.get('metric_direction','')
  if direction not in ('LOWER_IS_BETTER','HIGHER_IS_BETTER'):continue
  try:g=float(row['graph_value']);nong=float(row['non_graph_value']);saved=float(row['graph_advantage_signed'])
  except (ValueError,KeyError):continue
  expected=(nong-g) if direction=='LOWER_IS_BETTER' else (g-nong)
  if not math.isclose(expected,saved,rel_tol=1e-8,abs_tol=1e-9):wrong.append((row.get('metric'),expected,saved))
  n+=1
if n<5 or wrong:raise SystemExit(f'E1 fact arithmetic FAIL: checked={n}, mismatches={wrong[:5]}')
print('PASS: exact metric-direction arithmetic on',n,'archived facts. NOT a replay from model predictions.')
