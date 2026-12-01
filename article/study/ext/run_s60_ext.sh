#!/bin/sh
# k=1,2 for the scan figure (8 cases), then overlap 16/32 and adaptive at k=3,6 on the other 52 cases of S60
cd "$(dirname "$0")/.."
PY=../../msspec_standard/_venv/bin/python
HARD=$($PY -c "import csv;print(','.join(x['id'] for x in csv.DictReader(open('ext/kernels.csv'))))")
REST=$($PY -c "
import csv,run_study as S
h={x['id'] for x in csv.DictReader(open('ext/kernels.csv'))}
print(','.join(r['id'] for r in S.all_cases() if r['id'] not in h))")
$PY run_ext.py --ids "$HARD" --cfg 0.8:0:16:0 --k 1,2
$PY run_ext.py --ids "$REST" --cfg 0.8:0:0:1,0.8:0:16:0,0.8:0:32:0 --k 3,6
echo S60_EXT_DONE
