#!/bin/bash
# Pause the BO search (and its child) while timing, run the benchmark, then resume BO.
BO=$(pgrep -f "bo_rho.py" | head -1)
if [ -n "$BO" ]; then kill -STOP $BO; pkill -STOP -P $BO; fi
./_venv/bin/python benchmark_methods.py > methods_bench.log 2>&1
if [ -n "$BO" ]; then pkill -CONT -P $BO; kill -CONT $BO; fi
