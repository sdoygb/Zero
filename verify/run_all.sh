#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export ZERO_AME="$PWD/verify/data/ame2020_mass_1.mas20.txt"
export ZERO_AME_OUT="$PWD/verify/out/zb125_ame.json"
export ZERO_TC_MATCH="$PWD/verify/data/experimental_tc.json"
export ZERO_TC_OUT="$PWD/verify/out/zb072_tc.json"
export ZERO_BUDGET_OUT="$PWD/verify/out/zb066.json"
mkdir -p verify/out
python3 ZeroGPU/src/zb042_ame_structure_check.py > verify/out/zb125.log 2>&1
python3 ZeroGPU/src/zb072_tc_exp_holdout.py > verify/out/zb072.log 2>&1
python3 verify/zb066_budget.py > verify/out/zb066.log 2>&1
python3 verify/summary.py
