#!/bin/sh
set -eu
cd "$(dirname "$0")"
for file in residual5.py frac11/check_reserves.py adversary11/reserve_cycle.py balance.py audit_v11.py cuts11/regcheck.py frac_43.py adversary11/partition_checks.py adversary11/check.py frac11/check_giant.py frac11/check_transfer.py audit_residual7.py reduce_cones.py weighted_v11_check.py auditE.py weightedE_check.py adversary11/checkE.py frac11/check_gap.py frac11/check_gap_sharper.py conditional.py separation.py ; do
  echo "== $file =="
  python3 -B "$file"
done
