#!/usr/bin/env bash
set -euo pipefail

# Reward 0 is written first, so every failure path (including a crash below) leaves reward 0.
mkdir -p /logs/verifier
echo 0 > /logs/verifier/reward.txt
chown root:root /logs /logs/verifier 2>/dev/null || true
chmod 0700 /logs/verifier 2>/dev/null || true

# The submission runs as uid 65534: the verifier's reference files must not be readable by it.
chmod -R go-rwx /tests

# errexit stays on; the pytest status is captured so the reward line below always runs.
rc=0
/opt/verifier/bin/python -m pytest /tests/test_ground_grid_fault_current_density.py \
  --ctrf=/logs/verifier/ctrf.json \
  -v -rA || rc=$?

if [ "$rc" -eq 0 ]; then
  echo 1 > /logs/verifier/reward.txt
else
  echo 0 > /logs/verifier/reward.txt
fi
exit 0
