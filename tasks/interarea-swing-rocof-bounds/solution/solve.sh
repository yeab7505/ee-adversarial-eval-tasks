#!/bin/bash
set -euo pipefail

mkdir -p /root/results
cp /solution/solve.py /root/results/solve.py
python3 /root/results/solve.py /root/data/probing_records.json /tmp/public_system_results.json
