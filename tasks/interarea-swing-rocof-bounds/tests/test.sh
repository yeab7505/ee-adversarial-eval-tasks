#!/bin/bash
set -euo pipefail

# Any failing step below leaves reward 0, including a failure to create /logs/verifier.
trap 'echo 0 > /logs/verifier/reward.txt 2>/dev/null || true' ERR
mkdir -p /logs/verifier || true
echo 0 > /logs/verifier/reward.txt

umask 077
rm -f /logs/verifier/reward.json
chmod -R go-rwx /tests
chown root:root /logs /logs/verifier
chmod 700 /logs /logs/verifier
if pytest --ctrf /logs/verifier/ctrf.json /tests/test_interarea_rocof.py -rA; then
    echo 1 > /logs/verifier/reward.txt
else
    echo 0 > /logs/verifier/reward.txt
fi
