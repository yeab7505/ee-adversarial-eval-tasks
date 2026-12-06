#!/bin/bash
set -euo pipefail

mkdir -p /logs/verifier
echo 0 > /logs/verifier/reward.txt
umask 077
rm -f /logs/verifier/reward.json
chmod -R go-rwx /tests
chown root:root /logs /logs/verifier
chmod 700 /logs /logs/verifier

if pytest --ctrf /logs/verifier/ctrf.json /tests/test_impulse_envelope.py -rA; then
    echo 1 > /logs/verifier/reward.txt
else
    echo 0 > /logs/verifier/reward.txt
fi
