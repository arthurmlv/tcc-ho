#!/bin/bash
set -euo pipefail
OUT="$1"; shift
BASE=https://pricing.us-east-1.amazonaws.com
SPVER=$(curl -sS "$BASE/savingsPlan/v1.0/aws/AWSComputeSavingsPlan/current/region_index.json" | grep -o '/savingsPlan/v1.0/aws/AWSComputeSavingsPlan/[0-9]*/' | head -1)
for r in "$@"; do
  curl -sS --retry 3 -o "$OUT/ec2_$r.csv" "$BASE/offers/v1.0/aws/AmazonEC2/current/$r/index.csv" &
  curl -sS --retry 3 -o "$OUT/sp_$r.json" "$BASE${SPVER}$r/index.json" &
done
wait
ls -la "$OUT"
