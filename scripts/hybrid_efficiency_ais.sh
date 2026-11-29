#!/usr/bin/env bash
# Keep original environment prefixes inside the AIS container.
set -euo pipefail
scripts=$(cd "$(dirname "$0")" && pwd)
work=$1
index=$2
round=${3:-1}
[[ "$round" =~ ^[123]$ ]]
mkdir -p /ssd
if [[ ! -e /ssd/wangxinyu && ! -L /ssd/wangxinyu ]]; then
  ln -s "$work/software" /ssd/wangxinyu
fi
[[ $(readlink -f /ssd/wangxinyu) == "$(readlink -f "$work/software")" ]]
export GNU_TIME=/ssd/wangxinyu/gnu_time
export BENCHMARK_IMAGE=192.168.108.1:5000/pytorch/pytorch2.3-admin:cuda_12.4
exec /ssd/wangxinyu/carbon_a_benchmark_20261117/runtime/bin/python \
  "$scripts/run_hybrid_efficiency.py" \
  --ctc-script "${CTC_SCRIPT:?Set CTC_SCRIPT to the standalone ctc.py path}" \
  --inputs "$work/inputs" --metadata "$work/software.json" \
  --cases "$work/cases.tsv" --output "$work/ctc/0.8.0/round$round" --species-index "$index"
