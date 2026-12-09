#!/usr/bin/env bash
# Checks ModSummarizer's counts against modkit pileup on the same files.
# Usage: scripts/compare_modkit.sh <modkit.sif> <reference.fa> <bed_region chr:start0-end> <workdir> files...
#   bed_region is in BED coordinates, as modkit --region reads it (0-based start, end exclusive).
# Needs apptainer and a release build of the bedmethyl example
# (cargo build --release -p modsum_core --example bedmethyl).
# Writes modkit and ModSummarizer bedMethyl files to <workdir> and prints one OK/DIFF line per file.
set -euo pipefail
sif=$1; ref=$2; region=$3; work=$4; shift 4
root=$(cd "$(dirname "$0")/.." && pwd)
bin=${CARGO_TARGET_DIR:-${root}/target}/release/examples/bedmethyl
chrom=${region%%:*}; range=${region#*:}; start0=${range%-*}; end=${range#*-}
region1="${chrom}:$((start0 + 1))-${end}"
binds=$(printf '%s\n' "$@" "${ref}" "${work}" | xargs -n1 dirname | sort -u | paste -sd, -)
mkdir -p "${work}"
status=0
for t in 0.75 none; do
  if [[ ${t} == none ]]; then fo=(--no-filtering); else fo=(--filter-threshold "C:${t}"); fi
  mkdir -p "${work}/modkit_${t}" "${work}/mine_${t}"
  for f in "$@"; do
    name=$(basename "${f%.*}")
    rm -rf "${work}/modkit_${t}/${name}"
    apptainer exec -B "${binds}" "${sif}" modkit pileup "${f}" "${work}/modkit_${t}/${name}" \
      --region "${region}" -r "${ref}" --modified-bases 5mC 5hmC --cpg --combine-strands \
      --phased "${fo[@]}" --prefix s -t 1 --suppress-progress 2>/dev/null
  done
  "${bin}" "${ref}" "${region1}" "${work}/mine_${t}/" "${t}" "$@" 2>"${work}/mine_${t}.log"
  for f in "$@"; do
    name=$(basename "${f%.*}")
    for h in combined hp1 hp2; do
      a=${work}/modkit_${t}/${name}/s_${h}.bedmethyl
      [[ -f ${a} ]] || a=/dev/null
      python3 "${root}/scripts/compare_bedmethyl.py" "${a}" \
        "${work}/mine_${t}/${name}_${h}.bedmethyl" || status=1
    done
  done
done
exit "${status}"
