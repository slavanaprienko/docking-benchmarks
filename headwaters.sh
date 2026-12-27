#!/usr/bin/env bash
# Run on the data host. See docs/headwaters.md for the two-host procedure.
set -euo pipefail
cd "$(dirname "$0")"
umask 077

usage() {
  cat <<'HELP'
Usage: bash headwaters.sh status
       bash headwaters.sh check [--replay]
       bash headwaters.sh exposure DIRECTORY [--verify]
       bash headwaters.sh install
       bash headwaters.sh stage {added|all}
       bash headwaters.sh prepare {train|validation|test} NEW_DIRECTORY [options]
       bash headwaters.sh rebuild NEW_DIRECTORY
       bash headwaters.sh {verify|pack|handoff|check-kit|certify|plan|issue|seal|score|compare} --help

prepare recreates one published role. rebuild repeats the scientific curation from
the source snapshots and staged benchmark inputs. Only the data host needs these.
stage prepares the historical additions for training, or all panels for a rebuild.
HW_PREFIX sets the tools directory, WORKERS the CPU lanes, PREVIEW=1 prints commands.
For rebuild, HW_INDEX=frozen uses the deposited index and sequence comparisons.
Set HW_RAW to a local cache of the original structures and component dictionary.
HELP
}

preview=${PREVIEW:-0}
workers=${WORKERS:-1}
prefix=${HW_PREFIX:-"$PWD/build/headwaters-tools"}
prep="$prefix/prep/bin/python"
judge="$prefix/score/bin/python"
align="$prefix/align/bin"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

step() {
  if [[ "$preview" == 1 ]]; then
    printf '%q ' "$@"
    printf '\n'
  else
    "$@"
  fi
}

install() {
  if [[ $preview == 0 ]]; then
    [[ "$(uname -s)-$(uname -m)" == Linux-x86_64 ]] || { echo "Use x86-64 Linux." >&2; exit 2; }
    [[ ! -e "$prefix" ]] || { echo "Use a new HW_PREFIX." >&2; exit 2; }
  fi
  step mkdir -p "$prefix"
  step curl -fsSL --retry 4 https://micro.mamba.pm/api/micromamba/linux-64/2.10.0 -o "$prefix/mamba.tbz"
  step python3 -S -c 'from pathlib import Path
import hashlib,sys
if hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest() != "ac4e93e4e20c41525042e7c789efc6a3a615a954dfed52afebe83ddafe4199ad":
    raise SystemExit("Micromamba checksum failed")' "$prefix/mamba.tbz"
  step tar -xjf "$prefix/mamba.tbz" -C "$prefix" --strip-components=1 bin/micromamba
  for name in prep score align; do
    case "$name" in
      prep) lock=preparation ;;
      score) lock=scoring ;;
      align) lock=headwaters-align ;;
    esac
    step "$prefix/micromamba" create -y -p "$prefix/$name" --file "environments/$lock-linux-64.txt"
  done
  step "$prep" -m pip install --require-hashes --only-binary=:all: -r environments/headwaters-preparation.txt
  step "$prep" -m pip check
  step "$prep" -m pip install --no-deps --target "$prefix/catalog" --require-hashes \
    --only-binary=:all: -r environments/headwaters-catalog.txt
  step "$prep" -c 'from docking_benchmarks.headwaters import structures,pairing'
  step "$judge" -c 'from docking_benchmarks.poses import make_evaluator; make_evaluator()'
}

rebuild() {
  local out=$1 raw=${HW_RAW:-"$1/raw"} a="$1/atlas" s="$1/structures" e="$1/added"
  local mod=docking_benchmarks.headwaters
  local inputs=${HW_INPUTS:-work/inputs} snapshot=${HW_SNAPSHOT:-"$out/snapshot"}
  local index=${HW_INDEX:-upstream}
  [[ "$index" == frozen || "$index" == upstream ]] || { echo "Choose HW_INDEX=frozen or upstream." >&2; exit 2; }
  if [[ $preview == 0 ]]; then
    [[ ! -e "$out" && -d "$inputs" ]] || { echo "Use a new destination and staged inputs." >&2; exit 2; }
  fi
  step "$prep" -S -m "$mod" status
  step mkdir -p "$a"
  step cp datasets/headwaters/prior.json "$a/"
  if [[ $index == frozen ]]; then
    step cp datasets/headwaters/{inventory.json,inventory.jsonl.gz,proteins.jsonl.gz} "$a/"
  else
    step env PYTHONPATH="$prefix/catalog" "$prep" -m "$mod.catalog" "$snapshot" "$a" --fetch
  fi
  step "$prep" -m "$mod.screen" "$a" --inputs "$inputs" --companions "$inputs"
  step "$prep" -m "$mod.acquire" datasets/headwaters/sources.jsonl.gz "$raw" --registry "$out"
  step "$prep" -m "$mod.structures" "$a/candidates.jsonl.gz" "$raw" "$s" --workers "$workers"
  step cp "$s/structures.jsonl.gz" "$a/"
  step "$prep" -m "$mod.provenance" "$a" "$raw" "$a"
  step "$prep" -m "$mod.added" "$a" "$inputs" sources/posex_set.zip "$e"
  step cp "$e/structures.jsonl.gz" "$a/added.jsonl.gz"
  step "$prep" -m "$mod.resources" "$s" "$e" "$a"
  step "$judge" -m "$mod.physical" "$s" "$a/native-checks.jsonl.gz" --workers "$workers"
  step "$judge" -m "$mod.physical" "$e" "$a/added-checks.jsonl.gz" --workers "$workers"
  if [[ $index == frozen ]]; then
    step cp datasets/headwaters/{sequences.json,sequence-links.jsonl.gz} "$a/"
  else
    step "$prep" -c 'from pathlib import Path
import sys
from docking_benchmarks.headwaters.acquire import request
from docking_benchmarks.headwaters.sequences import SEQRES_SHA256, SEQRES_URL
request(SEQRES_URL, Path(sys.argv[1]), SEQRES_SHA256)' "$snapshot/pdb_seqres.txt.gz"
    step "$prep" -m "$mod.sequences" "$snapshot/pdb_seqres.txt.gz" "$a/candidates.jsonl.gz" \
       "$out/sequence" "$a" --mmseqs "$align/mmseqs" --threads "$workers"
  fi
  step "$prep" -m "$mod.pockets" extract "$inputs" "$inputs" "$out/sites.jsonl.gz"
  step "$prep" -m "$mod.pockets" search "$out/sites.jsonl.gz" "$s" "$out/structure" "$a" \
     --foldseek "$align/foldseek" --threads "$workers"
  step "$prep" -m "$mod.pairing" "$a" "$s" "$a" --workers "$workers"
  step "$judge" -m "$mod.crosscheck" "$s" "$a/projections.jsonl.gz" "$a/projected-checks.jsonl.gz" \
     --workers "$workers" --cache "$out/projection-cache"
  step "$prep" -S -m "$mod" --atlas "$a" freeze
  step "$prep" -S -m "$mod" --atlas "$a" check --replay
  step "$prep" -S -m "$mod" --atlas "$a" compare-snapshot
}

[[ "$preview" =~ ^[01]$ && "$workers" =~ ^[1-9][0-9]*$ ]] || { usage >&2; exit 2; }
sub=${1:-help}
if [[ $# -gt 0 ]]; then shift; fi
case "$sub" in
  -h|--help|help) usage ;;
  status|check|exposure|verify|pack|handoff|check-kit|plan|seal|issue|compare) step python3 -S -m docking_benchmarks.headwaters "$sub" "$@" ;;
  prepare) step "$prep" -m docking_benchmarks.headwaters prepare --workers "$workers" "$@" ;;
  certify) step "$prep" -m docking_benchmarks.headwaters certify "$@" ;;
  score) step "$judge" -m docking_benchmarks.headwaters score --workers "$workers" "$@" ;;
  install) [[ $# == 0 ]] || { usage >&2; exit 2; }; install ;;
  stage)
    [[ $# == 1 && ( "${1:-}" == added || "${1:-}" == all ) ]] || { usage >&2; exit 2; }
    HEADWATERS_TOOLS="$prefix" PREVIEW="$preview" bash benchmark.sh prepare "$1" ;;
  rebuild) [[ $# == 1 ]] || { usage >&2; exit 2; }; rebuild "$1" ;;
  *) usage >&2; exit 2 ;;
esac
