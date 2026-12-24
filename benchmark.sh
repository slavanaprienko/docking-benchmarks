#!/usr/bin/env bash
# Run from a clean checkout. Keep each phase separate so the CPU host needs no answers.
set -euo pipefail
cd "$(dirname "$0")"

usage() {
  cat <<'HELP'
Usage: bash benchmark.sh check
       bash benchmark.sh {prepare|dock|score} {main|companions|all}
Set PREFIX to the installed tools directory (default build/tools).
Set WORKERS to the allocated CPU lanes (default 1, study 32).
Set PREVIEW=1 to print commands without running them.
The main set has 2,772 cases. The two companion studies add 840.
For preparation, first obtain both CCDC archives in sources/.
HELP
}

step() {
  if [[ "$preview" == 1 ]]; then
    printf '%q ' "$@"
    printf '\n'
  else
    "$@"
  fi
}

phase=${1:-help}
study=${2:-}
preview=${PREVIEW:-0}
workers=${WORKERS:-1}
prefix=${PREFIX:-"$PWD/build/tools"}
run="$prefix/python/bin/python"
score="$prefix/evaluator/bin/python"

case "$phase" in
  -h|--help|help) usage; exit 0 ;;
  check)
    [[ $# == 1 ]] || { usage; exit 2; }
    step python3 -S -m docking_benchmarks.leaderboard --check
    step python3 -S -m unittest docking_benchmarks.leaderboard.test_leaderboard
    exit 0 ;;
  prepare|dock|score) ;;
  *) usage >&2; exit 2 ;;
esac
[[ $# == 2 && "$study" =~ ^(all|main|companions)$ ]] || { usage >&2; exit 2; }
[[ "$workers" =~ ^[1-9][0-9]*$ && "$preview" =~ ^[01]$ ]] || { usage >&2; exit 2; }
if [[ "$preview" != 1 ]]; then
  [[ -x "$run" ]] || { echo "Install the CPU environment first (docs/reproduce.md)." >&2; exit 2; }
  if [[ "$phase" == score && ! -x "$score" ]]; then
    echo "The scoring environment is missing." >&2
    exit 2
  fi
fi

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
companions=(astex-reverse redocking)

stage() {
  local panel=$1 source=$2
  shift 2
  step "$run" -m docking_benchmarks.stage "$panel" "$source" "work/inputs/$panel" "$@"
}

prepare_main() {
  step python3 -m docking_benchmarks.sources --fetch posebusters posex wierbowski
  step "$run" -m docking_benchmarks.original.astex \
    --diverse sources/astex_diverse_set.tar.gz --non-native sources/astex_non_native_set.tar.gz \
    --inputs work/astex-inputs --answers work/astex-answers
  step "$run" -m docking_benchmarks.original.wierbowski \
    --archive sources/crossdocked_ds_data.tar.gz --pairs sources/ds_cd_input_pairs.txt \
    --generalization-list sources/cd_not_training.txt \
    --inputs work/wierbowski-inputs --answers work/wierbowski-answers
  step "$run" -m docking_benchmarks.original.posebusters \
    --archive sources/posebusters_paper_data.zip --inputs work/posebusters-inputs \
    --answers work/posebusters-answers --require-exact
  step "$run" -m docking_benchmarks.independent.prepare_expansion --original \
    --processed sources/posex_set.zip --raw sources/posex_cif.zip --output build/posex-original
  step "$run" -m docking_benchmarks.independent.prepare_expansion \
    --candidates datasets/added/posex/candidates.json --processed sources/posex_set.zip \
    --raw sources/posex_cif.zip --output build/expanded/posex --count 463
  step mkdir -p build/expanded/wierbowski
  step cp datasets/added/wierbowski/selection.json datasets/added/wierbowski/candidates.csv build/expanded/wierbowski/
  step "$run" -m docking_benchmarks.cpu.wierbowski prepare \
    --archive sources/crossdocked_ds_data.tar.gz --output build/expanded/wierbowski
  step "$run" -m docking_benchmarks.tide.fetch
  step "$run" -m docking_benchmarks.tide.prepare
  step "$run" -m docking_benchmarks.tide.prepare_expansion \
    --roster datasets/added/tide/candidate-roster.json --data build/tide-raw \
    --output build/expanded/tide --answers build/tide-answers --fetch
  step "$run" -m docking_benchmarks.repair --astex work/astex-inputs \
    --astex-answers work/astex-answers --archive sources/crossdocked_ds_data.tar.gz --output work/repairs
  stage astex work/astex-inputs --repairs work/repairs/inference
  stage posex build/posex-original
  stage posebusters work/posebusters-inputs
  stage wierbowski work/wierbowski-inputs
  stage tide build/tide
  stage posex-added build/expanded/posex
  stage wierbowski-added build/expanded/wierbowski --repairs work/repairs/inference
  stage tide-added build/expanded/tide
  if [[ "$preview" != 1 && -e work/wierbowski-added-answers ]]; then
    echo "Use a fresh work directory for preparation." >&2
    exit 2
  fi
  step cp -R build/expanded/wierbowski/answers work/wierbowski-added-answers
  step cp -R work/repairs/answers/w1975 work/wierbowski-added-answers/
}

score_panel() {
  local panel=$1 answers=$2
  step "$score" -m docking_benchmarks.evaluate "work/inputs/$panel" --panel "$panel" \
    --runs "work/runs/$panel" --answers "$answers" --corrected --audit-aromaticity \
    --workers "$workers" --output "work/scores/$panel.csv"
  step python3 -m docking_benchmarks.receipts "work/inputs/$panel" "work/runs/$panel" \
    "work/scores/$panel.csv" --bootstrap work/bootstrap.json --output work/evidence
}

case "$phase" in
  prepare)
    step python3 -m docking_benchmarks.sources astex
    if [[ "$study" != companions ]]; then prepare_main; fi
    if [[ "$study" != main ]]; then
      step python3 -m docking_benchmarks.sources --fetch posex ccd
      for panel in "${companions[@]}"; do
        step "$run" -m docking_benchmarks.companions "$panel" \
          --sources sources --output "work/prepared/$panel"
        stage "$panel" "work/prepared/$panel"
      done
    fi ;;
  dock)
    step mkdir -p work/runs
    if [[ "$preview" == 1 || ! -e work/bootstrap.json ]]; then
      step cp "$prefix/bootstrap.json" work/bootstrap.json
    fi
    step cmp "$prefix/bootstrap.json" work/bootstrap.json
    flags=(--tools "$prefix/tools" --obabel "$prefix/tools/obabel" --workers "$workers")
    if [[ "$study" != companions ]]; then
      step "$run" -m docking_benchmarks.run work/inputs --suite --output work/runs "${flags[@]}"
    fi
    if [[ "$study" != main ]]; then
      for panel in "${companions[@]}"; do
        step "$run" -m docking_benchmarks.run "work/inputs/$panel" \
          --output "work/runs/$panel" "${flags[@]}"
      done
    fi ;;
  score)
    # The smallest main panel has 33 cases.
    if [[ "$study" != companions && "$workers" -gt 33 ]]; then workers=33; fi
    if [[ "$workers" -gt 352 ]]; then workers=352; fi
    if [[ "$study" != companions ]]; then
      score_panel astex work/astex-answers
      score_panel posex sources/posex_set.zip
      score_panel posebusters work/posebusters-answers
      score_panel wierbowski work/wierbowski-answers
      score_panel tide build/tide/answers
      score_panel posex-added sources/posex_set.zip
      score_panel wierbowski-added work/wierbowski-added-answers
      score_panel tide-added build/tide-answers
    fi
    if [[ "$study" != main ]]; then
      for panel in "${companions[@]}"; do
        score_panel "$panel" "work/prepared/$panel/answers"
      done
    fi ;;
esac
