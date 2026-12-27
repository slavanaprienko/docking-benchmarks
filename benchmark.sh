#!/usr/bin/env bash
# Run from a clean checkout. The docking host only needs the staged inputs.
set -euo pipefail
cd "$(dirname "$0")"

usage() {
  cat <<'HELP'
Usage: bash benchmark.sh check
       bash benchmark.sh {prepare|pack|dock|score} {original|added|main|companions|all|PANEL}

Main panels: posex posex-added tide tide-added wierbowski wierbowski-added posebusters astex
Use original for the five historical benchmarks. Added includes Headwaters training cases.
Companions: astex-reverse redocking
Optional sensitivity check: astex-sites (prepare astex first)
Preparing either Astex panel needs both CCDC archives in sources/.

The optional pack step writes work/worker-STUDY.tar.gz with only docking inputs and tools.
Set PREFIX to the installed tools directory (default build/tools).
Set WORKERS to the allocated CPU lanes (default 1, study 32).
Set PREVIEW=1 to print commands without running them.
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
main=(posex posex-added tide tide-added wierbowski wierbowski-added posebusters astex)
original=(posex tide wierbowski posebusters astex)
added=(posex-added tide-added wierbowski-added)
companions=(astex-reverse redocking)

[[ "$preview" =~ ^[01]$ ]] || { usage >&2; exit 2; }
case "$phase" in
  -h|--help|help) usage; exit 0 ;;
  check)
    [[ $# == 1 ]] || { usage >&2; exit 2; }
    step python3 -S -m docking_benchmarks.leaderboard --check
    step python3 -S -m docking_benchmarks.headwaters status
    step python3 -S -m unittest docking_benchmarks.headwaters.test_protocol
    step python3 -S -m unittest docking_benchmarks.leaderboard.test_leaderboard \
      docking_benchmarks.leaderboard.test_study \
      docking_benchmarks.test_workflow docking_benchmarks.test_bundle \
      docking_benchmarks.quality.test_quality.DiagnosticsTest
    exit 0 ;;
  prepare|pack|dock|score) ;;
  *) usage >&2; exit 2 ;;
esac
[[ $# == 2 && "$workers" =~ ^[1-9][0-9]*$ ]] || { usage >&2; exit 2; }
case "$study" in
  astex-sites) panels=(astex-sites) ;;
  original) panels=("${original[@]}") ;;
  added) panels=("${added[@]}") ;;
  main) panels=("${main[@]}") ;;
  companions) panels=("${companions[@]}") ;;
  all) panels=("${main[@]}" "${companions[@]}") ;;
  *)
    panels=()
    for p in "${main[@]}" "${companions[@]}"; do
      if [[ "$p" == "$study" ]]; then panels=("$p"); fi
    done
    [[ ${#panels[@]} == 1 ]] || { usage >&2; exit 2; } ;;
esac
if [[ "$phase" == pack ]]; then
  step python3 -S -m docking_benchmarks.bundle "${panels[@]}" --output "work/worker-$study.tar.gz"
  exit 0
fi
if [[ "$phase" == prepare && -n "${HEADWATERS_TOOLS:-}" ]]; then
  # Only preparation needs this alternate layout. Docking still requires the CPU suite.
  run="$HEADWATERS_TOOLS/prep/bin/python"
  score="$HEADWATERS_TOOLS/score/bin/python"
fi
if [[ "$preview" == 0 ]]; then
  if [[ ! -x "$run" || ( "$phase" != dock && ! -x "$score" ) ]]; then
    if [[ "$phase" == prepare && -n "${HEADWATERS_TOOLS:-}" ]]; then
      echo "Run bash headwaters.sh install first (docs/headwaters.md)." >&2
    else
      echo "Install the CPU environments first (docs/reproduce.md)." >&2
    fi
    exit 2
  fi
fi

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

prepare_panel() {
  local panel=$1 source="work/$1-inputs" repairs="work/repairs-$1"
  local archive=sources/crossdocked_ds_data.tar.gz
  case "$panel" in
    posex|posex-added)
      step python3 -m docking_benchmarks.sources --fetch posex
      if [[ "$panel" == posex ]]; then
        source=build/posex-original
        step "$run" -m docking_benchmarks.independent.prepare_expansion --original \
          --processed sources/posex_set.zip --raw sources/posex_cif.zip --output "$source"
      else
        source=build/expanded/posex
        step "$run" -m docking_benchmarks.independent.prepare_expansion \
          --candidates datasets/added/posex/candidates.json --processed sources/posex_set.zip \
          --raw sources/posex_cif.zip --output "$source" --count 463
      fi ;;
    tide)
      source=build/tide
      step "$run" -m docking_benchmarks.tide.fetch
      step "$run" -m docking_benchmarks.tide.prepare ;;
    tide-added)
      source=build/expanded/tide
      step "$run" -m docking_benchmarks.tide.prepare_expansion \
        --roster datasets/added/tide/candidate-roster.json --data build/tide-raw \
        --output "$source" --answers build/tide-answers --fetch
      step "$score" -m docking_benchmarks.tide.serialize --inputs "$source" --answers build/tide-answers ;;
    wierbowski)
      step python3 -m docking_benchmarks.sources --fetch wierbowski
      step "$run" -m docking_benchmarks.original.wierbowski --archive "$archive" \
        --pairs sources/ds_cd_input_pairs.txt --generalization-list sources/cd_not_training.txt \
        --inputs "$source" --answers work/wierbowski-answers ;;
    wierbowski-added)
      source=build/expanded/wierbowski
      step python3 -m docking_benchmarks.sources --fetch wierbowski
      step mkdir -p "$source"
      step cp datasets/added/wierbowski/selection.json datasets/added/wierbowski/candidates.csv "$source/"
      # The extension's frozen ETKDG starts require the scoring environment's RDKit build.
      step "$score" -m docking_benchmarks.cpu.wierbowski prepare --archive "$archive" --output "$source"
      step "$run" -m docking_benchmarks.repair --archive "$archive" --output "$repairs"
      step cp -R "$source/answers" work/wierbowski-added-answers
      step cp -R "$repairs/answers/w1975" work/wierbowski-added-answers/ ;;
    posebusters)
      step python3 -m docking_benchmarks.sources --fetch posebusters
      step "$run" -m docking_benchmarks.original.posebusters --archive sources/posebusters_paper_data.zip \
        --inputs "$source" --answers work/posebusters-answers --require-exact ;;
    astex-sites)
      step "$run" -m docking_benchmarks.sites --archive sources/astex_non_native_set.tar.gz \
        --inputs work/inputs/astex --output work/inputs/astex-sites
      return ;;
    astex)
      step "$run" -m docking_benchmarks.original.astex \
        --diverse sources/astex_diverse_set.tar.gz --non-native sources/astex_non_native_set.tar.gz \
        --inputs "$source" --answers work/astex-answers
      step "$run" -m docking_benchmarks.repair --astex "$source" --astex-answers work/astex-answers \
        --output "$repairs" ;;
    astex-reverse|redocking)
      source="work/prepared/$panel"
      if [[ "$panel" == redocking ]]; then
        step python3 -m docking_benchmarks.sources --fetch posex
      else
        step python3 -m docking_benchmarks.sources --fetch ccd
      fi
      step "$run" -m docking_benchmarks.companions "$panel" --sources sources --output "$source" ;;
  esac
  if [[ "$panel" == astex || "$panel" == wierbowski-added ]]; then
    step "$run" -m docking_benchmarks.stage "$panel" "$source" "work/inputs/$panel" --repairs "$repairs/inference"
  else
    step "$run" -m docking_benchmarks.stage "$panel" "$source" "work/inputs/$panel"
  fi
}

score_panel() {
  local panel=$1 answers="work/$1-answers"
  case "$panel" in
    posex|posex-added) answers=sources/posex_set.zip ;;
    astex-sites) answers=work/astex-answers ;;
    tide) answers=build/tide/answers ;;
    tide-added) answers=build/tide-answers ;;
    astex-reverse|redocking) answers="work/prepared/$panel/answers" ;;
  esac
  step "$score" -m docking_benchmarks.evaluate "work/inputs/$panel" --panel "$panel" \
    --runs "work/runs/$panel" --answers "$answers" --corrected --audit-aromaticity \
    --workers "$workers" --output "work/scores/$panel.csv"
  step python3 -m docking_benchmarks.receipts "work/inputs/$panel" "work/runs/$panel" \
    "work/scores/$panel.csv" --bootstrap work/bootstrap.json --output work/evidence
}

case "$phase" in
  prepare)
    for panel in "${panels[@]}"; do
      if [[ "$panel" == astex* ]]; then step python3 -m docking_benchmarks.sources astex; break; fi
    done
    for panel in "${panels[@]}"; do
      if [[ "$preview" == 0 && ( -e "work/inputs/$panel" || -e "work/$panel-answers" ) ]]; then
        echo "Prepare $panel in a fresh workspace to protect existing files." >&2
        exit 2
      fi
    done
    for panel in "${panels[@]}"; do prepare_panel "$panel"; done ;;
  dock)
    step mkdir -p work/runs
    if [[ "$preview" == 1 || ! -e work/bootstrap.json ]]; then
      step cp "$prefix/bootstrap.json" work/bootstrap.json
    fi
    step cmp "$prefix/bootstrap.json" work/bootstrap.json
    flags=(--tools "$prefix/tools" --obabel "$prefix/tools/obabel" --workers "$workers")
    if [[ "$study" == main || "$study" == all ]]; then
      step "$run" -m docking_benchmarks.run work/inputs --suite --output work/runs "${flags[@]}"
      if [[ "$study" == main ]]; then exit 0; fi
      panels=("${companions[@]}")
    fi
    for panel in "${panels[@]}"; do
      step "$run" -m docking_benchmarks.run "work/inputs/$panel" \
        --output "work/runs/$panel" "${flags[@]}"
    done ;;
  score)
    # Limit scorer processes to the size of the smallest registered panel.
    if (( workers > 33 )); then workers=33; fi
    if [[ "$study" == astex-sites && "$workers" -gt 16 ]]; then workers=16; fi
    for panel in "${panels[@]}"; do score_panel "$panel"; done ;;
esac
