# Rechecking the archived first poses

A second pass over saved poses tests the scorer without repeating stochastic search. The [replay table](../results/REPLAY.md) reports both directions of change. The earlier measurements remain in the [archive](../results/ARCHIVE.md).

The replay covers the 16,638 original case–method combinations. Of those, 12,471 have CPU run records. The other 4,167 combinations come from nine independent-pocket PoseX workflows. They have 4,113 saved first-pose SDF files and 54 failed attempts. Missing files for those failures count as misses.

## What is reproducible

The checked-in [case records](../results/records/replay.csv) contain the replayed RMSDs, physical checks and status codes. For the SDF workflows, `sdf_sha256` identifies the precise submitted file or is blank if no pose was produced. Anyone can verify the tables from those records. The raw predictions, structures and private run directories are outside this repository. Exact replay from coordinates requires those original outputs. A new [CPU run](suite.md) can produce different poses or timings.

The [scorer](../docking_benchmarks/evaluate.py) used the pinned x86-64 Linux environment with PoseBusters 0.4.4, RDKit 2024.09.1 and PyMOL 3.0.0. The [software lock](../environments/scoring-linux-64.txt) records the full environment. Each score uses that engine’s first prediction. No post-docking relaxation or replacement with a lower-ranked pose was allowed.

The CPU runs use the original staged inputs. The 18 predictions affected by the [explicit-hydrogen reader fix](../datasets/corrections/README.md) use the corrected reader in both columns. The four later input repairs required 20 new docking calls. The [final check](../results/REPLAY.md#repaired-inputs) evaluates those predictions separately.

## Recreate the evaluation from a saved run

Use Bash, with `SCORE` set as in the [one-case example](reproduce.md#install-the-cpu-tools). The example expects staged panel directories under `work/inputs`, unmodified run directories under `work/runs` and separate reference directories under `work/answers`. Cross-docking on PoseX reads the original, verified upstream archive directly.

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export OMP_THREAD_LIMIT=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p work/replay
rescore_runs() {
  local panel="$1" answers="work/answers/$1"
  shift
  if [[ "$panel" == posex* ]]; then answers=sources/posex_set.zip; fi
  "$SCORE" -m docking_benchmarks.evaluate "work/inputs/$panel" \
    --panel "$panel" --answers "$answers" --runs "work/runs/$panel" \
    --workers 16 --output "work/replay/$panel.csv" "$@"
}
rescore_runs astex
rescore_runs posex --methods gnina ensemble
rescore_runs posex-added --corrected
for panel in posebusters tide tide-added wierbowski wierbowski-added; do
  rescore_runs "$panel"
done
```

The remaining inputs are first-pose SDF files, named `work/predictions/METHOD/CASE.sdf`. The method names below identify the archived prediction source. In this list `GNINA` denotes the GPU run. Its two CPU settings use the run-record path above.

```bash
for method in AutoDock-GPU AutoDock_Vina GNINA QuickVina_2 SurfDock \
              Uni-Dock Uni-Dock_2 Vina-GPU_2.1 smina; do
  "$SCORE" -m docking_benchmarks.evaluate work/inputs/posex \
    --panel posex --answers sources/posex_set.zip \
    --predictions "work/predictions/$method" --name "$method" --audit-aromaticity \
    --workers 16 --output "work/replay/$method.csv"
done
python3 -m docking_benchmarks.replay work/replay \
  --predictions work/predictions --output work/replay.csv
```

To verify the 20 repair outcomes separately, use the [combined repair directory](suite.md#prepare-the-eight-panels) and the predictions produced from those four inputs.

```bash
"$SCORE" -m docking_benchmarks.evaluate work/repairs/inference --panel repairs \
  --answers work/repairs/answers --runs work/runs/repairs --workers 4 \
  --output work/repair-replay.csv
```

The optional second RMSD calculation tests how aromatic bond assignments affect the SDF workflows. It leaves every primary result unchanged. The final command checks membership against the archived case lists, rejects duplicates and verifies the success flags. For a new program or a single panel, use the [external prediction workflow](reproduce.md#score-your-own-predictions) instead.
