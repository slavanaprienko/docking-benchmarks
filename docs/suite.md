# Reproduce the CPU comparisons

Start with the [one-case test](reproduce.md). These commands use Bash and the same three variables, `PREFIX`, `RUN` and `SCORE`. The five programs share one CPU runner and one evaluation rule. The GPU results come from a separate study.

## Run one panel

Use a fresh checkout and [install the tools](reproduce.md#install-the-cpu-tools). Every panel has the same three commands. Here is the 463-case original PoseX comparison on four CPU lanes.

```bash
bash benchmark.sh prepare posex
WORKERS=4 bash benchmark.sh dock posex
WORKERS=4 bash benchmark.sh score posex
python3 -m docking_benchmarks.compare work/scores --panels posex
```

Use one name throughout a run. Only the two Astex panels require manual downloads.

| Dataset | Original | Added or companion |
|---|---|---|
| PoseX cross-docking | `posex` | `posex-added` |
| Wierbowski | `wierbowski` | `wierbowski-added` |
| Tide | `tide` | `tide-added` |
| Astex Non-native | `astex` | `astex-reverse`, a separate direction |
| Redocking | `posebusters` | `redocking`, a separate PoseX sample |

## One script for the full study

For an engine trained on [Headwaters](headwaters.md), use `original` for a retrospective comparison on the five original panels. Use `added` only to prepare the historical additions or reproduce the historical study. The pooled comparison includes training examples.

```bash
bash benchmark.sh prepare original
WORKERS=4 bash benchmark.sh dock original
WORKERS=4 bash benchmark.sh score original
python3 -m docking_benchmarks.compare work/scores --panels posex tide wierbowski posebusters astex
```

The [entry point](../benchmark.sh) accepts `main` for the original and added panels (2,772 cases), `companions` for the two [additional studies](../datasets/companions/README.md) (840 cases), or `all`. It does not rent compute. Set `PREVIEW=1` to print the commands without downloading, preparing, running or writing anything.

```bash
bash benchmark.sh check
PREVIEW=1 WORKERS=32 bash benchmark.sh dock all
```

Use a clean checkout, the [installed tools](reproduce.md#install-the-cpu-tools) and the two CCDC archives in `sources/`. The default tools directory is `build/tools`. Export `PREFIX` if you installed elsewhere. Preparation downloads and checks the remaining sources. Run the three stages separately.

```bash
bash benchmark.sh prepare all
WORKERS=32 bash benchmark.sh dock all
WORKERS=32 bash benchmark.sh score all
```

1. **Prepare** on the data machine. Keep `work/`, `build/` and `sources/` here. Each staged case in `work/inputs` has a query, receptor and box.
2. **Dock** on the CPU host. Give it the same code, the installed tools and only `work/inputs` from preparation. The runner uses one logical CPU per case. Pick a lane count appropriate to the host. The default is one.
3. **Score** back on the data machine after copying `work/runs` and `work/bootstrap.json` from the CPU host. The scorer records every case in `work/scores`. The auditor checks the commands and outputs and saves portable records under `work/evidence`.

The script uses the [registered software versions](../environments/README.md) for each step. The original and added Wierbowski panels require different RDKit builds for their starting conformers. The Tide expansion also requires the later SDF writer. Both interpreters are installed by the same bootstrap command.

## Send only the docking inputs

The optional [packing command](../docking_benchmarks/bundle.py) makes a private, runnable archive for a separate CPU worker. Use the same panel name for packing and docking. The command verifies the roster and input fingerprints before copying the files.

On the preparation machine, after `bash benchmark.sh prepare all`, run

```bash
bash benchmark.sh pack all
```

Copy only `work/worker-all.tar.gz` to a fresh Linux worker. Compare the file's SHA-256 with the value printed by the pack command. Extract it into an empty directory. The archive contains the launch scripts, installation recipes, search boxes, receptor and query files, rosters and fingerprints. It contains no test answers, historical results, site ligands or scoring code. The coordinate files remain subject to the providers’ terms.

```bash
mkdir cpu-worker
tar -xzf worker-all.tar.gz -C cpu-worker
cd cpu-worker
sha256sum --quiet -c WORKER.sha256
export PREFIX="$PWD/build/tools"
bash docking_benchmarks/cpu/bootstrap.sh "$PREFIX" 4
WORKERS=32 bash benchmark.sh dock all
tar -czf predictions.tar.gz work/bootstrap.json work/runs
```

Return `predictions.tar.gz` to the preparation machine. From the same checkout used for preparation, with no previous files under `work/runs`, run

```bash
tar -xzf predictions.tar.gz
WORKERS=32 bash benchmark.sh score all
```

The rest of this page gives the individual commands for the main panels. Use these for inspection or a partial rerun. A fresh preparation or score pass needs new output paths. Do not run preparation twice in the same workspace.

## Prepare the eight panels

Run these commands at the repository root. The first downloads the public archives and pair lists, about 870 MB in total. Obtain both Astex archives from [CCDC](https://www.ccdc.cam.ac.uk/support-and-resources/downloads/) under the provider’s terms and place them in `sources/` before the second command.

```bash
python3 -m docking_benchmarks.sources --fetch posebusters posex wierbowski
python3 -m docking_benchmarks.sources astex
```

Use the documented output directories for [Astex, PoseBusters and Wierbowski](prepare-original.md), [PoseX](posex.md#reproduce-the-original-inputs), [Tide](tide.md#prepare-the-panel) and the [three additional panels](../datasets/added/README.md#prepare-the-inputs). The Tide commands fetch their own PDB records.

The manual path below combines the repairs in one directory. The script keeps a separate repair directory per panel so Wierbowski can run without the Astex downloads. The next command writes the four [repaired inputs](../datasets/corrections/README.md) to a new directory. Run it once. Only Astex and the additional Wierbowski panel need the `--repairs` argument. Staging checks the original inputs before copying the four verified replacements.

```bash
set -euo pipefail
"$RUN" -m docking_benchmarks.repair --astex work/astex-inputs \
  --astex-answers work/astex-answers --archive sources/crossdocked_ds_data.tar.gz \
  --output work/repairs

stage_panel() {
  local panel="$1" source="$2"
  shift 2
  "$RUN" -m docking_benchmarks.stage "$panel" "$source" "work/inputs/$panel" "$@"
}
stage_panel astex work/astex-inputs --repairs work/repairs/inference
stage_panel posex build/posex-original
stage_panel posebusters work/posebusters-inputs
stage_panel wierbowski work/wierbowski-inputs
stage_panel tide build/tide
stage_panel posex-added build/expanded/posex
stage_panel wierbowski-added build/expanded/wierbowski --repairs work/repairs/inference
stage_panel tide-added build/expanded/tide
```

Each staged case contains `protein.pdb`, `query.sdf` and `box.json`. No bound marker, output from another method or experimental pose goes to the CPU programs. The panel manifest records the hashes and the required file conversion.

## Dock on the CPU worker

Give the worker the code, the installed CPU tools and only `work/inputs` from the preparation step. Use a separate output directory. On a Linux host with 32 available logical CPUs, run

```bash
"$RUN" -m docking_benchmarks.run work/inputs --suite \
  --output work/runs --tools "$PREFIX/tools" \
  --obabel "$PREFIX/tools/obabel" --workers 32
```

Adjust `--workers` to the number of logical CPUs allocated. Each worker process pins itself to one logical CPU, takes a whole case and runs the five configurations in succession. The starting program rotates by case number within each panel. The program receives one thread and a 300-second timeout. Time starts at process launch and includes failures. For a method that fails file conversion, no process starts and the duration stays empty.

The runner records the case list, binary and input hashes, CPU assignment, method order, command arguments, durations and output hashes. On the same machine, repeat the command with the same arguments to resume an interrupted run. Partially finished cases keep their original CPU affinity. Use an empty output directory after any change of input, host or configuration.

## Audit and score

Transfer the completed runs and `$PREFIX/bootstrap.json` to the evaluator. In the commands below, `work/bootstrap.json` is a copy from the **docking worker**. Keep the same staged inputs for the audit. The corrected Wierbowski panel needs the new `w1975` reference. Make a separate copy of the answer tree before adding it.

```bash
set -euo pipefail
mkdir -p work/audit work/scores
cp -R build/expanded/wierbowski/answers work/wierbowski-added-answers
cp -R work/repairs/answers/w1975 work/wierbowski-added-answers/

score_panel() {
  local panel="$1" answers="$2" protocol=standard
  if [[ "$panel" == posex* ]]; then protocol=posex; fi
  "$RUN" -m docking_benchmarks.cpu.audit "work/inputs/$panel" "work/runs/$panel" \
    --inputs-root "work/inputs/$panel" --preparation "$protocol" \
    --require-artifacts --bootstrap work/bootstrap.json --output "work/audit/$panel"
  "$SCORE" -m docking_benchmarks.evaluate "work/inputs/$panel" --panel "$panel" \
    --runs "work/runs/$panel" --answers "$answers" --corrected --audit-aromaticity \
    --workers 4 --output "work/scores/$panel.csv"
  python3 -m docking_benchmarks.receipts "work/inputs/$panel" "work/runs/$panel" \
    "work/scores/$panel.csv" --bootstrap work/bootstrap.json --output work/evidence
}
score_panel astex work/astex-answers
score_panel posex sources/posex_set.zip
score_panel posebusters work/posebusters-answers
score_panel wierbowski work/wierbowski-answers
score_panel tide build/tide/answers
score_panel posex-added sources/posex_set.zip
score_panel wierbowski-added work/wierbowski-added-answers
score_panel tide-added build/tide-answers
```

Expect 13,860 rows across the eight CSV files. Each of the 2,772 cases contributes five attempts. The [scorer](protocol.md) checks the reference files and reads only the first pose. Keep all failures. Do not publish raw worker logs or structures without checking the providers’ terms and removing local paths.

The [companion studies](../datasets/companions/README.md) use separate rosters and the same function. For the single-host protocol, `receipts` attaches the CPU assignment, run order, command digest, prediction digest and execution receipt digest to each outcome. It rejects any discrepancy in status, timing or identity. It also saves per-case conversion timings and a worker audit. The shared `work/evidence/software.json` lists the executable hashes, version numbers and installation receipt digest. Each detailed outcome distinguishes conversion failure, timeout, rejected atom types, missing output, other nonzero exit or a failed evaluation. The raw logs and coordinates stay private.

## Compare two runs

Keep the filenames from the scoring commands. Run the comparison with Python 3.11 or newer.

```sh
python3 -m docking_benchmarks.compare work/scores
python3 -m docking_benchmarks.compare work/scores --panels posex posex-added
```

To add a combined row for each available original and added pair, pass `--expanded`. This combines only the PoseX-CD, Wierbowski and Tide extensions. To use the [one-input selection](../datasets/metadata/README.md), pass `--unique-inputs`. The command verifies the complete panels before filtering.

```sh
python3 -m docking_benchmarks.compare work/scores --expanded --unique-inputs
python3 -m docking_benchmarks.compare work/scores --panels astex-reverse redocking
```

To compare two published configurations directly, use the detailed records as the input. This works without docking software. Here GNINA fast and Vina are paired on the original, added and combined PoseX cases.

```sh
python3 -m docking_benchmarks.compare results/matched --method gnina --against vina --panels posex posex-added --expanded
```

The difference is the selected method’s recovery rate minus the comparison method’s rate, in percentage points. The paired 95% intervals resample entire groups 10,000 times with seed 17. A group present in both the original and added sets stays together in combined comparisons.

The last two columns count cases where only one run succeeded. Two runs can tie on total hits yet recover different cases. The comparison checks the roster, rejects duplicate or missing attempts and recalculates each hit from its RMSD and 20 checks. A single-case demonstration cannot stand in for a panel. The [launch audit](protocol.md) checks the inputs and execution settings separately.
