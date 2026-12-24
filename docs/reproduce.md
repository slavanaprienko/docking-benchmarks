# Reproduce the CPU comparison

Start with one case. The example uses the first PoseBusters v2 entry, `5SAK_ZRY`, so it needs one source archive. The [suite script](suite.md) uses the same runner and evaluator for any panel or all ten.

## Verify the published tables

Run commands from the repository root. This step needs only Python 3.11 or newer and the committed files.

```sh
python3 -m docking_benchmarks.leaderboard --check
python3 -m unittest docking_benchmarks.leaderboard.test_leaderboard
```

The checker recomputes the geometric and physical hit flags from case records, verifies the registered denominators and checks the Markdown tables. It does not rerun docking. To rebuild the tables, omit `--check`.

## Inspect a case without installing the engines

Find an identifier in the [case index](../datasets/metadata/entries.csv). This command displays the two PDB codes, box, CPU assignment, invocation and outcome for the two GNINA configurations.

```sh
python3 -m docking_benchmarks.case 5SAK_ZRY --methods gnina ensemble
```

The command lines are generated from the [same function](../docking_benchmarks/cpu/launch.py) that launches the CPU programs. They show relative filenames. The runner sets the thread count, CPU affinity, timeout and environment. The [single-host records](../results/matched/README.md) include a digest of every launched command. A separate [historical audit](../results/audits/README.md) covers the earlier work.

## Install the CPU tools

Use a fresh x86-64 Linux environment. The tested worker ran Ubuntu 24.04. The [bootstrap script](../docking_benchmarks/cpu/bootstrap.sh) installs build dependencies with apt when running as root. It downloads the Vina and GNINA binaries and builds QuickVina from a fixed revision. GNINA needs CUDA runtime libraries even in CPU mode. The bootstrap installs these libraries locally, and the runner disables GPU access.

```sh
export PREFIX="$PWD/build/tools"
bash docking_benchmarks/cpu/bootstrap.sh "$PREFIX" 4
export RUN="$PREFIX/python/bin/python"
export SCORE="$PREFIX/evaluator/bin/python"
```

`4` sets the number of build jobs. Keep preparation and scoring in [separate environments](../environments/README.md). They require different versions of RDKit. The script records the software versions and digests in `$PREFIX/bootstrap.json`.

## Prepare one case

Use the [Zenodo archive](https://zenodo.org/records/8278563). The first command downloads it to `sources/` and verifies its SHA-256 hash. The preparer checks the archive and reconstructs all 308 inputs. The staging command verifies the selected case and copies only its CPU inputs.

```sh
python3 -m docking_benchmarks.sources --fetch posebusters
"$RUN" -m docking_benchmarks.original.posebusters \
  --archive sources/posebusters_paper_data.zip \
  --inputs work/pb --answers work/pb-answers --require-exact
"$RUN" -m docking_benchmarks.stage posebusters work/pb work/example --case 5SAK_ZRY
```

Keep `work/pb-answers` on the evaluation host. The only dataset directory needed by the docking worker is `work/example`. It contains a case list, file hashes and the three files `protein.pdb`, `query.sdf` and `box.json` per prepared case.

## Run the programs

```sh
"$RUN" -m docking_benchmarks.run work/example --output work/runs/example \
  --tools "$PREFIX/tools" --obabel "$PREFIX/tools/obabel" --workers 1
```

This launches Vina, QuickVina 2, GNINA fast, GNINA default and smina in sequence. Each invocation uses one pinned CPU lane. To try QuickVina alone, add `--methods qvina2` here and to the evaluation command. The runner writes each command, exit status, duration and prediction digest in `runs/CASE/METHOD/result.json` under the output directory.

## Score the first predictions

Move the worker output back to the evaluator. Use a fresh file for every evaluation.

```sh
"$SCORE" -m docking_benchmarks.evaluate work/example --panel posebusters \
  --runs work/runs/example --answers work/pb-answers --case 5SAK_ZRY \
  --output work/example.csv
```

Small numerical changes can affect rankings. The [case records](../results/matched/posebusters.csv) contain the unrounded values and individual flags. A one-case CSV is labeled `smoke` and cannot replace a full panel.

## Run a full panel

For the current CPU protocol, select a [panel name](suite.md#run-one-panel) and run all three stages with the same name. For example, these commands reproduce the added Wierbowski panel including the repaired case. This panel requires no manual downloads.

```bash
bash benchmark.sh prepare wierbowski-added
WORKERS=4 bash benchmark.sh dock wierbowski-added
WORKERS=4 bash benchmark.sh score wierbowski-added
```

### Manual commands

Prepare the panel in the table below. The paths in each row refer to the outputs of the linked preparation commands. Staging checks the case IDs, preparation statuses and file fingerprints. The runner reads the panel's preparation setting directly.

| Panel argument | Prepared root | Evaluator answers | Preparation |
| --- | --- | --- | --- |
| `astex` | `work/astex-inputs` | `work/astex-answers` | [Astex](prepare-original.md) |
| `posebusters` | `work/posebusters-inputs` | `work/posebusters-answers` | [PoseBusters v2](prepare-original.md) |
| `wierbowski` | `work/wierbowski-inputs` | `work/wierbowski-answers` | [Wierbowski](prepare-original.md) |
| `posex` | `build/posex-original` | `sources/posex_set.zip` | [PoseX](posex.md#reproduce-the-original-inputs) |
| `tide` | `build/tide` | `build/tide/answers` | [Tide](tide.md) |
| `posex-added` | `build/expanded/posex` | `sources/posex_set.zip` | [Added PoseX](../datasets/added/README.md) |
| `wierbowski-added` | `build/expanded/wierbowski` | `work/wierbowski-added-answers` with the [repair](suite.md#prepare-the-eight-panels) | [Added Wierbowski](../datasets/added/README.md) |
| `tide-added` | `build/expanded/tide` | `build/tide-answers` | [Added Tide](../datasets/added/README.md) |
| `repairs` | `work/repairs/inference` | `work/repairs/answers` | [Corrected inputs](../datasets/corrections/README.md) |

For example, run all 463 additional PoseX cases with four independent CPU lanes.

```sh
"$RUN" -m docking_benchmarks.stage posex-added build/expanded/posex work/added
"$RUN" -m docking_benchmarks.run work/added --output work/runs/added \
  --tools "$PREFIX/tools" --obabel "$PREFIX/tools/obabel" --workers 4
"$SCORE" -m docking_benchmarks.evaluate work/added --panel posex-added \
  --answers sources/posex_set.zip --runs work/runs/added \
  --workers 4 --corrected --output work/added.csv
```

The [corrections](../datasets/corrections/README.md) have two parts. Use `--corrected` for the PoseX SDF reader. Omit it for the archived reader. Run `repairs` separately for the three Astex inputs and one Wierbowski input. Compare the archived and revised counts in the [change table](../results/CORRECTIONS.md).

To split one panel across machines, give each worker the same staged directory. Set `--shards N` and a distinct `--shard-index` from 0 through N−1. Use a separate output directory for each worker. Pass all directories after a single `--runs` argument. The evaluator requires exactly one record per method and case. Preserve failed attempts. A changed configuration requires a new output directory.

## Score your own predictions

Supply one `CASE.sdf` file per registered case in the receptor frame. Each file must contain the predicted query ligand, with the first record ranked first. The scorer reads only that record. Missing files, invalid outputs and preparation failures count as misses. For example, use the staged PoseBusters case above and put the file `5SAK_ZRY.sdf` in `work/predictions/`.

```sh
"$SCORE" -m docking_benchmarks.evaluate work/example --panel posebusters \
  --answers work/pb-answers --predictions work/predictions --name candidate --corrected \
  --case 5SAK_ZRY --output work/candidate.csv
```

For a full panel, remove `--case` from staging and scoring. Use `--corrected` throughout, particularly for PoseX-CD. The same [first-pose rule](protocol.md) applies to external files. This route has no execution receipts and reports no runtime. Keep the prediction directory and all inputs necessary to regenerate it.

For a complete panel, write the score file as `work/scores/posebusters.csv`. Use the name from `--name` to compare another method with GNINA default on those cases.

```sh
python3 -m docking_benchmarks.compare work/scores --panels posebusters --method candidate
python3 -m docking_benchmarks.compare work/scores --panels posebusters --method candidate --against vina
```

The optional `--against` selector accepts `vina`, `qvina2`, `gnina`, `ensemble` or `smina`. See [Compare two runs](suite.md#compare-two-runs) for comparisons covering all five CPU configurations.
