# Measurements from the common CPU run

The 10 panels contain **18,060 planned attempts** on 3,612 cases. The separate Astex site test repeats 16 of those cases, adding 80 attempts. Each row describes one configuration on one case. There is a row even when conversion failed and no program launched.

| Panel | Cases | First-pose measurements | PDBQT conversion | Execution checks |
| --- | ---: | --- | --- | --- |
| Astex Non-native | 1,112 | [astex.csv](astex.csv) | [Conversion](conversion/astex.csv) | [Audit](audit/astex.json) |
| PoseX-CD human | 463 | [posex.csv](posex.csv) | [Conversion](conversion/posex.csv) | [Audit](audit/posex.json) |
| PoseBusters v2 | 308 | [posebusters.csv](posebusters.csv) | [Conversion](conversion/posebusters.csv) | [Audit](audit/posebusters.json) |
| Wierbowski | 178 | [wierbowski.csv](wierbowski.csv) | [Conversion](conversion/wierbowski.csv) | [Audit](audit/wierbowski.json) |
| Tide | 33 | [tide.csv](tide.csv) | [Conversion](conversion/tide.csv) | [Audit](audit/tide.json) |
| PoseX-CD additions | 463 | [posex-added.csv](posex-added.csv) | [Conversion](conversion/posex-added.csv) | [Audit](audit/posex-added.json) |
| Wierbowski additions | 178 | [wierbowski-added.csv](wierbowski-added.csv) | [Conversion](conversion/wierbowski-added.csv) | [Audit](audit/wierbowski-added.json) |
| Tide additions | 37 | [tide-added.csv](tide-added.csv) | [Conversion](conversion/tide-added.csv) | [Audit](audit/tide-added.json) |
| Astex reverse | 488 | [astex-reverse.csv](astex-reverse.csv) | [Conversion](conversion/astex-reverse.csv) | [Audit](audit/astex-reverse.json) |
| PoseX-SD | 352 | [redocking.csv](redocking.csv) | [Conversion](conversion/redocking.csv) | [Audit](audit/redocking.json) |
| Alternative Astex sites | 16 | [astex-sites.csv](astex-sites.csv) | [Conversion](conversion/astex-sites.csv) | [Audit](audit/astex-sites.json) |

## Inspect one measurement

The [case index](../../datasets/metadata/entries.csv) lists the PDB sources. Run the commands below from the repository root. The second and third examples show the same receptor and query under different box rules.

```sh
python3 -m docking_benchmarks.case 5SAK_ZRY
python3 -m docking_benchmarks.case 1OYT_2CN0 --methods vina
python3 -m docking_benchmarks.case 1OYT_2CN0 --methods vina --alternate-site
```

The command shows the receptor and reference IDs, group, box, CPU lane, elapsed time, RMSD, failed checks and decision. The numbers before each configuration give the order on that case, starting at one. Only launched calls have a command. Paths are relative examples. The [command builder](../../docking_benchmarks/cpu/launch.py) also produced the original arguments. Each invocation requested one CPU thread, seed 17, exhaustiveness 8 and at most nine poses. The runner rotated the first method by case index within a panel.

| CSV value | Configuration |
| --- | --- |
| `vina` | AutoDock Vina 1.2.7 |
| `qvina2` | QuickVina 2.1 |
| `gnina` | GNINA 1.3.3 with `--cnn fast --cnn_scoring rescore --no_gpu` |
| `ensemble` | GNINA 1.3.3 with `--cnn_scoring rescore --no_gpu` and its default ensemble |
| `smina` | smina 2020.12.10 |

## Read a row

- `case` and `engine` identify the attempt within a file. `panel` is the scoring stratum. The added PoseX file contains separate human and nonhuman strata. `batch=corrected` records use of the [current reader and input corrections](../../datasets/corrections/README.md).
- `logical_cpu` is the pinned lane. `engine_order` starts at zero. All five methods for a case use the same lane. `seconds` measures elapsed time from launch through exit. A blank means no launch. See the [timing table](../TIMING.md) and [UTC run windows](wall-clock.json).
- `status` is the program exit status or a runner code. Code 124 means timeout, 125 means preparation failed and 126 means the process returned success but produced no output. `failure_detail` distinguishes known causes. `evaluation_error` marks the failed stage.
- `rmsd_angstrom` is the symmetry-aware distance from the experimental pose. `within_2A` requires RMSD ≤2 Å. `valid_top1` also requires all [20 physical checks](../../docking_benchmarks/protocol.py) on the same first pose. The individual check columns contain 1 for pass or 0 for fail. A missing value cannot pass. No later pose replaces an invalid one.
- The three `aromatic_` audit fields measure sensitivity to an alternative bond assignment. They never replace the main result. See [aromatic symmetry](../GEOMETRY.md).
- `command_sha256` hashes the ordered arguments with local paths reduced to case-relative filenames. `prediction_sha256` identifies the original output file, which may contain several poses. `receipt_sha256` identifies the unmodified per-call execution record.

`protein_sha256` and `query_sha256` in the [conversion tables](conversion/) identify the original PDBQT files. Open Babel can include a directory in the receptor name remark. `protein_content_sha256` removes that path prefix before hashing so the [Astex site comparison](../../docs/sites.md) can verify that the prepared receptors were otherwise identical.

## What can be verified?

The [software record](software.json) gives version numbers, preparation packages, release assets and executable hashes. The GNINA launcher hash can change with the installation directory. The release asset hash identifies the underlying binary. The [environment files](../../environments/README.md) specify the scorer and the rest of the installation.

The [worker audit](../../docking_benchmarks/cpu/audit.py) compares the actual inputs, commands, CPU assignments and predictions against the registered protocol. It checks the atom map for PDBQT predictions. The [exporter](../../docking_benchmarks/receipts.py) joins the checks to the predictions and rejects changes in case ID, engine, processor, status or duration. The audit’s `score_count` is zero because the docking workers produced no reference scores. Each panel was complete before the evaluator received its predictions. The timed programs had no access to evaluation files.

`bash benchmark.sh check` reconstructs the commands and input hashes, checks coverage, order and timing, verifies the published inventories and recalculates the tables. It can detect changes in the published records. Recomputing RMSD or the physical checks from coordinates requires the corresponding structure files and predictions. The repository does not redistribute those files or private worker logs. Follow the [rerun guide](../../docs/suite.md) to create a new set of measurements.
