# Earlier CPU execution checks

These records cover the earlier runs. The [single-host records](../matched/README.md) cover all five configurations on the current panels.

The [auditor](../../docking_benchmarks/cpu/audit.py) compares each recorded invocation with the prepared case and the [shared command builder](../../docking_benchmarks/cpu/launch.py). It checks input and binary fingerprints, the exact box center and dimensions, case-specific filenames, search flags, CPU affinity, method order, exit status, timing, and predicted-file digests. For successful Vina and QuickVina calls it also checks that the recorded PDBQT map still identifies the query atoms.

| Study | Cases | Attempts | Calls with verified commands and boxes | Saved predictions verified |
| --- | ---: | ---: | ---: | ---: |
| [Added PoseX](posex/) | 463 | 2,315 | 2,307 | 2,263 |
| [Added Wierbowski](wierbowski/) | 178 | 890 | 883 | 848 |
| [Added Tide](tide/) | 37 | 185 | 185 | 180 |
| [Repaired inputs](repairs/) | 4 | 20 | 20 | 20 |

The first three rows cover the archived additions. The four reruns replace earlier attempts. They do not add cases to any denominator. A call may time out or fail without a prediction. Fifteen of the 3,390 original attempts on the additions never reached the engine.

The JSON files summarize checks on retained worker outputs. They contain case IDs, counts and inventory digests. The `score_count` field refers to per-attempt JSON files. The repair run wrote its [scores directly to CSV](../records/repaired-inputs.csv). The archived original panels predate this audit format. Their individual measurements are available in [CPU records](../records/cpu-original.csv) and [independent-pocket records](../records/posex-independent.csv).

## Verify a new run

After all five methods finish the [example](../../docs/reproduce.md#run-the-programs), run

```sh
"$RUN" -m docking_benchmarks.cpu.audit work/example work/runs/example \
  --inputs-root work/example --bootstrap "$PREFIX/bootstrap.json" \
  --require-artifacts --output work/audit
```

For PoseX, also pass `--preparation posex`. For multiple workers pass each output directory as a separate positional argument and repeat `--bootstrap` once per worker in the same order. Use `--shared-worker` only for historical batches that also scheduled other programs. It checks the original schedule but reports only the five registered configurations.

The repository's offline check validates the public inventories against the rosters and case-level results. A fresh audit of molecular files requires the prepared files and saved predictions from your run. The repository does not distribute those structures.

## Unresolved preparation failures

After the [input corrections](../../datasets/corrections/README.md), five added cases still lack PDBQT inputs. Each contributes a miss for both Vina and QuickVina. The other programs' results are retained.

| Cases | Observed issue |
| --- | --- |
| `7ZB3_XYP` and `7ZGZ_IVG` | The receptor converter found tied histidine templates at residue 100. |
| `8QDI_6D6` and `8QDI_SDU` | Receptor preparation raised an index error on the same receptor. |
| `w0128` | Meeko returned no atom type for the selenium in the ligand. |

Changing the histidine assignment, substituting a different receptor or replacing the selenium would require a new preparation protocol. The recorded failures remain visible in the [failure counts](../FAILURES.md).
