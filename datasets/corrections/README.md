# Repaired inputs and reader corrections

The [case-level changes](../../results/CORRECTIONS.md) address three reproducible problems. They keep the original case IDs, denominators, query chemistry and reference poses. [Archived results](../../results/ARCHIVE.md) remain available. Timeouts, crashes and other unresolved conversion failures stay in the tables as misses.

## Three Astex receptors

The element field on one arginine backbone carbon read `DU` in each of three PDB files. All 15 engine calls failed. The atom name was `C`. Distances to Cα ranged from 1.515 to 1.542 Å and distances to O ranged from 1.227 to 1.241 Å. The repair changes only the two PDB element columns to carbon.

| Case | Atom serial |
| --- | ---: |
| `1OF1_1E2I` | 3578 |
| `1OF1_1E2K` | 3636 |
| `1OF1_1P7C` | 3548 |

The [repair script](../../docking_benchmarks/repair.py) checks the original file digest, residue name, atom name, serial and element before writing to a separate directory.

## One Wierbowski query

`w1975` failed both attempts to generate a starting conformer in the original preparation. The repair first discards the source conformer and constructs the query from its canonical isomeric SMILES. It embeds the heavy atoms with ETKDGv3 using seed 17. Reading the result back and assigning stereochemistry from 3D must reproduce the original isomeric graph. All five configurations receive the same new input. All five programs produced a first pose. Their RMSDs ranged from 5.49 to 7.43 Å, so all five remain misses. The internal energy check also failed for all five.

RDKit 2023.09.5 on ARM64 generated this start. The same seed produced a different conformer on Linux x86-64. The [35 generated positions](w1975-start.json) are the ETKDG coordinates without an atomic graph or experimental positions. The [repair code](../../docking_benchmarks/repair.py) discards the source conformer, verifies the hash of the canonical isomeric SMILES, restores those positions, checks stereochemistry from 3D and requires the exact registered file hash. The `embed_heavy` function retains the generation recipe.

## Recreate the four reruns

Use the [CPU environment](../../docs/reproduce.md#install-the-cpu-tools), [original Astex preparation](../../docs/prepare-original.md) and [Wierbowski archive](../README.md). Keep the original inputs and results intact.

```sh
"$RUN" -m docking_benchmarks.repair --astex work/astex-inputs \
  --astex-answers work/astex-answers \
  --archive sources/crossdocked_ds_data.tar.gz --output work/repairs
"$RUN" -m docking_benchmarks.stage repairs work/repairs/inference work/repaired-worker
"$RUN" -m docking_benchmarks.run work/repaired-worker --output work/runs/repairs \
  --tools "$PREFIX/tools" --obabel "$PREFIX/tools/obabel" --workers 4
"$SCORE" -m docking_benchmarks.evaluate work/repaired-worker --panel repairs \
  --answers work/repairs/answers --runs work/runs/repairs --output work/repairs.csv
```

Staging checks the [repaired input fingerprints](input-manifest.json). Per-invocation times come from the reruns on an AMD EPYC 9654. The [raw records](../../results/records/repaired-inputs.csv) include all five configurations for each case.

The 15 Astex reruns yielded 13 valid first poses. Linux x86-64 and macOS arm64 agreed on the geometry and all physical flags for those poses. The five Wierbowski records use the arm64 evaluator.

## Six additional PoseX cases

The archived SDF reader rejected GNINA default, GNINA fast and smina outputs for `7WA2_BEN`, `7XVU_BCZ`, `7XVU_ZMR`, `7XVV_BCZ`, `7XVW_ZMR` and `9BOM_RKX`. RDKit retained explicit hydrogen atoms used to express double-bond stereochemistry, so the atom counts differed from those of the heavy-atom query.

Use `--corrected` in the [PoseX scoring command](../../docs/reproduce.md#run-a-full-panel). If ordinary hydrogen removal leaves extra atoms, the [reader](../../docking_benchmarks/poses.py) also removes stereo-defining hydrogens. It still requires matching heavy-atom counts, element identities and connectivity. It restores query bond orders and uses the first prediction's coordinates, as in the original PoseX evaluation.

This change recovered 16 valid first poses from 18 previously unreadable files. The [rescored records](../../results/records/posex-hydrogens.csv) retain the original execution times. No second pose or new docking run enters this correction.
