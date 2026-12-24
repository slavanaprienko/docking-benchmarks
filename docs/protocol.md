# First-pose evaluation

[Run a case](reproduce.md) · [CPU results](../results/OVERVIEW.md) · [Archived and corrected results](../results/CORRECTIONS.md)

## What counts as a recovery?

Score the first pose returned by the engine before any separate relaxation. It must meet **both** conditions.

1. Its symmetry-aware heavy-atom RMSD from the experimental ligand is at most 2 Å in the aligned protein frame. Do not fit the predicted ligand to the reference.
2. That same pose passes all 20 checks in the pinned PoseBusters 0.4.4 redocking configuration. Checks cover input loading, identity, stereochemistry, molecular geometry and energy, and clashes and overlap with the protein and cofactors.

The [scorer](../docking_benchmarks/evaluate.py) records each flag separately. It verifies the [configuration digest](../docking_benchmarks/poses.py) before scoring. [PoseX](posex.md) uses its pocket alignment before scoring. For PDBQT output, recover atom coordinates from the first model with the verified index map and restore the query topology. A failure to prepare, execute, reconstruct or evaluate a case counts as a miss. A later pose cannot replace it.

Each case contributes one vote. The combined rate is the sum of recoveries divided by the sum of frozen roster sizes. A family with many cases contributes more than a small family. [Per-cohort tables](../results/CPU.md) give a more detailed view of differences between engines.

## Information available at inference

Each engine gets the same receptor, independently prepared query conformer and definition of the pocket for that case. File formats and conversions vary by engine. The experimental query coordinates stay with the evaluator.

| Cohort | Search region |
|---|---|
| Astex occupied and reverse, PoseX-CD, Wierbowski and Tide | A molecule bound to the receptor defines a box. Use the midpoint of its heavy-atom extrema on each axis and width `max(20 Å, span + 8 Å)`. |
| Astex apo | A 24 Å cube centered on matched protein residues. The native ligand identifies the local residues before alignment. |
| PoseBusters v2 and PoseX-SD | A 24 Å cube centered on the native ligand centroid in its own receptor. |

The last row covers redocking controls. Their centers come from the experimental pose. The other panels test cross-docking into a different receptor structure. The reported results measure known-pocket docking. They do not measure blind pocket discovery or virtual screening.

## File conversion and scoring

The [staging command](../docking_benchmarks/stage.py) reads the frozen panel and checks each prepared file against its fingerprint. It copies the query, receptor and box into a separate folder. The CPU programs receive the same geometric information. Representations and internal treatment of atoms can differ.

| Configuration | Program inputs | How scoring reads rank one |
| --- | --- | --- |
| GNINA default, GNINA fast, smina | PDB receptor and SDF ligand | Read the first SDF record. For PoseX-CD, map heavy-atom coordinates back to the query graph before alignment. |
| Vina, QuickVina 2 | Shared PDBQT receptor and ligand | Stop at the end of model one. Use the Meeko atom index map to recover the heavy-atom coordinates on the supplied query. |

For Vina and QuickVina, Meeko 0.6.1 converts the ligand once per case. Open Babel prepares the receptor at pH 7.4, except on PoseX-CD where Meeko prepares the receptor and handles alternate locations. See the [conversion code](../docking_benchmarks/run.py) and [PDBQT map checks](../docking_benchmarks/cpu/pdbqt.py). If conversion fails, both programs record a miss.

The [alignment code](../docking_benchmarks/independent/alignment.py) transforms PoseX-CD predictions into the experimental protein frame after inference. Other panels supply references in the docking frame. The [same function](../docking_benchmarks/protocol.py) classifies every pose. A missing physical check never passes. The [reader fix](../datasets/corrections/README.md#six-additional-posex-cases) only changes how the PoseX SDF mapping handles stereo-defining hydrogens.

## CPU settings

[Engine commands](../docking_benchmarks/cpu/launch.py) use one CPU thread, no GPU, seed 17, exhaustiveness 8 and up to nine returned poses. The timeout is 300 seconds for individually timed calls. GNINA 1.3.3 runs with `--cnn_scoring rescore --no_gpu`. Its fast configuration also uses `--cnn fast`. The other programs are smina 2020.12.10, AutoDock Vina 1.2.7 and QuickVina 2.1.

The [timing report](../results/TIMING.md) separates individual calls, shared conversion and total wall time. The common host used 32 pinned logical CPUs on 16 physical cores. Invocation time runs from launch through output and process exit, including startup, model loading, engine-specific preparation and failures. Shared input preparation, external file conversion and scoring lie outside that clock. The [historical timing table](../results/EARLIER_TIMING.md) has gaps for three PoseX CPU controls. The single-host repeat timed all five configurations. The supplementary GPU comparison reports batch intervals separately.

## Scope of the comparison

The datasets can share proteins, chemical series and training structures with published methods. The eligibility rules and recorded exclusions fix the evaluated cases. They do not establish training independence for every comparator. Rates on the additions depend on their composition, especially the 301 nonhuman PoseX cases. Compare engines within the same column.

## Reference integrity

Scoring checks the PoseX archive and the [reference fingerprints](../datasets/README.md#reference-fingerprints) for the other panels. A missing or changed reference stops evaluation. A missing prediction from a failed attempt counts as a miss. If a record says that a prediction was saved but its bytes have changed or disappeared, evaluation stops so file corruption cannot silently count as a failure.

## What was replayed

The original measurements come from several runs. The shared runner exposes their CPU command settings in one place. The tables recompute success from every stored RMSD and set of physical flags, including historical records. The [replay study](../results/REPLAY.md) checks the scorer by evaluating saved predictions again. Running the engine again also tests input reconstruction and search. Neither step guarantees bitwise agreement between machines. See the [environment notes](../environments/README.md) for the observed platform difference.

## Aromatic bond assignments

An SDF can store the same aromatic ring with different alternating single and double bonds. A graph matcher that treats those assignments literally can miss a symmetry. In a regression test, rotating the atom assignment of benzene by one position leaves the same six occupied points. The standard loader gives 1.5 Å. Perceiving the aromatic ring gives 0 Å.

Use `--audit-aromaticity` with the [scoring command](suite.md#audit-and-score) to record both results. The [additional calculation](../docking_benchmarks/aromatic.py) copies the same first pose and reference, finds rings and assigns aromaticity, then calls the same PoseBusters RMSD routine. It preserves coordinates, protein alignment, reference set and all 20 original physical checks. The audit writes `aromatic_rmsd_angstrom`, `aromatic_valid_top1` and `aromatic_error` beside the standard result. If the extra calculation fails, the primary measurement stands. Never take the better score case by case.
