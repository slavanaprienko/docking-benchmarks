# Original CPU panels

The original evaluation covers **2,094 cases**. [Results by engine](../../results/OVERVIEW.md) include all cases, including failed predictions. See the [first-pose protocol](../../docs/protocol.md) for software versions, search regions and scoring.

| Panel | Cases | Input information |
|---|---:|---|
| Astex Non-native, occupied | 877 | Bound molecule in the alternate receptor |
| Astex Non-native, apo | 235 | Aligned pocket residues |
| PoseX-CD Human | 463 | Different bound molecule in the receptor |
| PoseBusters v2 | 308 | Native receptor and crystal-centered box |
| Wierbowski | 178 | Site molecule in the receptor entry |
| Tide 2026 | 33 | Earlier receptor structure with a different ligand |

[All original cases](cohorts.csv) · [Data sources and checksums](../README.md) · [678 additional cases](../added/README.md)

## Astex Non-native

The [pair list](astex.csv) matches 1,112 non-native receptor structures to 65 query complexes from the Astex Diverse set. The occupied subset includes cases where the site marker is chemically similar or identical to the query.

Convert protein MOL2 files to heavy-atom PDB files for standard residues. Use the MOL2 substructures for sequential residue identifiers. Normalize each native ligand's MOL record terminator, assign charge +1 to neutral nitrogen atoms with total bond order four, sanitize and remove hydrogens. Twenty-four native ligands needed charge normalization. Generate an ETKDGv3 query conformer from canonical isomeric SMILES with seed 17 and a random-coordinate retry. Check the canonical isomeric SMILES again after writing the SDF.

Select native Cα atoms within 10 Å of the native ligand. Match residues of the same type by reciprocal nearest neighbors within 3.5 Å. Require at least six matches and local protein alignment RMSD ≤2 Å. All 1,112 pairs passed. Transform the reference ligand into the alternate receptor frame for scoring. For apo receptors the box center is the mean of the matched protein positions.

## Wierbowski

The [GNINA pair list](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt) contains 7,970 pairs across 92 pockets. The [178 original cases](subset.csv) are the complete [GNINA 1.0 generalization subset](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/cd_not_training.txt). Its name refers to the published split. Training overlap can differ for later models.

Columns one and three of the source list identify the receptor and its marker. Column two provides query chemistry and the reference pose in the supplied aligned frame. Generate a new ETKDGv3 starting conformer from canonical isomeric SMILES with one thread and seed 17. Retry with random coordinates if embedding fails. Never reuse the experimental conformer as a fallback.

## PoseBusters v2, Tide and PoseX

- **PoseBusters v2** uses the [308 identifiers](posebusters-v2-ids.txt) with the supplied receptor, reference ligand and independent starting conformer. This is the only redocking panel.
- **Tide 2026** uses [one selected pair per human target](tide/ledger.csv). The PDB Chemical Component Dictionary supplies the query graph and ideal coordinates. See the [temporal selection and alignment rules](../../docs/tide.md).
- **PoseX-CD** uses the [independent-pocket protocol](../../docs/posex.md) on 463 human cases. The receptor-bound marker defines the site once per receptor. The two CPU GNINA runs used the same cases and evaluation as the other CPU baselines. Their invocation timings are separate from the original batch measurements.

## Per-case records

[CPU outcomes](../../results/records/cpu-original.csv) contain the five CPU configurations on Astex, Wierbowski, Tide and PoseBusters, plus both CPU GNINA configurations on PoseX. [Independent-pocket outcomes](../../results/records/posex-independent.csv) supply PoseX results for the three other CPU engines and six GPU configurations. The [leaderboard](../../results/README.md) joins those files with the three added cohorts.

In CPU outcome files, `ensemble` denotes GNINA default, `gnina` denotes GNINA fast, and `qvina2` denotes QuickVina 2. See the [timing table](../../results/TIMING.md) for processor-specific timings and the number of timed calls.

## Recreate the results

- [Rebuild Astex, Wierbowski and PoseBusters](../../docs/prepare-original.md) from their source archives.
- Use the [PoseX reconstruction](../../docs/posex.md#reproduce-the-original-inputs) and the [Tide protocol](../../docs/tide.md) for the two remaining panels.
- [Stage the inputs, run and score](../../docs/reproduce.md#run-a-full-panel) with the shared commands. The [corrections](../corrections/README.md) explain the separate Astex reruns.
