# Prepare the original CPU cohorts

Set `RUN` as shown in the [installation guide](reproduce.md#install-the-cpu-tools). For preparation alone, you can set `RUN` to a Python 3.12 interpreter with [these packages](../docking_benchmarks/original/requirements.txt).

These commands recreate 1,598 frozen cases from the upstream datasets. They use Python and chemistry packages, with no docking engine installed. The repository contains case identifiers, source fingerprints and prepared-file hashes. Obtain the source archives directly from the providers under their terms.

| Cohort | Frozen roster | Source files |
| --- | ---: | --- |
| Astex Non-native | 1,112 pairs from 65 native complexes, including 877 occupied and 235 apo receptors | `astex_diverse_set.tar.gz` and `astex_non_native_set.tar.gz` from [CCDC](https://www.ccdc.cam.ac.uk/support-and-resources/downloads/) |
| Wierbowski generalization | 178 aligned pairs from 27 pockets | [Aligned structures](https://bits.csb.pitt.edu/files/gnina1.0_paper/crossdocked_ds_data.tar.gz), [pair list](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt), [generalization list](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/cd_not_training.txt) |
| PoseBusters v2 | 308 redocking cases | `posebusters_paper_data.zip` from [Zenodo record 8278563](https://zenodo.org/records/8278563), using the [v2 selection](https://github.com/maabuu/posebusters/issues/16) |

[Source and roster SHA-256 pins](../datasets/original/sources.json) · [Frozen inference files](../datasets/original/frozen-inputs.csv) · [Frozen reference hashes](../datasets/original/frozen-references.csv)

## Build local inputs

Use Python 3.12 and the pinned preparation dependencies. Use x86-64 Linux when checking against the historical preparation environment.

```sh
"$RUN" -m docking_benchmarks.original.astex \
  --diverse sources/astex_diverse_set.tar.gz \
  --non-native sources/astex_non_native_set.tar.gz \
  --inputs work/astex-inputs --answers work/astex-answers

"$RUN" -m docking_benchmarks.original.wierbowski \
  --archive sources/crossdocked_ds_data.tar.gz \
  --pairs sources/ds_cd_input_pairs.txt \
  --generalization-list sources/cd_not_training.txt \
  --inputs work/wierbowski-inputs --answers work/wierbowski-answers

"$RUN" -m docking_benchmarks.original.posebusters \
  --archive sources/posebusters_paper_data.zip \
  --inputs work/posebusters-inputs --answers work/posebusters-answers \
  --require-exact
```

Each command verifies the archive SHA-256 before reading structures. The Wierbowski command validates each frozen `wNNNN` case against its line in the 7,970-case pair list. Supplying the generalization list independently checks that it selects exactly the same 178 cases. The Astex command verifies archive pair membership, occupancy, local C-alpha match counts and fit RMSDs against the frozen records. The PoseBusters command reads the 308 pinned v2 identifiers from the manifest.

The input and answer directories must be separate new paths. The inference directory holds `roster.csv`, `inputs/CASE/protein.pdb`, `query.sdf`, `box.json` and `site.sdf` for occupied cases. It also holds `input-manifest.json` with generated file hashes and `preparation.json` with the comparison against the historical bytes. Any preparation failure stays on the roster with its error. The evaluator directory contains `CASE/truth.sdf`, `answer-manifest.json` and its separate verification record. Use [staging](reproduce.md#run-a-full-panel) to create a separate worker directory with the three CPU inputs per prepared case.

## What preparation uses

- Astex uses standard-residue heavy atoms from the alternate receptor protein MOL2. It preserves the historical PDB serialization and source atom types. `ligand001.pdb` supplies the occupied-site atom cloud. The native ligand supplies query chemistry and delineates native C-alpha atoms within 10 Å. Match the same residue types by reciprocal nearest neighbors within 3.5 Å, require six matches and a fit within 2 Å, then transform the native ligand into the alternate receptor frame for isolated evaluation. An apo 24 Å box is centered on the mean of the aligned native C-alpha atoms. The occupied-site box uses the marker extrema.
- Wierbowski copies the published aligned receptor and receptor-bound site ligand. The aligned query SDF supplies canonical isomeric SMILES and isolated reference coordinates. Astex and Wierbowski independently embed query SMILES with ETKDGv3, seed 17, one thread and a deterministic random-coordinate retry. Wierbowski uses a 250-iteration limit. Astex uses the RDKit iteration default. Both remove hydrogens before writing the query and check its chemistry after serialization.
- PoseBusters v2 copies the authors' receptor and independent starting conformer. Its 24 Å box is centered on the experimental ligand heavy-atom centroid. The original experimental pose is written only to the answer directory.

## Check a prepared copy

```sh
"$RUN" -m docking_benchmarks.original.verify posebusters \
  --inputs work/posebusters-inputs --require-exact

"$RUN" -m docking_benchmarks.original.verify astex \
  --inputs work/astex-inputs --answers work/astex-answers

python -m unittest docking_benchmarks.original.test_original
```

Verification checks full roster membership and validates the generated file manifest before comparing with the historical hashes. `--answers` is needed only on the verifier. Both preparation and verification accept `--require-exact` for a byte-for-byte audit. Preparation keeps its receipts and complete roster when that audit reports differences.

## Rebuild verification

The archived inference runs record RDKit 2023.09.5 and NumPy 1.26.4. A local Apple arm64 rebuild against the pinned source archives reproduced all 308 PoseBusters cases byte-for-byte. All 1,112 Astex pairs passed the registered local alignment checks. All Astex receptors and all 877 occupied markers matched the historical file bytes. The 235 apo boxes matched within floating-point precision, including 48 exact byte matches. All 1,112 reference poses matched in coordinates and stereochemistry, with 53 files differing in how the equivalent bond wedges were written. The pinned Wierbowski lists reproduced the exact 178 frozen pairs, and embedding succeeded for all 178 using the archived original aligned ligand records.

ETKDG output varies across platform builds even with the same seed and RDKit version. On Apple arm64, 57 Astex and 25 Wierbowski query files matched the historical x86-64 bytes. Astex embedding with the RDKit default and a 250-iteration limit produced identical local bytes for all 65 native ligands. Use the hash report to establish parity for the inputs on your machine. The reported historical outcomes apply to the frozen inputs identified by the published hashes.

On the Linux x86-64 verification worker the canonical query graphs reproduced all 1,290 Astex and Wierbowski starting SDF files byte for byte. The shared staging command requires the registered query and protein hashes. For Astex apo boxes, it also accepts the [registered box fingerprint](../datasets/original/astex-apo-boxes.json) after rounding all six values to eight decimal places. This handles differences at the last digits of the protein fit. Use `--require-exact` in the original preparation verifier for strict byte comparison.
