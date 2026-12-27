# Data sources

[Headwaters](headwaters/README.md) supplies the training, validation and release-test splits for pose prediction. For new engines, use the [development kit](../docs/headwaters.md). The [historical ledger](headwaters/legacy.csv) identifies exactly which additions went into training.

This repository distributes case identifiers, selection records, file fingerprints and results. Obtain the coordinate archives from their providers under the applicable terms. Checking the result tables needs only the files in this repository.

The [companion panels](companions/README.md) add 488 reverse Astex pairs and 352 redocking cases under separate protocols. Their rosters contain the boxes, input and reference fingerprints, and group assignments.

| Dataset | Original cases | Added cases | Source and selection |
|---|---:|---:|---|
| Astex Non-native | 1,112 | 0 | [CCDC Astex Diverse and Non-native downloads](https://www.ccdc.cam.ac.uk/support-and-resources/downloads/) · [pairs](original/astex.csv) |
| PoseX-CD | 463 | 463 | [PoseX archives](https://huggingface.co/datasets/CataAI/PoseX) · [original human panel](../docs/posex.md) · [added roster](added/posex/roster.csv) |
| PoseBusters v2 | 308 | 0 | [Authors’ archive](https://zenodo.org/records/8278563) · [v2 selection](https://github.com/maabuu/posebusters/issues/16) · [identifiers](original/posebusters-v2-ids.txt) |
| Wierbowski | 178 | 178 | [Aligned structures](https://bits.csb.pitt.edu/files/gnina1.0_paper/crossdocked_ds_data.tar.gz) · [pair list](https://github.com/gnina/models/blob/0207e0250ac7066d4d2b137d2735487608ee6e5a/data/Gnina1.0/ds_cd_input_pairs.txt) · [original subset](original/subset.csv) · [added roster](added/wierbowski/roster.csv) |
| Tide 2026 | 33 | 37 | [PDBe](https://www.ebi.ac.uk/pdbe/) and [RCSB PDB](https://www.rcsb.org/) · [selection](../docs/tide.md) · [added roster](added/tide/roster.csv) |

“Original” means the first frozen panel used here. PoseX and Wierbowski are subsets of larger upstream collections. The expansion selects additional cases within those collections. Tide pairs structures deposited at different times. See the [expansion guide](added/README.md) for the selection rules and reconstruction commands.

The [box table](boxes.csv) contains one row per case, in the same order used by the CPU runner within each panel. The six numbers are the center and full side lengths in ångströms, in the receptor coordinate frame. The checker reconstructs each box and compares its SHA-256 digest with the registered input.

The [dataset audit](../results/QUALITY.md) checks all 3,612 starting structures against the references. It also tests a [second way to locate the Astex pocket](../docs/sites.md). The [case-level flags](quality.csv) remain visible even when the audit finds no problem.

The [PDB entry index](metadata/entries.csv) identifies both structures in every case. The [metadata audit](metadata/README.md) lists retired identifiers, repeated docking inputs and shared proteins across the two redocking collections.

## Obtain the sources

With Python 3.11 or newer and curl, run the following commands from the repository root. Omit `--fetch` to check a local copy. Existing files with the wrong digest fail verification and are left in place.

```sh
python3 -m docking_benchmarks.sources --fetch posex wierbowski posebusters
python3 -m docking_benchmarks.sources astex
```

The first command reads the [pinned URLs and hashes](original/sources.json). The second checks both CCDC archives after you download them to `sources/`. [Tide](../docs/tide.md#prepare-the-panel) fetches the individual structures and chemical component definitions. Use the [full-suite guide](../docs/suite.md) to prepare the inputs.

## File fingerprints

| File | Digest |
|---|---|
| `astex_diverse_set.tar.gz` | SHA-256 `e3cff1519d717bde4c3f92412ad5e63db7d09457de93da75d69a691d27c5b20a` |
| `astex_non_native_set.tar.gz` | SHA-256 `5d1c5949a12c69931c8cb36567cb1c5ff6c23702caea6100d5edfa591b7b3eb9` |
| `posebusters_paper_data.zip` | SHA-256 `495a8f432ee5612c0dfa3cc582829f112bfca3c29dddc2db2c3a8dc7609e721c` |
| `crossdocked_ds_data.tar.gz` | SHA-256 `166ade36ad9a761c797bd4c85bfca19125b24dd3da4584e60d79ebe69c380f02` |
| `ds_cd_input_pairs.txt` | SHA-256 `751146cdd7964f2d05cc94f8013bb6310431fd04b8f21d63e2535f5e0fdc5ee9` |
| `cd_not_training.txt` | SHA-256 `076d93ff501af55286a30b9c24d9f18926a8cc394b75290a4aed8faced9843ae` |
| `posex_set.zip` | SHA-256 `66e2314ddcd9eea769a8fb000ffe21be5d6bbf799eb3ebe288ad657490eae186` |
| `posex_cif.zip` | SHA-256 `9fab878c2c972825b149e0ee88596f07cacc78bd540b654259ae124d97d7dcc6` |

The PoseBusters paper archive also includes Astex **Diverse** redocking cases. The 1,112 cross-docks here require the separate CCDC **Non-native** archive. CCDC may require an account and acceptance of its terms. For structures and component definitions fetched directly from the PDB, see the [RCSB usage policy](https://www2.rcsb.org/pages/usage-policy).

## Reference fingerprints

The evaluator checks the SHA-256 digest of the processed PoseX archive for all 926 PoseX cases. The other 1,846 cases are covered by the [original reference hashes](original/frozen-references.csv), [Tide manifest](original/tide/manifest.sha256) and [added reference hashes](added/frozen-references.csv). The added Wierbowski references include the repaired case, `w1975`.

In the Astex rebuild, 53 SDF files used equivalent stereochemical bond wedges. If the file hash differs, the [reference check](../docking_benchmarks/fingerprints.py) compares a [second fingerprint](original/astex-reference-poses.json) of the ordered atoms, their coordinates, connectivity, bond types and isomeric SMILES. All 1,112 reference poses passed. This exception applies only to Astex.
