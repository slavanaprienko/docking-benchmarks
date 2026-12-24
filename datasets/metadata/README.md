# PDB entries, repeated inputs and protein groups

The [case index](entries.csv) links each of 3,612 case IDs to its docking receptor and experimental reference structure. It contains 2,789 PDB codes. For redocking the codes match. For cross-docking they differ. The [builder](../../docking_benchmarks/quality/structures.py) reads the registered case lists and file hashes. It never opens a prediction or a results table.

## One input per case

The main comparisons retain every registered case. A separate **3,599-case view** measures sensitivity to repeated inputs and withdrawn records. We defined it before scoring the new CPU runs. The earlier study was already public.

1. Flag either endpoint if it appears in the [January 2026 wwPDB list of obsolete entries](https://pdbsnapshots.s3.amazonaws.com/20260101/pub/pdb/data/status/obsolete.dat). This affects eight cases.
2. Compare SHA-256 hashes of the three files passed to the runner after the [documented repairs](../corrections/README.md). Inputs match only when the receptor PDB, query SDF and box JSON all match byte for byte.
3. Among the remaining cases with identical inputs, keep the lexicographically first case ID. That removes five more rows. Use the same representative for every program, including when it failed.

The `selection` column is `keep`, `retired` or `repeat`. The `representative` column names the retained case or stays blank if no eligible case shares the input. `identical_inputs` counts the entire set including the row itself. The full 3,612 cases correspond to 3,606 unique input triples, of which 3,599 have a retained representative. Coordinates and scores play no role in this choice beyond checking that the **input** files match.

Two Astex pairs also have identical reference files. The other repeats in Wierbowski and Tide have different experimental observations. Dropping the latter loses information, which is why the [full results](../../results/OVERVIEW.md) keep them. The [audit tables](../../results/QUALITY.md) list every affected case. No criterion uses the reference location, the experimental quality of the pose, or how well a program performed.

The list of formal successors has two empty entries. The [notice for 2CDD](https://www.rcsb.org/structure/removed/2CDD) identifies 2BT0 as the same coordinates. Both generate the same Astex input here. The [notice for 7D6O](https://www.rcsb.org/structure/removed/7D6O) identifies 8J79 as the duplicate. Only 7D6O appears in these panels. We retain the source files in the primary evaluation. A successor can change a case even when the identifier change looks simple.

The January snapshot predates 75 Tide endpoints. We also compared the full list with the [entry index](https://files.wwpdb.org/pub/pdb/derived_data/pdb_entry_type.txt) and [withdrawal list](https://files.wwpdb.org/pub/pdb/data/status/obsolete.dat) dated December 19, 2026. Those files accounted for all 2,789 entries, with the same eight withdrawals. These live links change over time. The fixed January list determines the reproducible flag.

To compare two complete sets of scores with this rule, use `--unique-inputs` as shown in the [comparison guide](../../docs/suite.md#compare-two-runs). The [one-input table](../../results/UNIQUE.md) reports the change in recovery for each configuration.

## Protein groups

The two redocking studies have disjoint PDB accessions. They can still contain the same protein. The [protein records](polymers.json) use the [January 1, 2026 wwPDB snapshot](https://www.wwpdb.org/news/news?year=2026), one mmCIF file per accession. The file for 7D6O comes from the obsolete branch. This metadata check never substitutes a structure into the benchmark.

For every polypeptide entity, read its deposited UniProt accessions from `_struct_ref` and its canonical sequence from `_entity_poly.pdbx_seq_one_letter_code_can`. Preserve isoform suffixes. Remove whitespace from the sequence, uppercase it and hash it. An entry without a UniProt accession can still match by sequence. The records include the source hash, entity number, sequence length, sequence digest and accession list.

Join two cases if they share any deposited UniProt accession or exact sequence. Include transitive links. Label each connected component by the smallest case ID. The [membership file](redocking-groups.csv) reports two calculations.

| Grouping | Cases | Groups |
| --- | ---: | ---: |
| PoseBusters v2 alone | 308 | 293 |
| PoseX self-docking alone, January metadata | 352 | 318 |
| Both redocking panels together | 660 | 573 |

Of the 573 joint groups, 38 span both sources. A group can reflect a shared protein chain outside the binding site. Different groups can still contain homologs. The [registered companion study](../companions/README.md) retains its 313 groups from the original sequence and SIFTS mapping. The 318 count above uses a different annotation source so that both collections can be checked the same way.

## Verify

From the root of a checkout with Python 3.11 or newer, reconstruct the roster, selection and connected components offline.

```sh
python3 -S -m docking_benchmarks.quality.metadata
```

To check all 660 original protein records and the withdrawal list against the archive as well, use the [preparation environment](../../docs/reproduce.md#install-the-cpu-tools). The compressed files take about 165 MB. The script verifies every digest.

```bash
"$RUN" -m docking_benchmarks.quality.metadata --sources sources/metadata --fetch
```

Omit `--fetch` and keep `--sources sources/metadata` to repeat the check on local copies. Coordinates, the original mmCIF files and docking outputs are outside this repository.
