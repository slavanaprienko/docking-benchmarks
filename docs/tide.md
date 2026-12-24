# Tide 2026 · Human temporal cross-docking

Can a docking program place a new ligand in a protein structure released before the ligand’s experimental pose? In the original panel each receptor came from 2025 and each query structure from 2026. The expansion allows a 2026 receptor if it predates the query.

| Selection | Candidate pairs | Cases | UniProt accessions |
| --- | ---: | ---: | ---: |
| [Original](../datasets/original/tide/ledger.csv) | 48 | 33 | 33 |
| [Added](../datasets/added/tide/ledger.json) | 121 | 37 | 18 |
| [Combined](../results/EXPANDED_CPU.md#tide) | 169 | 70 | 49 |

Two accessions appear in both sets. The [paired analysis](../results/EXPANDED_CPU.md) keeps all the cases from each accession together. Proteins and chemical series can recur in a model’s training data.

## How the cases were selected

The [source inventory](../datasets/original/tide/inventory.tsv) has 22,104 chain and component records from 11,376 structures. It combines public [PDBe](https://www.ebi.ac.uk/pdbe/), [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) and [RCSB PDB](https://www.rcsb.org/) metadata. A row records a potential ligand in an entry. It does not establish contact with that protein chain.

The inventory covers human X-ray structures with one protein entity, resolution ≤2.5 Å, R-free 0.05–0.30 and one mapped UniProt accession. The source screen restricted ligand mass to 180–650 Da, checked component definitions and used publication and protein descriptions to select entries relevant to medicinal chemistry. The `research_context` column flags a title match. The pair selector does not use that flag. Reproduction starts from the recorded inventory because live annotations change.

**Original panel.** Use chain A, one candidate component per entry and different Chemical Component Dictionary (CCD) codes for the two ligands. For each accession, order eligible pairs by the 2025 receptor’s resolution, R-free and entry ID, then by the same fields for the 2026 reference. Take the first pair. Check [excluded PDB IDs](../datasets/original/tide/original-excluded-endpoints.txt) and structural eligibility. A rejected pair has no replacement.

**Expansion.** The [selection code](../docking_benchmarks/tide/expand_inventory.py) combines the inventory with a [later PDBe snapshot](../datasets/added/tide/pdbe-2025plus.json) and [31 RCSB metadata batches](../datasets/added/tide/rcsb-metadata/). It checks ligand quality and specifies an earlier receptor, a different ligand, and limits on repeated accessions and scaffolds. See the [thresholds](../datasets/added/README.md#frozen-selection) and [all candidate pairs](../datasets/added/tide/candidate-roster.json).

The 13,068 excluded PDB IDs can be reconstructed from the [frozen exclusion list](../datasets/added/posex/training-endpoints.json) and all groups without the `legacy_` prefix in the [benchmark index](../datasets/added/posex/benchmark-endpoints.json). The [offline check](../docking_benchmarks/selection.py) must reproduce the 121 pairs, the complete decision logs and the metadata checksums.

## What the programs received

We used the earlier protein, an ideal CCD conformer of the new ligand and a box. For each axis, the center is the midpoint of the earlier ligand’s extrema. The side length is `max(20 Å, span + 8 Å)`. The site ligand stays with the preparer. The experimental coordinates of the new ligand and its protein stay with the evaluator.

For each structure we use the first model, chain A, standard protein residues, positive occupancy and blank or A alternate locations. We omit hydrogens, water, ions and other components from the protein. We require a complete heavy-atom copy of each ligand with matching atom names and elements, a connected query and different canonical isomeric graphs.

To place the reference in the earlier receptor’s frame, match Cα atoms by residue type, number and insertion code within 10 Å of the earlier ligand. Require at least eight matches. Fit the later protein onto the earlier one by least squares. Keep cases with local fit RMSD ≤2 Å and transformed ligand centroids within 6 Å of each other. These checks happen before any docking.

All five configurations use the [same CPU protocol](protocol.md#cpu-settings). Each case runs the five calls in sequence on one CPU lane. Different cases can run in parallel. Score the first pose without fitting the predicted ligand or applying a separate relaxation. Every failed attempt counts as a miss. Differences in the tables use 10,000 paired resamples of UniProt accessions with seed 17.

## Reproduce the selection

With Python 3.11 or newer, rebuild the original candidate list and compare every byte. Both commands work offline.

```sh
python3 -S -m docking_benchmarks.tide.roster | cmp - datasets/original/tide/candidates.csv
bash benchmark.sh check
```

To check both selections, use the [preparation environment](reproduce.md#install-the-cpu-tools). The command also verifies the PoseX expansion. RDKit can warn about rejected source records. The check fails if any selection or decision log differs.

```sh
"$RUN" -m docking_benchmarks.selection
```

## Prepare the panel

The [candidate table](../datasets/original/tide/candidates.csv) fixes the original 48 pairs. To fetch their structures and generate the first panel, run

```sh
"$RUN" -m docking_benchmarks.tide.fetch
"$RUN" -m docking_benchmarks.tide.prepare
```

Compare the regenerated ledger and digests in `build/tide/` to the [recorded decisions](../datasets/original/tide/ledger.csv) and [file manifest](../datasets/original/tide/manifest.sha256). The [full procedure](suite.md) handles staging, docking and scoring. Use `tide` for the original panel and `tide-added` for the expansion.
