# Additional cross-docking and redocking tests

The Astex Non-native and PoseBusters v2 panels already include their full case lists. These two companion studies change the source of the query ligand or the source collection. They have separate scores.

| Study | Source cases examined | Included | Groups | Files |
| --- | ---: | ---: | ---: | --- |
| Reverse Astex pairs | 1,112 | 488 | 53 native receptors | [Cases and boxes](astex-reverse/roster.csv) · [All decisions](astex-reverse/selection.csv) |
| PoseX self-docking with the redocking protocol | 718 | 352 | 313 protein groups | [Cases and boxes](redocking/roster.csv) · [All decisions](redocking/selection.csv) |

The [selection code](../../docking_benchmarks/companions/) reads source structures and registered metadata. It never reads a program’s predictions or success rates. A failed preparation check during panel construction has an entry in the selection file. Once a case joins the roster, a conversion, search or scoring failure counts as a miss for that method.

## Reverse Astex pairs

In the original study, one ligand can account for many cases because it is docked into different versions of a protein. Reversing a pair varies the query while holding the receptor fixed. For instance, `1SQN_1A28` predicts the ligand from 1SQN in receptor 1A28. The companion case `rev_1A28_1SQN` predicts the ligand from 1A28 in receptor 1SQN.

For each occupied pair from the [CCDC archives](https://www.ccdc.cam.ac.uk/support-and-resources/downloads/), the preparer checks the bound molecule against the [January 2025 wwPDB component dictionary](https://pdbsnapshots.s3.amazonaws.com/20250101/pub/pdb/data/monomers/components.cif.gz). The observed atom names or dictionary aliases, elements, connectivity and stereochemistry must agree. A source ligand with a nearest protein contact below 1.75 Å or above 5 Å is excluded. Those distances flag possible problems without diagnosing them.

| First reason a source pair did not qualify | Pairs |
| --- | ---: |
| No bound ligand on the alternate receptor | 235 |
| Component atom names or inventory did not match | 170 |
| Multiple ligand residues | 70 |
| Repeated receptor and ligand connectivity | 58 |
| Stereochemistry disagreement | 34 |
| Unusable component definition | 23 |
| Possible covalent contact or overlap in the source structure | 23 |
| Same connectivity as the receptor’s own ligand | 5 |
| Connectivity disagreement | 2 |
| Ligand too far from its source protein | 2 |
| Inconsistent element | 1 |
| Independent embedding or stereochemical round trip failed | 1 |

The distinct-ligand check uses RDKit’s element graph, ignoring bond orders, charge and stereochemistry. For duplicates, the first eligible donor in PDB ID order supplies the reference. The 488 pairs have 480 distinct starting-file hashes. They reuse 53 of the original 65 sites. A statistical comparison should treat cases from the same native complex as related, even across the two directions.

The receptor’s original ligand defines the box. The query starts from isomeric SMILES embedded with ETKDGv3 at seed 17, with the same deterministic retry as the [original preparation](../../docs/prepare-original.md). The evaluator uses a separate copy of the observed ligand. The local protein fit requires at least six reciprocal Cα matches and a fit RMSD of at most 2 Å.

### Receptor quality

Some source MOL2 files label standard protein atoms `Du`. The [preparer](../../docking_benchmarks/companions/reverse.py) assigns carbon or oxygen only at explicitly listed atom names. It omits isolated terminal atoms labeled `LYS N` with ambiguous element types only when the residue has no other atoms, the preceding carbonyl carbon lies 1.20–1.30 Å away and the site marker is over 20 Å away. Any other unexpected element stops preparation. Among the 53 retained receptors, this resolves 149 element labels and omits five ambiguous terminal atoms in 2BM2 and 2BSM. The per-receptor counts repeat in each case row. Count them once per group.

## Redocking

[PoseX](https://huggingface.co/datasets/CataAI/PoseX) supplies 718 self-docking cases. The selection removes 99 PDB entries in PoseBusters v2, 112 additional entries from PoseX cross-docking, two other cross-docking endpoints and 153 entries on the [prior exclusion list](../added/wierbowski/excluded-endpoints.txt), in that order. Each of the remaining 352 starts has the same isomeric graph as its reference and differs by at least 0.01 Å after a diagnostic rigid fit. The program receives the original, unaligned start. The reference protein contact must fall between 1.75 and 5 Å.

The box is a 24 Å cube centered on the heavy-atom centroid of the selected experimental ligand, exactly as in the PoseBusters v2 redocking control. The scorer uses that selected reference in the native receptor frame. This gives more pocket information than the cross-docking task. Keep redocking scores separate.

The [grouping rule](../../docking_benchmarks/companions/selection.py) joins entries sharing a UniProt accession or an exact protein sequence, including transitive links. Disjoint PDB identifiers do not rule out similar proteins or shared chemistry.

The [paired results](../../results/COMPANIONS.md) compare both docking directions on the same 488 pairs. A separate [metadata check](../metadata/README.md#protein-groups) measures how many protein groups span the two redocking sources.

## Reproduce the panels

Use the [Linux environments](../../docs/reproduce.md#install-the-cpu-tools). Place the two CCDC archives in `sources/` under the provider’s terms. The public archives can be downloaded and verified from the command line.

```bash
set -euo pipefail
python3 -m docking_benchmarks.sources --fetch astex posex ccd
for panel in astex-reverse redocking; do
  "$RUN" -m docking_benchmarks.companions "$panel" \
    --sources sources --output "work/prepared/$panel"
  "$RUN" -m docking_benchmarks.stage "$panel" "work/prepared/$panel" "work/inputs/$panel"
done
```

Preparation checks every decision, group, box and input and answer digest against the committed rosters. Only transfer the staged `work/inputs` directories to the docking worker. The [common CPU settings](../../docs/protocol.md) apply to both panels.

```bash
set -euo pipefail
for panel in astex-reverse redocking; do
  "$RUN" -m docking_benchmarks.run "work/inputs/$panel" \
    --output "work/runs/$panel" --tools "$PREFIX/tools" \
    --obabel "$PREFIX/tools/obabel" --workers 32
done
```

Transfer the finished runs and the worker’s `bootstrap.json` to the scoring machine. Use the `score_panel` function in the [evaluation instructions](../../docs/suite.md#audit-and-score).

```bash
score_panel astex-reverse work/prepared/astex-reverse/answers
score_panel redocking work/prepared/redocking/answers
```
