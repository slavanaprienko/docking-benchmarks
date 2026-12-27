# Headwaters 1

Headwaters is a pose dataset for developing a docking engine from scratch. The main task is **cross-docking**. Predict where the query ligand binds in a structure of the protein solved with a different ligand. A separate redocking control uses the query ligand's own receptor. Both tasks supply a search box.

[Counts and overlap audit](AUDIT.md) · [Training and evaluation guide](../../docs/headwaters.md) · [Implementation](../../docking_benchmarks/headwaters)

## Roles

| Cases | Permitted use |
| --- | --- |
| [Training](train.csv) | Fit parameters and preprocessing. Use [five inner folds](folds.csv) to compare designs. |
| [Validation](validation.csv) | Select a candidate. Only the judge receives the labels. |
| [Release test](test.csv) | Assess a frozen release. Only the custodian receives the labels. |
| Original and companion benchmarks | Retrospective comparisons after freezing an engine. These results have already informed prior research. |
| Historical additions | Only the rows marked `train` in [legacy.csv](legacy.csv) may enter development. Other additions stay in quarantine. |

The [published CPU comparison](../../results/CPU.md) is intact. Its expanded sets and pooled total contain examples now used for training. Never claim them as independent evidence for an engine developed on Headwaters. The five original panels can be run separately with `bash benchmark.sh prepare original` and the corresponding `dock` and `score` commands.

Headwaters is a **box-only** study. Cross-docking uses a site established independently of the experimental query pose. In the redocking control, the experimental ligand defines the box. Report the two tasks separately.

The public tables are for auditors. **Give developers the [isolated kit](../../docs/headwaters.md#start-with-the-development-kit)**. The identifiers and source information here can be used to retrieve reference structures. Isolation depends on how the files are deployed. It also depends on keeping model selection away from test results.

## What goes into one example

- `protein.pdb` contains the supplied receptor in the evaluation coordinate frame.
- `query.sdf` contains one ligand conformer. New PDB starts come from a graph alone.
- `box.json` gives the midpoint of the receptor ligand's coordinate extrema and the full spans plus 8 Å, with a minimum side of 20 Å. The query's measured coordinates play no part in the cross-docking box. A redocking control uses its own ligand for the box. Added cases retain their registered boxes.
- `truth.sdf` holds the experimental pose in the receptor's frame. Only the training package contains it alongside the inputs. Cross-docking labels are transfers of measured coordinates, so they carry alignment and receptor-conformation uncertainty.

Ligand atom order can differ from the experimental file. The [target adapter](../../docking_benchmarks/headwaters/targets.py) matches the graph including stereochemistry, preserves the start's heavy atom indices and supplies the target coordinates in that order. Different permutations of chemically equivalent atoms may describe the same pose.

## From a structure to a label

**Select the crystal.** The [PLINDER September 2026 index](https://cameo3d.org/plinder/PLINDER-2026-09/index/) supplies entry, ligand, pocket and density metadata. We use an explicit [source-organism list and inclusion rules](../../docking_benchmarks/headwaters/catalog.py). We retain X-ray entries with resolution at most 2.8 Å, R-free above 0.01 and at most 0.32, one mapped UniProt accession and both registered sequence-cluster assignments.

A qualifying site has one proper noncovalent ligand, one ligand residue, a resolved stereochemical template, 8–65 heavy atoms, molecular weight above 105 and at most 900 Da, at least five pocket residues, at least two interacting residues and crystal contacts involving fewer than a quarter of the ligand atoms. Both ligand and pocket mean RSCC must reach 0.80. Ligand mean RSR must be at most 0.35, mean occupancy at least 0.90, with one conformer and no reported chirality outliers. Missing required metrics fail. If a deposition has several qualifying systems, the system validation flag, density metrics, contacts and stable system ID determine one representative.

**Check the deposited structure.** We fetch the [PDB mmCIF and Chemical Component Dictionary](https://www.rcsb.org/docs/programmatic-access/file-download-services) records and verify their fingerprints. The first deposited model must contain the ligand copy and contacts. We match heavy atoms to the dictionary by name and element and check completeness, occupancy, alternate locations, observed stereo, connectivity and SDF round trips. The receptor keeps protein chains and selected monatomic metals. We choose a consistent alternate within each residue, strip hydrogens and other nonpolymer records and require an intact backbone at the binding site. These steps can exclude assemblies requiring additional symmetry mates.

**Generate an independent start.** The dictionary supplies an isomeric molecular graph. RDKit ETKDGv3 uses seed 17 and one thread, with a random-coordinate retry. We use MMFF or UFF optimization when parameters are available and center the conformer on its heavy atoms. Neither the protein frame nor the observed ligand coordinates enter conformer generation. The three added panels keep their historical starts and source-specific preprocessing. [Historical preparation](../added/README.md)

**Transfer a pose.** The new cross-docks require distinct depositions with the same accession and different ligands. Align the principal contacting chains globally. At least 80% of the shorter chain must match identically. Use identical residues with Cα within 10 Å of the respective ligands. At least ten matches must cover 60% of the smaller site. Fit only N, Cα and C atoms with a proper rotation and translation. At most three rounds remove residues with backbone RMSD over 2.5 Å. Keep at least eight and 80% of the initial matches. The final backbone RMSD must be at most 1.5 Å.

The transferred ligand centroid must be within 6 Å of the receptor ligand centroid. Its atoms must fit the box with 1 Å tolerance per face and stay at least 1.2 Å from receptor atoms. We consider up to 24 receptor choices per query, cycling deterministically through four ligand-similarity bands. Validation and test retain at most three per query. Identical three-file inputs count once, with cross-docks taking priority over redocks.

**Check physical validity.** We test each native label in its own receptor and each selected projection in the other receptor. We use the same [PoseBusters configuration](../../docking_benchmarks/poses.py) and [20 checks](../../docking_benchmarks/protocol.py) as the CPU benchmark. The reference must match itself to within 0.001 Å and pass every physical check. For cross-docks both source complexes and the transferred label must pass. Screening labels in this way can favor compatible receptor conformations. Do not compare the resulting rates directly with an unfiltered benchmark.

**Audit the additions.** The [historical ledger](legacy.csv) covers all 3,612 previous cases. We retain only eligible additions with matching query and reference graphs, a reference inside the registered tolerance and valid chemistry and geometry. Tide and Wierbowski already provide the reference in the receptor frame. For PoseX additions we fit matching protein Cα positions once, requiring at least 20 correspondences, 80% coverage of the shorter protein and RMSD at most 2 Å. The historical PoseX scorer retains its original alignment procedure. The additions receive a separate provenance label because their original selection rules differ from the new PLINDER screen.

## Leakage controls

A random pair split could put A→B in training and B→A in testing. We reserve **both endpoints** before creating a case list. We also check obsolete PDB IDs, successors, duplicate aliases and all mapped protein chains. We screen against all originals and both companion panels. New validation and test cases also avoid the entire added collection, including quarantined rows.

| Evidence | Exclusion or grouping rule |
| --- | --- |
| Structure identity | Shared PDB ID, successor or registered duplicate, including either side of a pair |
| Protein identity | Shared mapped UniProt accession, with isoform suffixes removed, or shared RCSB cluster at 30% or 50% sequence identity |
| Direct alignment | MMseqs2 alignment of at least 30 positions, with ≥30% identity covering ≥80% of the shorter chain, or ≥45% identity spanning at least 100 residues on each chain |
| Binding site | Foldseek chain alignment with at least eight matched site residues and 60% coverage of the smaller site. Cα RMSD ≤2 Å plus identical residues covering half the smaller site, or ≥80% coverage and RMSD ≤1.5 Å |
| Protein domain | Shared mapped Pfam IDs join groups inside Headwaters. We report remaining shared domains with historical panels separately. |
| Ligand | Same normalized parent, same InChIKey connectivity block, same nonempty typed Murcko scaffold, or Morgan fingerprint Tanimoto ≥0.60 |

The [protein index](proteins.jsonl.gz) uses [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) and [RCSB sequence clusters](https://www.rcsb.org/docs/programmatic-access/file-download-services). [MMseqs2](https://github.com/soedinglab/MMseqs2) compares protein sequences of at least 30 residues. The site screen uses [Foldseek](https://github.com/steineggerlab/foldseek) on prepared protein chains with an evaluable backbone. It defines a site as Cα positions within 10 Å of the box center, using chains with at least 30 complete residues and four site residues. This is a local structural screen, distinct from the backbone fit used to make a cross-docking label. The screen compares each distinct historical input site. A structure used only as the source of a historical label is covered by the entry and sequence checks.

Ligand screening removes stereo, isotope and atom-map labels, selects the fragment parent and neutralizes where possible. We compute 2,048-bit radius-two Morgan fingerprints without chirality. Empty acyclic scaffolds do not match by themselves. We repeat the historical comparisons on the prepared graph. For the new three-way split we screen the ligands of both complexes. A historical benchmark's ligand screen uses its registered queries. The final audit compares all distinct fingerprint pairs across each protected boundary using independent integer bit counts.

**Assign whole protein groups.** We take connected components of the protein links, including Pfam, even if only a chain of intermediate structures connects two entries. Any group with an eligible historical addition goes to training. Groups containing only entries absent from the prior inventories go to test. A mixed group can contribute an unlisted cross-dock if both endpoints are eligible and the number of omitted structures is at most 16 or at most four times the eligible count. Older members of a test group stay out of every split.

For the remaining groups, select approximately one quarter for validation within each power-of-two size bin by a stable hash. Remove conflicts with historical additions from validation and test. Preserve test chemistry first, then validation chemistry, then training chemistry. Quarantine lower-priority conflicts. Group assignment and chemistry checks never read method scores. The [allocator](../../docking_benchmarks/headwaters/partition.py) and [independent audit](../../docking_benchmarks/headwaters/audit.py) are separate implementations.

**Tune inside training.** Five inner folds balance both task sizes and the number of protein groups. In each round, leave one set of groups out. Purge fitting rows if the ligand of either constituent complex conflicts with a held-out ligand under the same chemistry rules. Each example is evaluated in exactly one round. The full training list is available for the final fit.

**Account for previous work.** The [prior inventory](prior.json) records the intersections with earlier cross-docking caches and rosters, crystallographic training collections, redocking and preparation inventories and the PDBbind 2020 protein–ligand index. Each source includes its size and the SHA-256 of the sorted, unique, uppercase entry IDs with one LF per ID. An inventory match is a conservative exposure flag. These records do not establish whether any particular weight used a structure. Only the release test excludes every listed intersection. A prior inventory may contain related proteins outside the test entries.

The decision to check both proteins and ligands draws on [DataSAIL](https://www.nature.com/articles/s41467-025-58606-8) and [Leak Proof PDBBind](https://arxiv.org/abs/2308.09639). Headwaters defines its own thresholds and splits. They cannot rule out distant homology, missing annotations, unrecognized chemical similarities or exposure through other training data. A grouped holdout tests different protein groups and chemistries. It does not establish prospective performance on future depositions. [Mapping gaps and observed overlap](AUDIT.md#cross-split-overlap)

## Files

| Evidence | Contents |
| --- | --- |
| `train.csv`, `validation.csv`, `test.csv` | One row per case, task, protein group, source, ligand, both PDB IDs, preparation keys, sampling rank and SHA-256 digests for the input triple and reference |
| `folds.csv` | Five fitting, checking and purge decisions per training case |
| `legacy.csv` | Disposition, reason and overlap witnesses for each previous benchmark case |
| `prior.json` | Six prior inventory sizes, hashes and two lists per source. `intersection` covers PDB candidates and `historical` covers the earlier panels, including both endpoints. |
| `inventory.json` and `inventory.jsonl.gz` | Source snapshots, selection counts and the chosen system per qualified deposition |
| `proteins.jsonl.gz` and `queries.jsonl.gz` | Sequence clusters, accessions, domains and historical query hashes and fingerprints |
| `screen.json`, `screen.jsonl.gz`, `candidates.jsonl.gz` | First-pass exclusions, witnesses and surviving candidates |
| `sources.json` and `sources.jsonl.gz` | PDB and component provenance including hashes for compressed and decoded mmCIF files |
| `structures.jsonl.gz`, `added.jsonl.gz`, `resources.jsonl.gz` | Preparation outcomes and fingerprints for prepared and model-facing files |
| `sequences.json`, `pockets.json` and the two `*-links.jsonl.gz` files | Alignment coverage and protein pairs crossing the registered thresholds |
| `alignment.jsonl.gz`, `projections.jsonl.gz` | Pair selection counts, fixed protein transforms, alignment quality and receptor sampling order |
| `native-checks.jsonl.gz`, `added-checks.jsonl.gz`, `projected-checks.jsonl.gz` | Failed checks per attempted label. An empty list means all passed. |
| `decisions.jsonl.gz`, `sizes.json`, `audit.json` | Split and exclusion decisions, frozen counts and independent overlap measurements |

In a cross-dock, `query` identifies the structure carrying the experimental label. `receptor` identifies the supplied protein. The two preparation keys name the files used to construct a case. An earlier added pair has one composite preparation key for both sides. `rank` refers to receptor sampling order, never a docking prediction. Each compressed table has one JSON record per line. No source coordinate archive, prediction or model weight is needed to replay the assignments.

## Rebuild the study

**Offline audit.** In a checkout, use Python 3.11 or later and run `bash headwaters.sh check --replay`. It verifies the evidence digests, regenerates all split and fold assignments and rosters, and compares the resulting counts and reports. It uses the deposited checks and similarities. To recalculate these from coordinates, follow the next steps.

**Single role.** The [package guide](../../docs/headwaters.md#build-the-packages) recreates exactly one role. Most users need this route. PDB records and chemical component definitions can be revised upstream. The builder accepts a changed gzip wrapper if the decoded mmCIF remains identical. It stops on a different deposition or definition. Retain the registered cache for long-term use.

**Full reconstruction.** On a clean x86-64 Linux data host, obtain the two [CCDC archives](../README.md) under the provider's terms and place them in `sources/`. Run the following from the repository root. Staging uses the same preparation scripts as the CPU comparison. You do not need the comparator executables.

```sh
bash headwaters.sh install
bash headwaters.sh stage all
PREVIEW=1 bash headwaters.sh rebuild work/reproduction
WORKERS=8 bash headwaters.sh rebuild work/reproduction
```

The rebuild downloads source metadata, computes historical fingerprints, fetches crystal records, prepares the native and transferred labels, repeats the alignment and physical checks, assigns roles and compares the result with the published files. `HW_INPUTS` defaults to `work/inputs`. `HW_SNAPSHOT` can point to the directory containing the seven registered [index files](inventory.json) and the [SEQRES snapshot](sequences.json). Rolling source URLs may have changed. Supply the matching snapshot if that happens. The fixed prior-exposure list remains an input to the reconstruction.

Use `HW_INDEX=frozen` if only the published metadata are available. This option starts with the deposited inventory, protein mappings and sequence comparisons. It repeats the historical ligand screen, molecular preparation, structural site comparisons, cross-dock construction, physical checks and split assignment. Both routes accept `HW_RAW` for an existing PDB and CCD cache. For a full reconstruction the cache includes the original `components.cif.gz` as well as the per-component files.

The projection check saves each completed query in `projection-cache/`. To resume that stage, run `PREVIEW=1` with the same rebuild arguments, then repeat the printed command ending in `--cache …/projection-cache` and the subsequent commands. The cache binds each batch to its alignments, coordinate files and evaluation code. A damaged batch stops the run.

## Data attribution

The inventory and annotations are a filtered, normalized extract of the [PLINDER tables](https://plinder-org.github.io/plinder/dataset.html). The original [license](upstream/PLINDER-LICENSE.txt) and [notice](upstream/PLINDER-NOTICE.txt) apply to those materials. The extraction omits affinity labels. Structural records come from the [Protein Data Bank](https://www.rcsb.org/pages/usage-policy). The historical panels retain their [source-specific terms and citations](../README.md). Obtain coordinates and archives from the providers under the applicable terms.
