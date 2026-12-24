# Checking the inputs without looking at predictions

The [dataset checks](../results/QUALITY.md) ask three questions. Does each start describe the same molecule as its reference at the level of heavy-atom connectivity? Does it appear to copy the reference geometry? Is the binding site plausibly inside the search box?

Run the checks on the **evaluation machine** after [preparing the full suite](suite.md). This is the machine with the answer files. The command reads no predictions or engine measurements.

```bash
export SCORE="$PREFIX/evaluator/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$SCORE" -m docking_benchmarks.quality --output work/quality.csv
```

The [script](../docking_benchmarks/quality/__main__.py) checks the registered input and reference fingerprints first. It expects the directory layout produced by `bash benchmark.sh prepare all`. Use `--panels astex posex` for just those panels. The [published CSV](../datasets/quality.csv) contains the results, including cases with no warnings.

## What the fields mean

| Field | Test |
|---|---|
| `references` | Number of experimental ligand records for this case |
| `placed` | Number that can be placed in the frame of the search box |
| `connectivity` | At least one reference matches the start in number of heavy atoms, elements and graph connectivity |
| `same_distances` | At least one matching graph has the same sorted set of interatomic distances to within 0.001 Å |
| `same_coordinates` | A matching graph and distance set also share the same point cloud in the source files. Every atom has an atom of the same element within 0.001 Å in the other structure, in both directions |
| `centroid_gap_angstrom` | Minimum distance from a reference heavy-atom centroid to the search box, rounded to four decimals. A centroid inside the box has distance zero |

The graph test ignores bond order, protonation and stereochemistry. The distance test is invariant under translation, rotation and reflection. Two different structures can have the same distance distribution. The coordinate comparison uses the original input files before any protein alignment. A flag warrants checking the source of the starting conformer. It cannot by itself establish how the conformer was generated.

## The site check

For a centroid `c`, box center `b` and full side lengths `s`, the distance is the Euclidean norm of `max(abs(c − b) − s/2, 0)`, taken component by component before the norm. The audit reports a gap only when all references can be placed. This avoids calling the box distant when the closest experimental ligand may be the one missing.

Astex, Wierbowski, Tide and both redocking controls already supply references in the receptor frame. PoseX-CD requires a local protein superposition. During [pose scoring](posex.md) the region used for alignment depends on the predicted pose. This diagnostic has no predicted pose. Instead it uses the box center as a fixed landmark in the input structure.

For each PoseX reference, PyMOL 3.0.0 selects residues with a backbone N, C or Cα within 10 Å of a reference heavy atom in the native structure, or within 10 Å of the box center in the input structure. It fits the native region to the input region with `align` and applies that transform to the reference. Fits retaining fewer than 20 aligned atoms or exceeding 2.5 Å after refinement count as unplaced. Treat the remaining distances as estimates. A failed alignment can reflect a poor site choice, missing residues or different chains.

## Whole-protein check

The local check could not place all reference ligands for 27 PoseX-CD cases. To check these cases another way, we used the same second rule on all 926 cases. The [script](../docking_benchmarks/quality/frames.py) reads only the PoseX source archive, case metadata and boxes. It never sees a prediction.

1. Match Cα atoms by chain, residue number, insertion code and residue type in the first protein models. Use the highest occupancy for a repeated Cα atom. Require at least 20 matches covering at least 80% of the smaller Cα set.
2. Fit the reference protein to the input protein by least squares over **all** matching Cα positions. Permit rotation and translation only. Do not refine the alignment by dropping residues. If protein RMSD exceeds 2.5 Å, leave the gap blank.
3. Apply that single transform to every experimental ligand. Record the minimum centroid gap using the same formula as the local check. The fit does not use either ligand to select atoms or to choose a transform.

For a whole protein, sequence numbering changes can break the correspondence and motion between domains can obscure an otherwise good site match. A localized alignment can also fail when the center of the registered box lies far from the target residues. The [comparison](../results/QUALITY.md#what-explains-the-27-incomplete-local-alignments) keeps both measurements.

Use the preparation environment and the verified `sources/posex_set.zip` archive to recompute and compare every row.

```sh
"$RUN" -m docking_benchmarks.quality.frames
```

The [published measurements](../datasets/metadata/posex-frames.csv) record the two Cα counts, number matched, protein RMSD in ångströms and gap in ångströms. Missing means the check was inconclusive. Zero means a centroid was inside or on the boundary, to four decimal places.

## Checking alternative Astex boxes

Prepare the [alternative sites](sites.md) first. Rerun the diagnostic on the 16 changes using exactly the same reference files.

```bash
"$SCORE" -m docking_benchmarks.quality --panels astex-sites --output work/astex-site-checks.csv
```

The [report](../results/QUALITY.md) compares the two versions on all 1,112 cases. The [checker](../docking_benchmarks/quality/report.py) requires identical case identifiers, connectivity, distance and coordinate checks, and reference counts for each paired record.

## How the audit affects the tables

The complete roster remains the primary comparison. A centroid outside the box, for example, could expose an issue with the rule used to choose the site. Removing those examples would change what the benchmark measures. The [documented repairs](../datasets/corrections/README.md) address reproducible format and preparation errors. They preserve case IDs and reference coordinates.
