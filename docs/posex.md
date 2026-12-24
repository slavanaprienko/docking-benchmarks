# PoseX-CD Human 463 — Independent Pocket

How often does a docking engine recover the position of a new molecule when a structure shows where a different molecule binds? This study uses 463 human cross-docks from [PoseX](https://huggingface.co/datasets/CataAI/PoseX), covering 128 receptor structures and 38 PoseX groups.

## Who gets to see what?

1. Select one site per receptor. Align the source receptor mmCIF to the supplied benchmark protein by matching alpha carbons. If the assembly fit fails, try matching individual chains. Accept a fit within 0.25 Å. Two structures needed chain fits.
2. Find organic nonpolymer components with at least six occupied heavy atoms and three carbons. Take the component with the most distinct protein heavy atoms within 5 Å, requiring at least eight. Retain only its heavy-atom positions and elements. The coordinates represent a potential binding site. Automatic selection may pick a cofactor or the wrong site.
3. Use that same site for every query against this receptor. No site component had the same component code as its query. Each engine receives the supplied cross-docking receptor and an independent starting conformer of the query. The experimental query coordinates stay outside pose generation and ranking.
4. Freeze the first output before evaluation. Score the pose exactly as returned. Never select another pose based on the result.

The five CPU configurations get **identical numerical boxes**. Each axis uses the midpoint of the site coordinates and a width of `max(20 Å, span + 8 Å)`. The [CPU worker](suite.md#send-only-the-docking-inputs) receives the receptor, query start and box. The site molecule stays on the preparation machine.

The [historical GPU study](../results/GPU.md) used the same source of site information, with different ways of passing it to the programs. SurfDock took the site points directly. This changes what the method can infer about pocket shape. Use the CPU table for a controlled comparison with identical bounds.

## How engines use the site

- **SurfDock** uses the site points to define the pocket and crop the surface. We ran both released [models](https://github.com/Intelligent-Drug-Discovery-Lab/SurfDock/tree/6420335c79c7dc83157ffc2ea8e15f84f4bf5e5c) with 40 draws, 20 steps, a 3 Å scoring cutoff and ESM-2 layer 33 embeddings. The highest-confidence draw is the prediction.
- **AutoDock Vina 1.2.7**, **QuickVina 2.1**, **GNINA 1.3.3** and **smina 2020.12.10** use the same axis-aligned bounds, seed 17, exhaustiveness 8 and up to nine modes. The first mode is the prediction. Vina and QuickVina use shared Meeko PDBQT inputs. GNINA and smina use the receptor PDB and starting SDF. Meeko may discard unmatched residues. For receptors that failed standard preparation we used protein atom records and resolved alternate atom locations before conversion.
- **Uni-Dock 1.2.0** uses the same bounds and Meeko inputs with GPU detail mode and Vina scoring.
- **Uni-Dock 2** uses the same box with the balanced search preset, seed 17 and up to nine poses. The input receptor is converted to DMS and queries are grouped by receptor.
- **Vina-GPU 2.1** uses the Meeko inputs and the same box with 8,000 search lanes, heuristic search depth and seed 17.
- **AutoDock-GPU 1.6** uses AutoGrid 4.2.6 maps with 0.375 Å spacing. We round each box dimension up to an even number of grid intervals. The engine returns its lowest-energy pose from 20 genetic algorithm runs with heuristics and automatic stopping enabled, using seed 17.

GPU refers to the docking engine’s use of CUDA or OpenCL. GNINA combines CPU search and GPU neural scoring. CPU docking can run without a GPU.

## What counts as a hit?

One point requires symmetry-aware heavy-atom RMSD at most 2 Å after pocket alignment **and** all 20 physical checks on that same first pose. Missing files, rejected molecules and failed evaluations count as misses. Each case contributes one vote, even when several cases involve the same protein.

We used the [PoseX alignment procedure](https://github.com/CataAI/PoseX/blob/3d563881f9744e480e26799bbd9ebf88be1ff435/scripts/complex_structure_alignment.py) and the [pinned evaluator](../docking_benchmarks/independent/alignment.py). Each engine can refine its own poses internally. These tables exclude any separate OpenMM relaxation after docking.

## How to read timing

The supplementary GPU runs used a Linux host with an NVIDIA H100 and a CPU quota of 22.1 cores. For each run, we divide elapsed wall time between the first and last saved successful output by the number of intervening output intervals. For SurfDock, timestamps come from the candidate archives. The other workflows timestamp their selected poses. These batch measurements exclude initial setup, benchmark scoring and any later relaxation. They include interference from other jobs. Runs used different worker counts and search budgets, so timing ratios cannot establish a single-query speedup at equal resources.

The [published PoseX scorer](https://github.com/CataAI/PoseX/blob/3d563881f9744e480e26799bbd9ebf88be1ff435/scripts/calculate_benchmark_result.py) also reports group averages. Those percentages answer a different question. The [public SurfDock converter](https://github.com/CataAI/PoseX/blob/3d563881f9744e480e26799bbd9ebf88be1ff435/scripts/convert_to_model_input.py) provides query crystal coordinates for surface preparation. The independent-site result is a local run under changed conditions. It does not reproduce or invalidate the published score.

## Limits

Training independence has not been established across every model. The score depends on receptor preparation, ligand chemistry, the site selector and sampling budget. It does not establish generalization to new protein families, affinity prediction or the ability to prioritize actives.


## Verify the tables

From the repository root run `python3 -m docking_benchmarks.leaderboard --check`. The [current measurements](../results/matched/posex.csv) cover all five CPU configurations. The [earlier records](../results/records/posex-independent.csv) cover three CPU controls and six GPU workflows, with the two GNINA CPU configurations in [a separate file](../results/records/cpu-original.csv). The [combined report](../results/EXPANDED_CPU.md) resamples whole receptor groups, retaining each method’s outcomes and all cases in a sampled group. It uses 10,000 paired bootstrap replicates and seed 17.

## Reproduce the original inputs

Download `posex_set.zip` and `posex_cif.zip` from the [dataset repository](https://huggingface.co/datasets/CataAI/PoseX) into `sources/`. The preparation script verifies both archives. It reads the [frozen registration](../datasets/added/posex/registration.json) and [original roster](../datasets/added/posex/original-roster.json).

Using the [preparation environment](reproduce.md#install-the-cpu-tools), run

```sh
"$RUN" -m docking_benchmarks.independent.prepare_expansion --original \
  --processed sources/posex_set.zip --raw sources/posex_cif.zip --output build/posex-original
```

Use `posex` in the [full-panel example](reproduce.md#run-a-full-panel). The [fingerprints](../datasets/original/posex/input-manifest.json) cover 463 receptors, starting conformers, boxes and site files. The shared CPU runner takes the box. The GPU workflows above used their own input adapters. The repository includes their recorded results and settings. The CPU installer covers the five CPU configurations only.
