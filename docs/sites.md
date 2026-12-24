# Which bound molecule defines the Astex pocket?

The main Astex Non-native panel uses `ligand001.pdb` whenever that file exists. In some complexes this file describes a small amino acid. A second numbered ligand can mark a different site. For example, the first file for `1OYT_2CN0` contains leucine and the second contains F25.

An inspection of the reference locations motivated a separate sensitivity analysis. The [selection code](../docking_benchmarks/sites.py) reads only the alternate receptor’s numbered ligand files when choosing the marker. It never reads a query reference or a docking score. We fixed the [16 substitutions](../datasets/original/astex-sites.csv) before running the alternative boxes.

## Rule

1. Consider every Astex Non-native case. Leave the 235 cases without a numbered ligand unchanged.
2. For each of the 877 occupied receptors, count heavy atoms in each `ligandNNN.pdb` file. Ignore `ligand_other.pdb` because it can combine several molecules.
3. Pick the largest heavy-atom count. Break ties by the lowest file number. Use the usual box centered on the midpoint of the coordinate extrema, with 8 Å added to each span and a minimum side of 20 Å.
4. Run all five configurations on every changed box, including changes that move the search farther from the experimental ligand. Each program still receives just the box, receptor and starting query. The receptor and query remain byte-identical to the primary files.

Open Babel includes the input directory in its `REMARK  Name` lines. The two converted receptor files for each case differ only in those paths. The [conversion records](../results/matched/conversion/) preserve each raw SHA-256 digest. The exporter also hashes the file with only the directory prefix before `inputs/<case>/protein.pdb` removed from those remarks. These second hashes match in all 16 pairs. Query PDBQT files match byte for byte.

Only 16 of 1,112 boxes change. The other 1,096 cases reuse their original measurements. Keep this analysis separate from the main table. The 16 repeats are the same cases and cannot increase the sample size.

## Reproduce

Start with the [installed tools](reproduce.md#install-the-cpu-tools) and both CCDC archives. Use the existing main Astex preparation, or run `bash benchmark.sh prepare astex` once. On the preparation host, run

```bash
bash benchmark.sh prepare astex-sites
```

This verifies all 877 numbered sites against the public occupancy list and recreates the 16 changes. Send the new `work/inputs/astex-sites` directory to the [CPU host](suite.md). Then run

```bash
WORKERS=32 bash benchmark.sh dock astex-sites
```

Transfer the runs and CPU bootstrap receipt back to the evaluator. It uses the same `work/astex-answers` as the primary run.

```bash
WORKERS=16 bash benchmark.sh score astex-sites
```

Inspect the two sets of calls for one case, or compare the full set of 80 repeats with the [published site analysis](../results/SITES.md).

```sh
python3 -m docking_benchmarks.case 1OYT_2CN0
python3 -m docking_benchmarks.case 1OYT_2CN0 --alternate-site
python3 -m docking_benchmarks.compare work/scores --panels astex-sites
```

Each of the 80 records must stay paired with its original case and configuration. Compare hit counts in both directions. A single repeat under each box cannot isolate small search fluctuations, and the result covers only the receptor groups with alternative markers.
