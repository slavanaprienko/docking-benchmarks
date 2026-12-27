# CPU and scoring environments

For [Headwaters](../docs/headwaters.md#build-the-packages), use `bash headwaters.sh install` on Linux x86-64. It reuses the preparation and scoring conda locks below. [Preparation wheels](headwaters-preparation.txt) include RDKit, Gemmi, SciPy and Biopython. The [catalog wheels](headwaters-catalog.txt) load Parquet metadata in a separate import path. The [alignment environment](headwaters-align-linux-64.txt) pins MMseqs2 and Foldseek. This workflow does not install a docking engine.

The [installer](../docking_benchmarks/cpu/bootstrap.sh) targets x86-64 Linux. The validation worker used Ubuntu 24.04.4. The [reproduction guide](../docs/reproduce.md) sets `PREFIX`, `RUN` and `SCORE`. The package lists below specify exact conda-forge artifacts and SHA-256 digests.

| Task | Environment | Main dependencies |
| --- | --- | --- |
| Prepare inputs and launch programs | [Preparation](preparation-linux-64.txt) | Python 3.12 plus the installer's pinned pip packages, including RDKit 2023.09.5, Meeko 0.6.1 and Gemmi 0.7.5 |
| Run smina and convert receptor files | [Comparators](comparators-linux-64.txt) | smina 2020.12.10 and Open Babel |
| Score predictions and reproduce two preparation steps | [Scoring](scoring-linux-64.txt) | Python 3.11, PoseBusters 0.4.4, RDKit 2024.09.1, NumPy 1.26.4, pandas 2.2.3 and PyMOL 3.0.0 |

## Reconstructing the exact starts

The [suite script](../benchmark.sh) picks the interpreter per step. Original Wierbowski starts reproduce under the Linux preparation build of RDKit 2023.09.5. The 177 initial starts in the added Wierbowski set reproduce under the Linux scoring build of RDKit 2024.09.1. The remaining case uses the [registered generated conformer](../datasets/corrections/README.md#one-wierbowski-query). The Tide expansion uses the later SDF writer to recover two aromatic ring assignments. These choices reproduce the files used by the docking programs.

The [stager](../docking_benchmarks/stage.py) checks the recomputed Astex apo box at eight decimal places before writing the registered center and side lengths. This removes platform-dependent rounding from the command line. Changes beyond the stated precision fail verification.

## Scoring only

For scoring alone, use an existing micromamba installation. Run the command from the repository root.

```sh
micromamba create -y -p "$PWD/build/evaluator" --file environments/scoring-linux-64.txt
build/evaluator/bin/python -c 'from docking_benchmarks.poses import make_evaluator; make_evaluator()'
```

The [single-host software record](../results/matched/software.json) includes the executable digests, version numbers and preparation packages for all ten panels and the alternate Astex boxes. The launcher scripts include the installation path, so compare the underlying GNINA asset hash across machines.

The [earlier binary records](binaries.json) identify the downloaded Vina and GNINA releases, QuickVina source, local QuickVina builds, smina binary and Open Babel executables for the added panels and the four input repairs. The installer checks the downloaded assets before running them and records its own build in `bootstrap.json`. QuickVina builds can differ across compilers. The GNINA executable requires its CUDA libraries to load, even though the CPU commands use `--no_gpu`.

Prefer the Ubuntu Open Babel 3.1.1 executable used for the added panels. The fallback conda-forge package labeled 3.1.1 reports 3.1.0 at runtime. All four repaired receptors produced identical PDBQT files with both binaries on the verification worker. The [dataset checks](../docs/prepare-original.md#check-a-prepared-copy) cover the upstream input files.

The scoring environment matters near a threshold. On the same two GNINA predictions for `7LE6_K2D`, Linux x86-64 and Apple arm64 agreed on the geometric hit at 1.979 Å. The internal energy check passed on arm64 and failed on Linux. The tables retain the Linux decisions. The scorer checks the package versions and a [digest of the PoseBusters configuration](../docking_benchmarks/poses.py) at startup.
