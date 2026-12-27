# Develop a docking engine on Headwaters

A developer needs two files of molecular data. `training.zip` contains inputs and experimental targets. `validation.zip` contains inputs only. A separate judge scores validation predictions. A release custodian holds the test inputs until the engine, its weights and the invocation are frozen.

The [dataset card](../datasets/headwaters/README.md) explains which cases qualify. The [audit](../datasets/headwaters/AUDIT.md) gives the counts and overlap checks. The historical CPU results are a separate study.

## What each host receives

| Host | Files | Allowed use |
| --- | --- | --- |
| Development | Only the clean `development/` directory | Fit on training cases. Choose features, settings and checkpoints on validation. |
| Validation judge | `validation.zip`, `judge/validation-key.zip` and the benchmark code | Return validation scores and case diagnostics. |
| Release custodian | The benchmark checkout, `release/`, a persistent registry and a frozen candidate | Issue test inputs once per release and report aggregate scores. |
| Inference | A fixed engine and one inputs ZIP, plus `reader.py` and `worker.py` | Run each case independently. Return predictions to the judge. |

**The checkout is for the data host.** The public manifests identify the deposited structures. A developer with unrestricted access to the checkout, the answer keys, the source archives or a structure database could reconstruct targets. For a credible held-out run, use a clean account or an offline container with only the authorized files mounted. Directories under a shared account cannot enforce this boundary. Keep the release registry outside the developer's workspace and back it up.

## Start with the development kit

Run these examples inside a copy of `development/`. Python 3.11 or newer is sufficient to inspect the packages. Run `check-kit` on the data host before handing the directory over.

```sh
python3 -B reader.py training.zip
python3 -B reader.py validation.zip
python3 -B reader.py training.zip --out example --labels
```

The example directory contains `protein.pdb`, `query.sdf`, `box.json` and `truth.sdf`. The box is `[[cx, cy, cz], [sx, sy, sz]]` in ångströms. The second vector gives full side lengths. The training label is already in the supplied receptor's frame.

Never assume that SDF atom numbers agree across the query and label. The optional RDKit adapter handles hydrogen removal and atom reordering. It uses graph connectivity and stereochemistry for the correspondence. Symmetric atoms can have multiple equivalent assignments. For coordinate losses, minimize over chemically equivalent permutations or use a symmetry-invariant objective.

```python
from reader import PoseData
from targets import example

with PoseData("training.zip", kind="training") as data:
    case = next(i for i in data if data.rows[i]["task"] == "cross")
    x = example(data, case)
    print(x.case, x.task, x.group, x.weight)
    print(x.center, x.size)
    for atom, xyz in zip(x.heavy_indices, x.coordinates):
        print(atom, xyz)  # Zero-based atom index in query.sdf, then target x, y, z
```

Each training row has a task, protein group, source and optional weight. The weights sum to one. They divide mass equally between tasks, then groups, then query complexes, then receptor choices. Use them for a weighted loss or as sampling probabilities. If you train on cross-docks alone, normalize within that subset. Any decoy generation, calibration, atom-type statistics, feature normalization and parameter fitting must use training data only. Validation may guide choices between runs. Keep fitted weights, templates, cached poses and statistics from older projects out of a from-scratch run.

## Decide what to try

Use the five internal folds for routine experiments. Every training case appears on the check side once. Protein groups stay together. For each round the reader omits any fitting example whose query or receptor complex has a ligand chemistry conflict with the check side. See the [counts for each fold](../datasets/headwaters/AUDIT.md#cross-validation-inside-training).

```python
from reader import PoseData

with PoseData("training.zip", kind="training") as data:
    for number in range(1, 6):
        fit, check = data.fold("folds.csv", number)
        print(number, len(fit), len(check))
```

Reinitialize the model, calibration and preprocessing statistics for each fold. Fit on `fit` and measure on `check`. In the CSV, `purge` means skip the example for this round only. Once a design is ready, refit it on the full training set and use validation to compare final candidates. Never fold validation into the final fit.

## Run a candidate

Write a wrapper that takes four absolute paths in order. It reads the receptor PDB, query SDF and box JSON, then writes an SDF with its highest-ranked prediction first. The prediction must preserve the query graph and stereochemistry in the supplied frame. The wrapper may prepare the input protein and the query. It may use only those three input files for the case. Do not look up the receptor, transfer predictions between cases or build an index of the other boxes. A redocking control can otherwise disclose site information about a cross-dock.

```sh
# Run in a fresh inference directory with the reader, worker and validation inputs.
python3 -B worker.py --workers 4 --timeout 300 validation.zip trial \
    /absolute/path/to/dock-wrapper --seed 17
```

The [runner](../docking_benchmarks/headwaters/worker.py) launches a new process in a temporary directory for each case. It passes no answer, case ID, task or family as an argument. Configure the operating system or container separately to restrict network and filesystem access. `trial/calls.jsonl` records exit codes, time and output digests. Only successfully returned SDFs go to `trial/predictions/`. For validation a custom runner may instead write `<case-id>.sdf` directly. Keep extra files outside that directory.

## Score validation

Run all judge commands from the repository root on the data host. In this example `trial/predictions` has already been transferred. Use a new receipt and output directory for each run.

```sh
D=work/headwaters/development
J=work/headwaters/judge
bash headwaters.sh seal "$D/validation.zip" trial/predictions trial/seal.json
WORKERS=4 bash headwaters.sh score "$D/validation.zip" "$J/validation-key.zip" \
    trial/predictions trial/seal.json trial/scores
```

The seal covers the complete roster, including missing outputs. Scoring checks it again before the judge loads the answers. The first SDF record must have symmetry-aware heavy-atom RMSD **≤2 Å** to the fixed label and pass all [20 physical checks](../docking_benchmarks/protocol.py) on that same pose. There is no post hoc change of frame, pose substitution or shared relaxation. A missing, invalid or unevaluable prediction stays in the denominator as a miss. Unregistered files or changed submissions stop the run.

Read `result.json` and `validation.csv`. The primary measure is **cross-docking success averaged over protein groups**. Compute a hit rate within each group, then average those rates. Also report the case-weighted rate, successes, denominator, group count, valid hits within 1 Å and status counts. Report redocking separately. The intervals resample whole groups 10,000 times with seed 17. They describe sampling variability across groups. Repeated validation choices can still overfit.

`bash headwaters.sh status` prints two fingerprints. `suite` identifies the data, assignments and fold lists. `evaluator` identifies the scoring code, endpoint and environment lock. The release declaration, seal and results record both. The judge rejects comparisons between different scoring procedures.

Compare two validation runs using the same cases and bootstrap samples. Positive differences favor the second run.

```sh
bash headwaters.sh compare baseline/scores trial/scores
```

## Evaluate a frozen release

Check earlier PDB inventories on the custodian host before issuing inputs. Put one four-character PDB ID per line in one or more `.txt` files in a separate directory. Include both sides of any historical cross-dock.

```sh
bash headwaters.sh exposure /path/to/old-inventories
```

This command counts exact overlaps by split and stops if a test entry appears. It cannot detect unreported training data or related structures outside the supplied lists. Add `--verify` to reproduce the six archived inventory hashes and intersections from the original lists. The [public ledger](../datasets/headwaters/prior.json) omits unrelated entries from those lists.

Use this track for a fresh implementation. Choose the final configuration before requesting test inputs. The custodian should review the training log, code, data permissions and validation decision. Save an immutable archive with the exact executable or source, weights, configuration, wrapper, seed policy and a copy of the environment lock. Keep the exact bytes for verification.

```sh
R=work/headwaters/release
bash headwaters.sh plan environment.lock procedure.json \
    --name example-engine --version 1.0 --fit train \
    --invocation '/opt/model/dock-wrapper --seed 17' \
    --seed 17 --workers 4 --timeout 300 --attest
bash headwaters.sh issue "$R/test-inputs.zip" candidate.tar procedure.json \
    "$R/registry" issued
```

`--attest` records the from-scratch declaration in `procedure.json`. Use `--fit unfitted` for a method without fitted weights. The declaration binds the approved data manifests, the command, environment fingerprint and settings. It cannot prove what training code read. The registry binds both the name and version and the artifact digest to this suite. A changed archive under the same version or the same archive under a new version cannot obtain a second issue.

On the isolated inference host, use the supplied runner and execute the committed command once on `issued/inputs.zip`. Quote arguments containing spaces in `--invocation` as you would on a POSIX command line. The judge compares the resulting argument list exactly. Put any environment setup or shell logic in the frozen wrapper.

```sh
python3 -B worker.py --workers 4 --timeout 300 issued/inputs.zip final \
    /opt/model/dock-wrapper --seed 17
```

Return `final/predictions/`, `final/settings.json` and `final/calls.jsonl` together. The custodian checks the input archive, runner and reader digests, command, worker count, timeout and one logged outcome for every case. Each saved pose file must match its logged digest. Preserve `candidate.tar`, `procedure.json` and the logs. These checks detect inconsistent records. A trusted host still needs to run the approved artifact.

Back on the custodian host, seal before opening the key.

```sh
bash headwaters.sh seal issued/inputs.zip final/predictions final/seal.json \
    --release issued/release.json --artifact candidate.tar --procedure procedure.json
WORKERS=4 bash headwaters.sh score issued/inputs.zip "$R/test-key.zip" \
    final/predictions final/seal.json final/scores --registry "$R/registry"
```

The registry accepts just one sealed submission per issue. After an interrupted evaluation, use the same receipt and prediction bytes with a fresh output path. Report the aggregate `result.json` with the suite and artifact fingerprints. Keep per-case logs and diagnostics on the judge. A test that influences a redesign has become development data for that redesign. A later release on the same test is a repeat comparison. Establish a new blinded panel for a fresh generalization claim.

## Build the packages

Use x86-64 Linux. The [installer](../headwaters.sh) creates separate preparation, scoring and alignment environments under `build/headwaters-tools`. Use `HW_PREFIX` to choose another fresh directory. The ordinary offline audit needs none of these dependencies.

```sh
bash headwaters.sh check --replay
bash headwaters.sh install
```

Only the training build needs the three [historical additions](../datasets/added/README.md). On the data host, `bash headwaters.sh stage added` obtains those source archives under their respective terms and runs the historical preparation scripts with the Headwaters tools. You can skip staging if you supply a registered extension directory with `--added`. Validation and test builds use only the assigned PDB entries and chemical component definitions. No docking program is needed.

```sh
export WORKERS=8
bash headwaters.sh stage added
for role in train validation test
do
    bash headwaters.sh prepare "$role" "work/curation/$role" --raw work/pdb-cache
done
bash headwaters.sh handoff work/curation work/headwaters
bash headwaters.sh check-kit work/headwaters/development
bash headwaters.sh certify work/headwaters
```

Use `--offline` with a populated `--raw` cache to prevent network access. A changed deposition or component fails verification. Do not replace an old fingerprint to make a changed source pass. The judge can also check an individual package with `bash headwaters.sh verify FILE.zip`.

The curator's work directories contain raw structures and answers. Only transfer the folders listed at the top of this page. The [full rebuild](../datasets/headwaters/README.md#rebuild-the-study) also repeats candidate selection and structure comparison for anyone auditing the scientific procedure.
