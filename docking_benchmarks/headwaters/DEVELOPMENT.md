# Headwaters development kit

Use `training.zip` to fit a new model. It contains pose labels and a protein group per case. The five internal cross-validation folds are in `folds.csv`. `validation.zip` contains only prediction inputs. Send your validation predictions to the judge for scoring. This kit contains no release-test cases.

## Read a case

Use Python 3.11 or newer. The reader uses the standard library. Work in a copy of the kit and write outputs outside the original directory.

```sh
python3 -B reader.py training.zip
python3 -B reader.py validation.zip
python3 -B reader.py training.zip --out ../example --labels
```

The query is the molecule to dock. The protein PDB is in the coordinate frame for the output. The box file holds two vectors in ångströms. The first gives the center and the second the full side lengths. A cross-dock uses the site of another ligand in a different receptor structure. A redock is a known-site control in the query ligand's own receptor. Keep the two tasks separate when measuring progress.

## Fit and compare ideas

```python
from reader import PoseData
from targets import example

with PoseData("training.zip", kind="training") as data:
    fit, check = data.fold("folds.csv", 1)
    row = data.rows[fit[0]]
    print(row["task"], row["group"], row["weight"])
    x = example(data, fit[0])  # Optional RDKit adapter
    print(x.heavy_indices, x.coordinates)
```

For rounds 1 through 5, reset the model, fit on `fit` and compare ideas on `check`. The reader leaves out `purge` rows to prevent close ligand analogues crossing the fold. Across the five rounds every case appears on the check side once. Train the final candidate on all training examples. Derive learned features, calibration, templates and decoys only from the allowed fitting examples for that run.

The optional adapter returns label coordinates matched by chemistry to the zero-based heavy atom indices in the query file. Atom numbering can differ between ligand files. Account for symmetry in any atomwise loss. Weights balance tasks, protein groups, queries and receptor choices in the complete training set. Recompute or normalize weights within a subset if needed.

## Produce validation predictions

Use a stateless wrapper. It receives the absolute paths to `protein.pdb`, `query.sdf`, `box.json` and the output SDF, in that order. Run each case separately. Do not query structure databases, transfer predictions between cases or use older fitted weights.

```sh
python3 -B worker.py --workers 4 --timeout 300 validation.zip ../trial \
    /absolute/path/to/wrapper --seed 17
```

Return `../trial/predictions`, `../trial/settings.json` and `../trial/calls.jsonl`. The judge scores the first pose only. A hit requires heavy-atom RMSD at most 2 Å with symmetry accounted for and all 20 PoseBusters checks on that pose. Missing predictions count as misses. Compare cross-docking success averaged over protein groups first. The judge reports case rates and redocking controls separately.

Choose the final candidate on validation. Keep the exact source, weights, wrapper, configuration, environment lock and training record for the release custodian.
