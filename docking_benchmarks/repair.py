"""Build four corrected cross-docks into a separate, inference-only folder."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from docking_benchmarks.cpu.wierbowski import extract_files
from docking_benchmarks.run import digest, read_roster

DATA = Path(__file__).resolve().parents[1] / "datasets"
ASTEX = {"1OF1_1E2I": 3578, "1OF1_1E2K": 3636, "1OF1_1P7C": 3548}
WIERBOWSKI = "w1975"


def carbonyl_carbon(pdb, serial):
    """Change only the element field of one verified backbone carbon."""
    lines = pdb.splitlines(keepends=True)
    matches = [i for i, s in enumerate(lines) if s.startswith(b"ATOM  ") and int(s[6:11]) == serial]
    if len(matches) != 1:
        raise ValueError("Expected a single registered atom")
    i, = matches
    row = lines[i]
    if row[12:20] != b" C   ARG" or row[76:78] != b"DU":
        raise ValueError("Unexpected residue, atom name or element")
    lines[i] = row[:76] + b" C" + row[78:]
    return b"".join(lines)


def embed_heavy(smiles):
    """Embed an isomeric graph without passing source coordinates to RDKit."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    ligand = Chem.MolFromSmiles(smiles)
    opts = AllChem.ETKDGv3()
    opts.randomSeed, opts.numThreads, opts.maxIterations = 17, 1, 250
    if AllChem.EmbedMolecule(ligand, opts) != 0:
        raise ValueError("Heavy-atom embedding failed")
    block = Chem.MolToMolBlock(ligand)
    saved = Chem.MolFromMolBlock(block)
    if saved is None:
        raise ValueError("Cannot read back the embedded structure")
    Chem.AssignStereochemistryFrom3D(saved, replaceExistingTags=True)
    if Chem.MolToSmiles(saved, isomericSmiles=True) != smiles:
        raise ValueError("New coordinates do not preserve the original isomeric graph")
    return block


def registered_start(smiles):
    """Restore a synthetic, seeded ETKDGv3 start independently of the build's floating point behavior."""
    from rdkit import Chem
    from .fingerprints import hashes

    pin = json.loads((DATA / "corrections/w1975-start.json").read_text())
    if (pin["case"], pin["method"], pin["seed"], pin["isomeric_smiles_sha256"]) != (
            WIERBOWSKI, "ETKDGv3", 17, sha256(smiles.encode()).hexdigest()):
        raise ValueError("Unexpected source graph for the generated starting coordinates")
    ligand = Chem.MolFromSmiles(smiles)
    points = pin["generated_xyz_angstrom"]
    if ligand is None or len(points) != ligand.GetNumAtoms():
        raise ValueError("Starting conformer does not match the registered atom count")
    conf = Chem.Conformer(len(points))
    for index, point in enumerate(points):
        conf.SetAtomPosition(index, point)
    ligand.AddConformer(conf)
    block = Chem.MolToMolBlock(ligand)
    if sha256(block.encode()).hexdigest() != hashes("repairs")[f"inputs/{WIERBOWSKI}/query.sdf"]:
        raise ValueError("Restored SDF does not match the registered start")
    restored = Chem.MolFromMolBlock(block)
    Chem.AssignStereochemistryFrom3D(restored, replaceExistingTags=True)
    if Chem.MolToSmiles(restored, isomericSmiles=True) != smiles:
        raise ValueError("Restored start changed stereochemistry")
    return block


def repair_wierbowski(archive, dest, answer):
    from rdkit import Chem
    from docking_benchmarks.site import site_box

    row, = (r for r in read_roster(DATA / "added/wierbowski/roster.csv") if r["target"] == WIERBOWSKI)
    with TemporaryDirectory() as tmp:
        source = Path(tmp)
        extract_files(archive, [row], source)
        truth = source / row["query_file"]
        reference = Chem.SDMolSupplier(str(truth))[0]
        reference.RemoveAllConformers()
        smiles = Chem.MolToSmiles(reference, isomericSmiles=True)
        (dest / "query.sdf").write_text(registered_start(smiles))
        shutil.copyfile(source / row["protein_file"], dest / "protein.pdb")
        shutil.copyfile(source / row["site_file"], dest / "site.sdf")
        (dest / "box.json").write_text(json.dumps(site_box(dest / "site.sdf")))
        shutil.copyfile(truth, answer / "truth.sdf")


def prepare(astex, answers, archive, output):
    if (astex is None) != (answers is None) or (astex is None and archive is None):
        raise ValueError("Supply both Astex directories, the Wierbowski archive, or all three")
    cases = (list(ASTEX) if astex is not None else []) + ([WIERBOWSKI] if archive is not None else [])
    if output.exists():
        raise ValueError("Use a new directory to preserve the original panel")
    with (DATA / "original/frozen-inputs.csv").open() as stream:
        frozen = {r["target"]: r for r in csv.DictReader(stream) if r["panel"] == "astex"}
    inference = output / "inference"
    for case in cases:
        dest = inference / "inputs" / case
        truth = output / "answers" / case
        dest.mkdir(parents=True)
        truth.mkdir(parents=True)
        if case == WIERBOWSKI:
            repair_wierbowski(archive, dest, truth)
            continue
        source = astex / "inputs" / case
        pdb = source / "protein.pdb"
        if digest(pdb) != frozen[case]["protein.pdb_sha256"]:
            raise ValueError(f"Receptor is not the frozen input for {case}")
        (dest / "protein.pdb").write_bytes(carbonyl_carbon(pdb.read_bytes(), ASTEX[case]))
        for file in ("query.sdf", "box.json", "site.sdf"):
            shutil.copyfile(source / file, dest / file)
        shutil.copyfile(answers / case / "truth.sdf", truth / "truth.sdf")
    with (inference / "roster.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("target", "status"))
        writer.writerows((key, "included") for key in cases)
    fingerprints = {str(p.relative_to(inference)): digest(p) for p in sorted(inference.rglob("*")) if p.is_file()}
    (output / "input-manifest.json").write_text(json.dumps(fingerprints, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--astex", type=Path)
    parser.add_argument("--astex-answers", type=Path)
    parser.add_argument("--archive", type=Path, help="Original crossdocked_ds_data.tar.gz")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    prepare(args.astex, args.astex_answers, args.archive, args.output)
