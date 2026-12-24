"""Recreate all 178 published Wierbowski generalization cross-docks."""

import argparse
from pathlib import Path
import tarfile

from rdkit import Chem

from .common import embed_query, heavy_points, marker_box, output_options, prepare_panel, source_hash


def match_pairs(pair_list, generalization_list, frozen):
    entries = pair_list.read_text().splitlines()
    if len(entries) != 7970:
        raise ValueError("The pinned pair list must contain 7,970 cross-docks")
    generalization = None
    if generalization_list is not None:
        lines = generalization_list.read_text().splitlines()
        generalization = {tuple(line.split()) for line in lines[1:] if line.strip()}
        if any(len(entry) != 2 for entry in generalization):
            raise ValueError("Unexpected generalization list format")
    selected, matched = {}, set()
    for index, line in enumerate(entries):
        receptor, ligand, marker = line.split()[:3]
        key = f"w{index:04d}"
        pocket = receptor.split("/")[1]
        files = [f"wierbowski_cd/{pocket}/{Path(name).name}" for name in (receptor, ligand, marker)]
        rec, query, site = (Path(path).name[:4].upper() for path in files)
        if rec == query or site != rec:
            raise ValueError(f"Invalid source cross-dock pair {key}")
        if generalization is not None and (receptor[:-8], query) in generalization:
            matched.add(key)
        if key in frozen:
            row = frozen[key]
            if (pocket, rec, query) != (row["group"], row["receptor"], row["query"]):
                raise ValueError(f"Frozen case metadata disagrees with pair line {index}")
            selected[key] = tuple(files)
    if set(selected) != set(frozen) or (generalization is not None and matched != set(frozen)):
        raise ValueError("The published generalization list does not match the complete frozen 178-case roster")
    return selected


def selected_members(archive, selected):
    names = {path for files in selected.values() for path in files}
    contents = {}
    with tarfile.open(archive, "r|gz") as stream:
        for member in stream:
            name = member.name.removeprefix("./")
            if name in names and member.isfile():
                if name in contents:
                    raise ValueError(f"Duplicate dataset member {name}")
                contents[name] = stream.extractfile(member).read()
    if set(contents) != names:
        raise ValueError(f"Archive lacks {len(names - set(contents))} frozen source files")
    return contents


def case_files(protein, truth, marker):
    molecule = Chem.MolFromMolBlock(truth.decode(), removeHs=True)
    donor = Chem.MolFromMolBlock(marker.decode(), sanitize=False, removeHs=False)
    if molecule is None or donor is None:
        raise ValueError("Unreadable aligned query or deposited site molecule")
    molecule.RemoveAllConformers()
    smiles = Chem.MolToSmiles(molecule, isomericSmiles=True)
    return {"protein.pdb": protein, "site.sdf": marker, "query.sdf": embed_query(smiles),
            "box.json": marker_box(heavy_points(donor))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True, help="crossdocked_ds_data.tar.gz")
    parser.add_argument("--pairs", type=Path, required=True, help="Pinned ds_cd_input_pairs.txt")
    parser.add_argument("--generalization-list", type=Path, help="Upstream cd_not_training.txt to independently verify membership")
    output_options(parser)
    args = parser.parse_args()
    fingerprints = {"crossdocked_ds_data.tar.gz": source_hash(args.archive, "crossdocked_ds_data.tar.gz"),
                    "ds_cd_input_pairs.txt": source_hash(args.pairs, "ds_cd_input_pairs.txt")}
    if args.generalization_list:
        fingerprints["cd_not_training.txt"] = source_hash(args.generalization_list, "cd_not_training.txt")

    def prepare(writer):
        selected = match_pairs(args.pairs, args.generalization_list, writer.frozen)
        members = selected_members(args.archive, selected)
        for key, paths in selected.items():
            protein, truth, marker = (members[path] for path in paths)
            try:
                files = case_files(protein, truth, marker)
            except (ValueError, RuntimeError, AttributeError) as error:
                writer.add(key, error=str(error))
            else:
                writer.add(key, files, truth)

    return prepare_panel("wierbowski", args, fingerprints, prepare)


if __name__ == "__main__":
    raise SystemExit(main())
