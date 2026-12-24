"""Recreate the original 308 PoseBusters v2 redocking cases from the authors' ZIP."""

import argparse
import json
from pathlib import Path
import zipfile

from rdkit import Chem

from .common import heavy_points, output_options, prepare_panel, source_hash


def case_files(zip_archive, key):
    prefix = f"posebusters_benchmark_set/{key}/{key}_"
    truth = zip_archive.read(prefix + "ligand.sdf")
    query = zip_archive.read(prefix + "ligand_start_conf.sdf")
    protein = zip_archive.read(prefix + "protein.pdb")
    molecule = Chem.MolFromMolBlock(truth.decode(), sanitize=False, removeHs=False)
    if molecule is None:
        raise ValueError("Unreadable reference ligand")
    center = heavy_points(molecule).mean(0).tolist()
    return {"protein.pdb": protein, "query.sdf": query, "box.json": json.dumps([center, [24] * 3]).encode()}, truth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True, help="posebusters_paper_data.zip from Zenodo 8278563")
    output_options(parser)
    args = parser.parse_args()
    fingerprints = {"posebusters_paper_data.zip": source_hash(args.archive, "posebusters_paper_data.zip")}

    def prepare(writer):
        with zipfile.ZipFile(args.archive) as archive:
            for key in writer.frozen:
                try:
                    files, truth = case_files(archive, key)
                except (KeyError, ValueError, RuntimeError, AttributeError) as error:
                    writer.add(key, error=str(error))
                else:
                    writer.add(key, files, truth)

    return prepare_panel("posebusters", args, fingerprints, prepare)


if __name__ == "__main__":
    raise SystemExit(main())
