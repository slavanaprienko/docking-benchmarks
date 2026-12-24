"""Write the frozen Tide expansion with its original RDKit SDF writer."""

import argparse
from hashlib import sha256
from pathlib import Path

from ..evaluate import frozen_rows
from ..fingerprints import digest, hashes, reference_hashes


def normalize(inputs, answers):
    """Check both the generated file and its reserialization before changing any file."""
    from rdkit import Chem, rdBase

    if rdBase.rdkitVersion != "2024.09.1":
        raise ValueError("Use the scoring interpreter with RDKit 2024.09.1")
    queries, refs = hashes("tide-added"), reference_hashes()
    changes = []
    for row in frozen_rows("tide-added"):
        key = row["target"]
        rel = f"inputs/{key}/query.sdf"
        for path, expected in ((inputs / rel, queries[rel]), (answers / key / "truth.sdf", refs[key])):
            if digest(path) == expected:
                continue
            if path.is_symlink():
                raise ValueError(f"Refusing to replace a symlink at {path}")
            original = path.read_bytes()
            molecule = Chem.MolFromMolBlock(original, removeHs=False)
            if molecule is None:
                raise ValueError(f"Cannot read generated file {path}")
            block = Chem.MolToMolBlock(molecule).encode()
            if sha256(block).hexdigest() != expected:
                raise ValueError(f"Rewritten file still differs from the registered SDF at {path}")
            # Only alternating single/double assignments in the bond block may differ.
            if not same_except_bonds(original, block, molecule.GetNumAtoms(), molecule.GetNumBonds()):
                raise ValueError(f"Unexpected difference outside bond orders at {path}")
            changes.append((path, block))
    for path, block in changes:
        path.write_bytes(block)
    return len(changes)


def same_except_bonds(original, block, atoms, bonds):
    first, last = 4 + atoms, 4 + atoms + bonds
    a, b = original.splitlines(), block.splitlines()
    if a[:first] != b[:first] or a[last:] != b[last:] or len(a) < last or len(b) < last:
        return False
    for left, right in zip(a[first:last], b[first:last], strict=True):
        if left != right:
            if (left[:6] != right[:6] or left[9:] != right[9:]
                    or {left[6:9], right[6:9]} != {b"  1", b"  2"}):
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--answers", type=Path, required=True)
    args = parser.parse_args()
    print(f"Restored the registered bond assignments in {normalize(args.inputs, args.answers)} files")


if __name__ == "__main__":
    main()
