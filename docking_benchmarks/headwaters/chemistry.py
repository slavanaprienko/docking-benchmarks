"""Graph-only chemistry and a compact, independently checkable overlap index."""

from collections import defaultdict
from functools import lru_cache
from hashlib import sha256

from .common import require

# Integer comparisons keep boundary cases reproducible.
NUMERATOR, DENOMINATOR = 3, 5


def similar(left, right):
    """Tanimoto >= 0.60 for two nonempty integer bit vectors."""
    return (left & right).bit_count() * DENOMINATOR >= (left | right).bit_count() * NUMERATOR


def tani(left, right):
    return (left & right).bit_count() / (left | right).bit_count()


def graph(mol):
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize as standard

    require(mol is not None, "Missing ligand graph")
    m = Chem.RemoveHs(mol)
    m.RemoveAllConformers()
    Chem.RemoveStereochemistry(m)
    for atom in m.GetAtoms():
        atom.SetIsotope(0)
        atom.SetAtomMapNum(0)
    m = standard.Uncharger().uncharge(standard.FragmentParent(m))
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=False)


@lru_cache(maxsize=20000)
def fingerprint(parent):
    """Store hash keys and bits. No coordinates or SMILES from benchmark providers."""
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold

    def code(s):
        return sha256(s.encode()).hexdigest()[:32] if s else ""

    m = Chem.MolFromSmiles(parent)
    require(m is not None, "Could not standardize ligand")
    skeleton = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
    connectivity = Chem.MolToInchiKey(m).split("-")[0]
    require(len(connectivity) == 14, "Missing ligand connectivity identifier")
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    bits = sum(1 << v for v in fp.GetFingerprint(m).GetOnBits())
    require(bool(bits), "Empty fingerprint")
    return dict(
        parent=code(parent), connectivity=code(connectivity), scaffold=code(skeleton), fp=format(bits, "x")
    )


def features(mol):
    return fingerprint(graph(mol))


class Chemistry:
    """Keep one witness per graph, scaffold and fingerprint for direct comparisons."""

    def __init__(self):
        self.lookup = defaultdict(dict)
        self.bits = {}

    def add(self, name, feat):
        for key in ("parent", "connectivity", "scaffold"):
            if feat[key]:
                self.lookup[key].setdefault(feat[key], name)
        b = int(feat["fp"], 16)
        require(0 < b < 2**2048, "Invalid fingerprint")
        self.bits.setdefault(b, name)

    def conflicts(self, feat):
        hits = {}
        for key, table in self.lookup.items():
            if feat[key] and feat[key] in table:
                hits[key] = table[feat[key]]
        b = int(feat["fp"], 16)
        maximum = max(self.bits, key=lambda x: tani(x, b), default=None)
        if maximum is not None and similar(maximum, b):
            hits["analogue"] = self.bits[maximum]
        return hits
