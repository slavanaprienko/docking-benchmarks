"""Load a ligand and its ideal coordinates from the PDB Chemical Component Dictionary."""

import gemmi
from rdkit import Chem


def rows(block, prefix, fields):
    for row in block.find(prefix, list(fields)):
        yield [gemmi.cif.as_string(value) for value in row]


def read_ccd(path):
    block = gemmi.cif.read_file(str(path)).sole_block()
    return read_ccd_block(block, path.name)


def read_ccd_block(block, source=None):
    """Read one ligand from either a single-component file or a CCD library."""
    builder = Chem.RWMol()
    by_name = {}
    coordinates = []
    atom_fields = (
        "atom_id", "type_symbol", "charge", "pdbx_model_Cartn_x_ideal",
        "pdbx_model_Cartn_y_ideal", "pdbx_model_Cartn_z_ideal",
    )
    for name, element, charge, *point in rows(block, "_chem_comp_atom.", atom_fields):
        if not all(point):
            raise ValueError(f"{source or block.name} lacks CCD ideal coordinates for atom {name}")
        if element.upper() == "D":
            atom = Chem.Atom(1)
            atom.SetIsotope(2)
        else:
            atom = Chem.Atom(element.capitalize())
        atom.SetFormalCharge(int(charge or 0))
        atom.SetProp("ccd_name", name)
        by_name[name] = builder.AddAtom(atom)
        coordinates.append(tuple(map(float, point)))
    orders = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
              "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}
    for a, b, order in rows(block, "_chem_comp_bond.", ("atom_id_1", "atom_id_2", "value_order")):
        builder.AddBond(by_name[a], by_name[b], orders[order])
    mol = builder.GetMol()
    Chem.SanitizeMol(mol)
    mol = place(mol, coordinates)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol, by_name


def place(mol, coordinates):
    placed = Chem.Mol(mol)
    placed.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for index, point in enumerate(coordinates):
        conf.SetAtomPosition(index, tuple(point))
    placed.AddConformer(conf)
    return placed
