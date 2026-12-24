"""Pinned PoseX local protein alignment and physical validity checks.

The alignment here is the previously parity-checked local implementation of
PoseX revision 3d563881f9744e480e26799bbd9ebf88be1ff435.
"""

import hashlib
import json
import math

import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D
from posebusters.modules.rmsd import check_rmsd


def digest(path):
    with path.open('rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def finite(x):
    try:
        return float(x) if math.isfinite(float(x)) else None
    except (ValueError,TypeError,OverflowError):
        return None


def write_sdf(mol, path):
    with Chem.SDWriter(str(path)) as output:
        output.write(mol)


def load_ref(arch,case,tmp):
    names=case['members']
    paths={}
    for k,v in names.items():
        if v is None: continue
        path=tmp/(k+('.sdf' if k=='ligands' else '.pdb'))
        path.write_bytes(arch.read(v))
        paths[k]=path
    paths.setdefault('reference_protein',paths['protein'])
    return paths


def align(cmd,files,tmp):
    scores=[]
    refs=Chem.SDMolSupplier(str(files['ligands']),sanitize=False,removeHs=True)
    ref_path=tmp/'ref.sdf'
    chosen=None
    best=math.inf
    for i,ref in enumerate(refs):
        write_sdf(ref,ref_path)
        cmd.reinitialize()
        cmd.set("retain_order",1)
        cmd.set("max_threads",1)
        for label,pdb,sdf in [('reference',files['reference_protein'],ref_path),('predicted',files['protein'],files['predicted'])]:
            cmd.load(str(pdb),label+'_protein')
            cmd.load(str(sdf),label+'_ligand')
            cmd.select(label+'_pocket',f"br. (%{label}_protein and name CA+C+N) w. 10.0 for (%{label}_ligand and not h.)")
        quality=cmd.align('predicted_pocket','reference_pocket')
        cmd.matrix_copy('predicted_protein','predicted_ligand')
        points=[]
        cmd.iterate_state(1,'predicted_ligand','pts.append((x,y,z))',space={'pts':points})
        pred=Chem.MolFromMolFile(str(files['predicted']))
        if pred is None or pred.GetNumAtoms()!=len(points):
            raise ValueError('Alignment atom count changed')
        conf=pred.GetConformer()
        before=np.asarray(conf.GetPositions(),float)
        after=np.asarray(points,float)
        delta=max(abs(float(np.max(np.abs(np.linalg.norm(x[:,None]-x,axis=-1)-np.linalg.norm(y[:,None]-y,axis=-1))))) for x,y in [(after,before)])
        if not np.isfinite(after).all() or delta>0.001:
            raise ValueError('Alignment changed internal ligand geometry')
        for j,point in enumerate(points):
            conf.SetAtomPosition(j,Point3D(*point))
        rmsd=finite(check_rmsd(pred,ref)['results']['rmsd'])
        scores.append(rmsd)
        if best==math.inf or rmsd is not None and rmsd<best:
            if rmsd is not None: best=rmsd
            cmd.save(str(tmp/'protein_aligned.pdb'),'predicted_protein')
            write_sdf(pred,tmp/'predicted_aligned.sdf')
            chosen={'reference_index':i,'alignment_stats':[finite(x) for x in quality],
                    'transform':[float(x) for x in cmd.get_object_matrix('predicted_protein')],
                    'max_distance_error':delta}
    if chosen is None:
        raise ValueError('No docking reference')
    return dict(**chosen,reference_rmsd=scores,alignment_rmsd=finite(best),
            aligned_protein_sha256=digest(tmp/'protein_aligned.pdb'),
            aligned_sdf_sha256=digest(tmp/'predicted_aligned.sdf'),
            aligned_sdf=(tmp/'predicted_aligned.sdf').read_text())
