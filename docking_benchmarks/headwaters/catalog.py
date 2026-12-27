"""Reduce the pinned PLINDER tables to an engine-independent crystallographic inventory."""

import argparse
from collections import Counter, defaultdict
import gzip
from pathlib import Path
import re
import shutil
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

from .common import digest, endpoints, panels, require, write_json, write_rows

PLINDER = "https://cameo3d.org/plinder/PLINDER-2026-09/index/"
CLUSTERS = "https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-"
SIFTS = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/"
SOURCES = {
    "entry_metadata.parquet": (
        PLINDER + "entry_metadata.parquet",
        "fff64d7193d8bb290434a0f4654a8be30b58212ceb17e34a3d2030cc41c226e1",
    ),
    "system_validation.parquet": (
        PLINDER + "system_validation.parquet",
        "328dde820c21372a5b76587b1bc5fa18a24889eb8d18eed3426e709f296a53bd",
    ),
    "annotation_table.parquet": (
        PLINDER + "annotation_table.parquet",
        "4ec9dab08badd387df032d5f83ecb55c7e33b59bf49f513a2e409c497eb752d6",
    ),
    "pdb_chain_uniprot.tsv.gz": (
        SIFTS + "pdb_chain_uniprot.tsv.gz",
        "9ff6545492ec459626bce68384f1dc8859df3be1de6def7e7f0929e38e952b2e",
    ),
    "pdb_chain_pfam.tsv.gz": (
        SIFTS + "pdb_chain_pfam.tsv.gz",
        "d09bed6d2eb3bf99cc163c87eadbec8b419cac2c19bb418dbfb00a8e88fe02e1",
    ),
    "clusters-30.txt": (
        CLUSTERS + "30.txt",
        "aaf136c5ddc2b5eb268a065cfac32550006b0733b7dade381b8444311061765b",
    ),
    "clusters-50.txt": (
        CLUSTERS + "50.txt",
        "7cd349318b123e931c8aec7f469da9b065df8c7a96d3fc3bada125e08562e5d3",
    ),
}
# Fixed source-organism scope. A host used for protein expression is not a source.
EUKARYOTES = {
    9606,
    10090,
    10116,
    9913,
    9823,
    9986,
    9615,
    7955,
    8364,
    9031,
    9796,
    559292,
    3702,
    7227,
    6239,
    4932,
    8355,
    9940,
    10029,
    9685,
    4577,
    4896,
    39947,
    3847,
    284812,
    44689,
    4081,
    4097,
    4513,
    9544,
    3562,
    4113,
    9838,
    307796,
    4530,
    285006,
    112509,
    28985,
    5911,
    284590,
    3879,
    3649,
    4565,
    9755,
    4621,
    3055,
    6100,
}
# Nonpathogenic laboratory strains and model enzymes from thermophiles.
MODEL_ORGANISMS = {
    83333,
    511145,
    224308,
    300852,
    2336,
    1422,
    274,
    70601,
    243274,
    2261,
    63363,
    2190,
    2234,
    224324,
    53953,
    262724,
    243232,
    186497,
    69014,
    224325,
    235909,
    1358,
    271,
    1590,
    272623,
    2285,
    29292,
    420246,
    416870,
    272844,
    1462,
    220668,
    311400,
    330779,
}
TAXA = EUKARYOTES | MODEL_ORGANISMS
EXCLUDE = re.compile(
    r"toxin|toxic|poison|venom|viral|virus|bacteri|fungal|pathogen|antibiotic|"
    r"bioactivat|hazard|bioweapon|infection|prion|biodefen|neurotoxi|organophosph|"
    r"nerve agent|lethal|exotoxin",
    re.I,
)


def snapshot(root, fetch):
    root.mkdir(parents=True, exist_ok=True)
    for name, (url, expected) in SOURCES.items():
        path = root / name
        if not path.exists() and fetch:
            with NamedTemporaryFile(dir=root, delete=False) as out:
                temp = Path(out.name)
                try:
                    with urlopen(url, timeout=120) as stream:
                        shutil.copyfileobj(stream, out)
                    out.flush()
                    require(digest(temp) == expected, f"Source changed at {url}. Use the frozen extract.")
                    temp.replace(path)
                finally:
                    temp.unlink(missing_ok=True)
        require(path.is_file() and digest(path) == expected, f"Missing or changed snapshot {path}")


def proteins(root, pdbs):
    """Retain all mapped polymer entities of both endpoints, not a convenient first chain."""
    maps = {p: {"pdb": p, "accessions": set(), "pfam": set(), "c30": set(), "c50": set()} for p in pdbs}
    for level in (30, 50):
        with (root / f"clusters-{level}.txt").open() as f:
            for n, line in enumerate(f, 1):
                for entity in line.split():
                    if entity[:4] in maps and entity[4:5] == "_":
                        maps[entity[:4]][f"c{level}"].add(n)
    for source, field, column in [("uniprot", "accessions", 2), ("pfam", "pfam", 3)]:
        with gzip.open(root / f"pdb_chain_{source}.tsv.gz", "rt") as f:
            for line in f:
                rec = line[:4].upper()
                if rec in maps:
                    maps[rec][field].add(line.split("\t")[column].strip().split("-")[0])
    for p, values in maps.items():
        for k in ("accessions", "pfam", "c30", "c50"):
            values[k] = sorted(values[k])
    return maps


def parquet(root, name, columns, keep=None, selector=None):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    source = pq.ParquetFile(root / f"{name}.parquet")
    allowed = pa.array(sorted(keep)) if keep is not None else None
    for batch in source.iter_batches(batch_size=16384, columns=columns, use_threads=False):
        require(set(columns) == set(batch.schema.names), f"Missing columns in {name}")
        if allowed is not None:
            batch = batch.filter(pc.is_in(batch.column(selector), value_set=allowed))
        yield from batch.to_pylist()


def entries(root, counts):
    cols = (
        "pdb_id source_taxonomy_ids release_date determination_method keywords resolution "
        "validation_rfree pass_validation_criteria"
    ).split()
    out = {}
    for row in parquet(root, "entry_metadata", ["entry_" + k for k in cols]):
        r = {k: row["entry_" + k] for k in cols}
        tax = set(r["source_taxonomy_ids"] or [])
        if (
            len(tax) != 1
            or not tax <= TAXA
            or EXCLUDE.search(r["keywords"] or "")
            or (
                tax <= MODEL_ORGANISMS
                and re.search(
                    "resistance|drug target|virulence|antimicrobial|antiviral|immune|invasion|defense",
                    r["keywords"] or "",
                    re.I,
                )
            )
        ):
            counts["scope"] += 1
        elif r["determination_method"] != "X-RAY DIFFRACTION":
            counts["method"] += 1
        elif not (0 < (r["resolution"] or 0) <= 2.8 and 0.01 < (r["validation_rfree"] or 0) <= 0.32):
            counts["resolution_or_rfree"] += 1
        else:
            out[r["pdb_id"]] = dict(
                pdb=r["pdb_id"].upper(),
                taxon=next(iter(tax)),
                released=r["release_date"][:10],
                resolution=r["resolution"],
                rfree=r["validation_rfree"],
                entry_pass=r["pass_validation_criteria"],
            )
            counts["eligible"] += 1
    return out


def annotations(root, allowed, counts):
    skip = "ion cofactor artifact invalid covalent oligopeptide oligonucleotide oligosaccharide".split()
    cols = (
        "entry_pdb_id system_id system_type system_protein_chains_asym_id system_num_ligand_chains "
        "system_proper_num_ligand_chains system_num_covalent_ligands system_pass_validation_criteria "
        "ligand_ccd_code ligand_asym_id ligand_is_proper ligand__is_multi_residue "
        "ligand_num_heavy_atoms ligand_num_unresolved_heavy_atoms ligand_num_rot_bonds "
        "ligand_num_pocket_residues ligand_num_interacting_residues ligand_num_atoms_with_crystal_contacts "
        "ligand_resolved_stereo_matches_template ligand_molecular_weight ligand_smiles"
    ).split()
    cols += ["ligand_is_" + k for k in skip]
    for r in parquet(root, "annotation_table", cols, allowed, "entry_pdb_id"):
        a = {k[7:]: v for k, v in r.items() if k.startswith("ligand_")}
        if (
            r["system_type"] != "holo"
            or not a["is_proper"]
            or any(a["is_" + k] for k in skip)
            or a["_is_multi_residue"]
            or r["system_num_covalent_ligands"]
            or r["system_proper_num_ligand_chains"] != 1
        ):
            counts["system_or_ligand_type"] += 1
        elif not (
            8 <= (a["num_heavy_atoms"] or 0) <= 65
            and 105 < (a["molecular_weight"] or 0) <= 900
            and a["num_unresolved_heavy_atoms"] == 0
            and a["resolved_stereo_matches_template"]
            and re.fullmatch("[A-Z0-9]{1,5}", a["ccd_code"] or "")
            and a["smiles"]
        ):
            counts["chemistry"] += 1
        elif not (
            (a["num_pocket_residues"] or 0) >= 5
            and (a["num_interacting_residues"] or 0) >= 2
            and a["num_atoms_with_crystal_contacts"] is not None
            and a["num_atoms_with_crystal_contacts"] < 0.25 * a["num_heavy_atoms"]
        ):
            counts["contacts"] += 1
        else:
            counts["eligible"] += 1
            yield dict(
                **allowed[r["entry_pdb_id"]],
                system=r["system_id"],
                chains=r["system_protein_chains_asym_id"],
                ccd=a["ccd_code"],
                asym=a["asym_id"],
                heavy=a["num_heavy_atoms"],
                rotors=a["num_rot_bonds"],
                smiles=a["smiles"],
                contacts=a["num_interacting_residues"],
                pocket=a["num_pocket_residues"],
                crystal=a["num_atoms_with_crystal_contacts"],
                system_pass=r["system_pass_validation_criteria"],
            )


def density(root, candidates):
    ligand = "average_rsr average_rscc average_occupancy max_alt_count percent_outliers_chirality".split()
    cols = {"system_ligand_validation_" + k: k.removeprefix("average_") for k in ligand}
    cols["system_pocket_validation_average_rscc"] = "pocket_rscc"
    keys = {r["system"] for r in candidates}
    out = {}
    for r in parquet(root, "system_validation", ["system_id", *cols], keys, "system_id"):
        require(r["system_id"] not in out, "Ambiguous validation record")
        out[r["system_id"]] = {k: r[c] for c, k in cols.items()}
    return out


def quality(r):
    if r is None or any(v is None for v in r.values()):
        return "missing_metrics"
    if not (0.80 <= r["rscc"] <= 1 and 0.80 <= r["pocket_rscc"] <= 1 and 0 <= r["rsr"] <= 0.35):
        return "density"
    if not (0.90 <= r["occupancy"] <= 1.001 and r["max_alt_count"] == 1):
        return "occupancy_or_altloc"
    if r["percent_outliers_chirality"] != 0:
        return "chirality"
    return "eligible"


def build(root, out):
    stats = defaultdict(Counter)
    eligible = entries(root, stats["entries"])
    rows = list(annotations(root, eligible, stats["annotations"]))
    metrics = density(root, rows)
    products = defaultdict(list)
    for r in rows:
        m = metrics.get(r["system"])
        reason = quality(m)
        stats["density"][reason] += 1
        if reason == "eligible":
            r.update(m)
            products[r["pdb"]].append(r)
    ids = set(products).union(*(endpoints(r) for r in panels()))
    maps = proteins(root, ids)
    chosen = []
    for code, options in sorted(products.items()):
        meta = maps[code]
        if len(meta["accessions"]) != 1 or not meta["c30"] or not meta["c50"]:
            stats["entries_with_ligands"]["unmapped_or_multiple_accessions"] += 1
            continue
        options.sort(
            key=lambda r: (
                not r["system_pass"],
                -r["rscc"],
                -r["pocket_rscc"],
                r["rsr"],
                -r["contacts"],
                r["system"],
            )
        )
        chosen.append(dict(options[0], accession=meta["accessions"][0]))
        stats["entries_with_ligands"]["one_per_entry"] += 1
        stats["entries_with_ligands"]["other_copies_or_ligands"] += len(options) - 1
    write_rows(out / "inventory.jsonl.gz", chosen)
    write_rows(out / "proteins.jsonl.gz", [maps[k] for k in sorted(maps)])
    write_json(out / "inventory.json", dict(counts=stats, sources=SOURCES))
    print(dict(stats))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    snapshot(args.raw, args.fetch)
    build(args.raw, args.output)
