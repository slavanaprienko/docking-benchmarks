"""Render human-readable counts from the released rosters and independent audit."""

from collections import Counter
import json

from .common import ADDED

NAMES = {"train": "Training", "validation": "Validation", "test": "Release test"}
HISTORY = {"posex-added": "PoseX-CD", "wierbowski-added": "Wierbowski", "tide-added": "Tide"}


def render(root, report, ledger):
    def load(name):
        return json.loads((root / (name + ".json")).read_bytes())

    amounts = load("sizes")
    sizes = amounts["roles"]
    out = [
        "# Headwaters 1 in numbers",
        "",
        "The [case lists](README.md#files) count receptor–query pairs. A single query complex can "
        "supply several cross-docks and one redocking control. The group count measures protein "
        "diversity more directly than the number of pairs.",
        "",
        "| Split | Cross-docks | Groups | Redocks | Groups | Total | Unique PDB entries |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for role, name in NAMES.items():
        cross, redock, all_ = (sizes[role][k] for k in ("cross", "redock", "all"))
        out.append(
            f"| [{name}]({role}.csv) | {cross['cases']:,} | {cross['groups']:,} | {redock['cases']:,} "
            f"| {redock['groups']:,} | {all_['cases']:,} | {all_['structures']:,} |"
        )
    out.extend(
        [
            "",
            "## How concentrated is each split?",
            "",
            "| Split | UniProt accessions | Ligand parents | Nonempty scaffolds | Cross-dock queries "
            "| Cross-docks from the largest group |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for role, name in NAMES.items():
        counts = report["roles"][role]
        cross = sizes[role]["cross"]
        largest = cross["largest_group"]
        out.append(
            f"| {name} | {counts['accessions']:,} | {counts['parent']:,} | {counts['scaffold']:,} "
            f"| {cross['queries']:,} | {largest:,}/{cross['cases']:,} ({largest / cross['cases']:.1%}) |"
        )
    out.extend(
        [
            "",
            "Count each protein group equally for the primary cross-docking comparison. "
            "Also report the ordinary case rate and both family-bootstrap intervals. "
            "Keep the redocking control separate. [Scoring procedure](../../docs/headwaters.md#score-validation)",
            "",
            "## Repeated files",
            "",
            "These counts use exact SHA-256 digests of the packaged bytes. No input or label "
            "recurs in a different split. No label appears as an input. Within a split each "
            "combination of receptor and starting conformer occurs once.",
            "",
            "| Split | Receptors | Starting conformers | Boxes | Distinct pose labels |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for role, name in NAMES.items():
        files = report["roles"][role]["distinct_files"]
        out.append(
            f"| {name} | {files['protein.pdb']:,} | {files['query.sdf']:,} | "
            f"{files['box.json']:,} | {files['truth.sdf']:,} |"
        )
    repeated = sizes["train"]["all"]["cases"] - report["roles"]["train"]["distinct_files"]["truth.sdf"]
    out.extend(
        [
            "",
            f"Training has {repeated} more cases than distinct pose labels. A transferred pose can "
            "have the same coordinates in two receptor files. Count these as separate docking tasks "
            "within a single protein group.",
            "",
            "## Cross-validation inside training",
            "",
            "For each column in [folds.csv](folds.csv), fit on the training rows marked `fit` and "
            "evaluate on `check`. Exclude `purge` in that fold. Every row appears in `check` exactly once.",
            "",
            "| Fold | Fit | Check | Purged | Check groups | Maximum Tanimoto between fit and check |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for fold, part in report["inner"].items():
        out.append(
            f"| {fold} | {part['fit']:,} | {part['check']:,} | {part['purge']:,} | {part['groups']:,} "
            f"| {part['max_tanimoto']:.4f} |"
        )
    out.extend(
        [
            "",
            "## Historical additions",
            "",
            "Each of the [3,612 earlier cases](legacy.csv) has a recorded disposition. "
            "The 2,094 original cases and 840 companion cases remain historical comparisons. "
            "Only the additions below could qualify for training.",
            "",
            "| Source | Considered | Passed first screen | Prepared | Physically valid | Training | Quarantined |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for panel in ADDED:
        data = [r for r in ledger if r["panel"] == panel]
        n = len(data)
        c = Counter(r["reason"] for r in data)
        passed = n - c["screen"]
        prepared = passed - c["structure"]
        valid = prepared - c["physical"]
        accepted = sum(r["use"] == "train" for r in data)
        out.append(
            f"| {HISTORY[panel]} | {n} | {passed} | {prepared} | {valid} | {accepted} | {n - accepted} |"
        )
    out.extend(
        [
            "",
            "The combined and expanded historical panels contain training cases. "
            "Keep them out of new release comparisons.",
            "",
            "## Quality control",
            "",
        ]
    )
    n = load("inventory")["counts"]
    source = load("sources")
    sequence, pocket = load("sequences"), load("pockets")
    out.extend(
        [
            f"Of {sum(n['entries'].values()):,} entries in the source index, "
            f"{n['entries_with_ligands']['one_per_entry']:,} qualified for the initial screen. "
            f"We retrieved {source['structures']:,} structures and {source['components']:,} "
            f"chemical component definitions. The alignment checks covered {sequence['unique']:,} "
            f"unique protein sequences and {pocket['chains']:,} chains near a binding site.",
            "",
            "| Reference poses | Tested | Passed | Failed |",
            "| --- | ---: | ---: | ---: |",
        ]
    )
    for k, label in [
        ("native", "Native crystals"),
        ("projected", "Transferred to another receptor"),
        ("added", "Historical additions"),
    ]:
        c = report["physical"][k]
        out.append(f"| {label} | {c['checked']:,} | {c['passed']:,} | {c['checked'] - c['passed']:,} |")
    out.extend(
        [
            "",
            "These checks apply to the reference labels before assigning roles. "
            "They measure whether an example qualifies for the study. They do not measure a docking engine.",
            "",
            "## Crystal and transfer quality",
            "",
            "The first table shows medians over distinct PDB entries, counting a structure once "
            "however many pairs it supplies. RSCC measures agreement with the electron density. "
            "Both tables exclude historical additions, which use different preparation rules.",
            "",
            "| Split | PDB entries | Resolution (Å) | R-free | Ligand RSCC | Pocket RSCC | Heavy atoms | Rotatable bonds |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for role, name in NAMES.items():
        stats = report["roles"][role]["characteristics"]
        m = stats["median_crystal"]
        out.append(
            f"| {name} | {stats['depositions']:,} | {m['resolution']:.2f} | {m['rfree']:.3f} | "
            f"{m['rscc']:.3f} | {m['pocket_rscc']:.3f} | {m['heavy']:g} | {m['rotors']:g} |"
        )
    out.extend(
        [
            "",
            "For each cross-dock we compare the query ligand with the different ligand that defined "
            "its search box. Close analogues may occur within a pair. The separation rule below "
            "applies across splits. The site RMSD measures the protein backbone fit used to transfer "
            "the pose. It is independent of any docking prediction.",
            "",
            "| Split | Cross-docks | Median site RMSD (Å) | Median Tanimoto | Pairs with Tanimoto ≥0.60 |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for role, name in NAMES.items():
        stats = report["roles"][role]["characteristics"]
        out.append(
            f"| {name} | {stats['pairs']:,} | {stats['median_site_rmsd']:.3f} | "
            f"{stats['median_similarity']:.3f} | {stats['similar_pairs']:,} "
            f"({stats['similar_pairs'] / stats['pairs']:.1%}) |"
        )
    out.extend(
        [
            "",
            "## Cross-split overlap",
            "",
            "The historical benchmark combines originals and companions. Validation and test also "
            "exclude matches to all 678 additions. Each similarity maximum comes from an exhaustive "
            "comparison of distinct Morgan fingerprints. The exclusion threshold is 0.60.",
            "",
            "| Comparison | Shared PDBs | Shared accessions | Sequence links | Pocket links | "
            "Shared scaffolds | Fingerprint pairs | Maximum Tanimoto | Shared Pfam IDs |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for k, data in report["comparisons"].items():
        a, b = k.split("_vs_")
        label = f"{NAMES[a]} vs. {NAMES.get(b, b).lower()}"
        shared = data["shared"]
        out.append(
            f"| {label} | {shared['pdb']} | {shared['accessions']} | {shared['sequence']} "
            f"| {shared['pocket']} | {shared['scaffold']} | {data['fingerprint_pairs']:,} "
            f"| {data['max_tanimoto']:.4f} | {shared['pfam']} |"
        )
    out.extend(
        [
            "",
            "Pfam IDs group the three new splits. A shared domain with an older benchmark "
            "is reported separately. Every comparison also checks the 30% and 50% sequence clusters, "
            "ligand parents and connectivity. [All counts and mapping gaps](audit.json).",
            "",
            "The counts cover mapped annotations. The original and companion panels contain "
            f"{report['unmapped']['benchmark']['accessions']} entries without a mapped accession and "
            f"{report['unmapped']['benchmark']['c30']} without 30% cluster assignments. "
            "The omitted sequences correspond to retired identifiers. We also screen their "
            "registered replacements or aliases.",
            "",
            "## Earlier exposure",
            "",
            "The [prior inventories](prior.json) cover both the PDB candidate list and all historical "
            "benchmark structures. A roster or cache entry signals possible exposure. "
            "It does not establish that a model used it.",
            "",
            "| Inventory | Unique entries | In PDB candidate pool | In historical panels |",
            "| --- | ---: | ---: | ---: |",
        ]
    )
    for k, r in sorted(load("prior")["sources"].items()):
        out.append(
            f"| {k.replace('_', ' ')} | {r['entries']:,} | {len(r['intersection']):,} "
            f"| {len(r['historical']):,} |"
        )
    out.extend(
        [
            "",
            f"The union includes {report['roles']['train']['previously_listed_pdb']:,} training and "
            f"{report['roles']['validation']['previously_listed_pdb']:,} validation structures. The "
            f"release test shares **{report['roles']['test']['previously_listed_pdb']}** PDB entries "
            "with these inventories. Other sources may exist.",
            "",
            "Run `bash headwaters.sh check --replay` to regenerate the split decisions, case lists and this report.",
            "",
            f"Suite identifier `{report['suite']}`",
            "",
        ]
    )
    return "\n".join(out)
