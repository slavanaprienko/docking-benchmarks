"""Offline checks and tables for the dataset diagnostics."""

from collections import Counter
import csv

from . import COLUMNS, PANELS
from ..case import boxes
from ..companions import PANELS as COMPANIONS, roster
from ..cpu.audit import require
from ..leaderboard.model import bit, number

SOURCE = "datasets/quality.csv"
TITLES = {"astex": "Astex Non-native", "astex-reverse": "Astex reverse",
          "posex": "PoseX-CD original", "posex-added": "PoseX-CD added",
          "posebusters": "PoseBusters v2", "redocking": "PoseX-SD redocking",
          "tide": "Tide original", "tide-added": "Tide added",
          "wierbowski": "Wierbowski original", "wierbowski-added": "Wierbowski added"}


def tally(row, counts):
    refs, placed = int(row["references"]), int(row["placed"])
    graph, distances, same = [bit(row[name]) for name in ("connectivity", "same_distances", "same_coordinates")]
    gap = number(row["centroid_gap_angstrom"])
    require(refs > 0 and 0 <= placed <= refs and same <= distances <= graph,
            f"Inconsistent start check at {row['case']}")
    require((placed == refs) == (gap is not None), f"Incorrect placement count at {row['case']}")
    counts.update(cases=1, multiple=int(refs > 1), mismatch=int(not graph),
                  distances=int(distances), same=int(same), incomplete=int(gap is None),
                  outside=int(gap is not None and gap > 0), distant=int(gap is not None and gap > 2))
    return not graph or same or distances or gap is None or gap > 2


def check(root):
    expected = {key: p for key, (p, _) in boxes(root).items()}
    for panel in COMPANIONS:
        for item in roster(panel, root / "datasets/companions"):
            key = item["target"]
            require(key not in expected, f"Repeated case {key}")
            expected[key] = panel
    counts = {p: Counter() for p in PANELS}
    review = []
    with (root / SOURCE).open(newline="") as stream:
        data = csv.DictReader(stream)
        require(data.fieldnames == list(COLUMNS), "Unexpected diagnostics schema")
        for row in data:
            key, panel = row["case"], row["panel"]
            require(None not in row and expected.pop(key, None) == panel, f"Unregistered case {key}")
            if not panel.startswith("posex"):
                require(row["placed"] == row["references"], f"Missing fixed-frame reference at {key}")
            if tally(row, counts[panel]):
                review.append(row)
    require(not expected, f"Missing {len(expected)} reference diagnostics")
    return counts, review


def site_check(root):
    """Substitute only marker-dependent fields, retaining the 1,112-case denominator."""
    from ..sites import PANEL, roster

    changes = {row["target"] for row in roster(root / "datasets")}
    with (root / SOURCE).open(newline="") as stream:
        old = {r["case"]: r for r in csv.DictReader(stream) if r["panel"] == "astex"}
    new = old.copy()
    with (root / "datasets/original/astex-site-checks.csv").open(newline="") as stream:
        data = csv.DictReader(stream)
        require(data.fieldnames == list(COLUMNS), "Unexpected alternative site schema")
        for row in data:
            key = row["case"]
            require(row["panel"] == PANEL and key in changes and key in old and None not in row,
                    f"Unexpected alternative site {key}")
            changes.remove(key)
            require(all(row[k] == old[key][k] for k in COLUMNS if k not in {"panel", "centroid_gap_angstrom"}),
                    f"Alternative marker changed the query or reference at {key}")
            new[key] = row
    require(not changes, "Missing alternative site checks")
    counts = Counter()
    for row in new.values():
        tally(row, counts)
    return counts


def metadata_sections(root):
    from .structures import summary, verify
    from ..fingerprints import reference_hashes
    from ..leaderboard.report import table

    records, groups = verify(root / "datasets")
    facts = summary(records, groups)
    retired = [[f"`{r['case']}`", r["obsolete"], r["withdrawn"], r["successors"] or "None listed"]
               for r in records if r["obsolete"]]
    refs = reference_hashes(root / "datasets")
    matches = {}
    for row in records:
        if int(row["identical_inputs"]) > 1:
            matches.setdefault(row["representative"], []).append(row["case"])
    duplicate_rows = []
    for keeper, names in sorted(matches.items()):
        require(keeper in names, f"Missing representative for {names}")
        same = len({refs[k] for k in names}) == 1
        duplicate_rows.append([f"`{keeper}`", ", ".join(f"`{k}`" for k in sorted(names) if k != keeper),
                               "Same" if same else "Different"])
    count = facts["selected"]
    return [
        "## PDB identifiers and repeated inputs",
        f"The [case index](../datasets/metadata/entries.csv) links all predictions to {facts['structures']:,} "
        f"distinct PDB entries. The January 2026 archive lists {facts['obsolete']} retired codes. "
        "We keep the benchmark files intact. Substituting the successor could change the coordinates.",
        table(["Case", "Retired PDB ID", "Withdrawal date", "Listed successor"], retired),
        "The next table groups cases with byte-identical receptors, query starts and boxes. "
        "The last column compares the registered experimental reference files. Distinct experimental "
        "measurements can share one docking input.",
        table(["One-input representative", "Other cases with these inputs", "Reference files"], duplicate_rows),
        "The [one-input view](../datasets/metadata/README.md) sets aside "
        f"{count['retired']} cases with retired identifiers and {count['repeat']} further repeats. "
        f"It retains {count['keep']:,} cases without using a reference pose or predicted outcome for selection.",
        "## Shared proteins in the redocking panels",
        "The 308 PoseBusters entries and 352 PoseX self-docks have no PDB codes in common. "
        f"Grouping records by deposited protein accessions or identical sequences gives {facts['joint']} "
        f"groups across both panels. Of these, {facts['both_panels']} contain entries from both sources. "
        "[Grouping rules](../datasets/metadata/README.md#protein-groups) · "
        "[Membership](../datasets/metadata/redocking-groups.csv).",
    ]


def frame_sections(root):
    from .frames import check
    from ..leaderboard.report import table

    counts, unusual = check(root)
    sizes = [[label, *[counts[complete, outcome] for outcome in ("inside", "outside", "few", "high")]]
             for complete, label in ((True, "Complete"), (False, "Incomplete"))]
    records = []
    for row, local in unusual:
        def distance(value):
            return f"{float(value):.2f}" if value else "Unplaced"

        rmsd = row["protein_rmsd_angstrom"]
        records.append([f"`{row['case']}`", row["matching_ca"], f"{float(rmsd):.2f}" if rmsd else "Too few matches",
                        distance(local), distance(row["centroid_gap_angstrom"])])
    return [
        "### What explains the 27 incomplete local alignments?",
        "We repeated the site check on all 926 PoseX-CD cases, matching Cα atoms by chain, residue "
        "number, insertion code and residue type across the entire protein. This fit never sees a "
        "ligand or search box. The distances are for the nearest experimental ligand centroid after "
        "transforming all references. [Method](../docs/quality.md#whole-protein-check) · "
        "[Per-case checks](../datasets/metadata/posex-frames.csv).",
        table(["Local fit", "Whole protein inside", "Outside", "Too few matches", "Protein RMSD above 2.5 Å"], sizes),
        "Of 27 cases without a complete local fit, the whole-protein check places 22 inside the box "
        "and two outside. Three remain unresolved. The two methods disagree about two other cases, "
        "both within 1 Å of the box boundary under the whole-protein check.",
        table(["Case", "Matched Cα", "Protein RMSD, Å", "Local gap, Å", "Whole-protein gap, Å"], records),
        "The table lists every outside placement from the whole-protein check and every case for which "
        "both fits were inconclusive. A large global motion or a change in residue numbering can make "
        "the whole-protein fit unreliable. Neither check alters scoring or removes a case.",
    ]


def report(root):
    from ..leaderboard.report import document, table

    counts, review = check(root)
    fields = ("cases", "multiple", "mismatch", "distances", "same", "incomplete", "outside", "distant")

    def section(panels):
        rows = [[TITLES[p], *[f"{counts[p][k]:,}" for k in fields]] for p in panels]
        return table(["Panel", "Cases", "Several refs", "Graph differs", "Same distances",
                      "Same coordinates", "Unplaced", "Outside box", "Over 2 Å outside"], rows)

    total = sum(counts.values(), Counter())
    site_rows = []
    for rule, dataset in [("First numbered ligand", counts["astex"]),
                          ("Largest numbered ligand", site_check(root))]:
        site_rows.append([rule, f"{dataset['cases']:,}", dataset["outside"], dataset["distant"]])
    return document("Checks on the datasets", [
        f"The [input audit](../docking_benchmarks/quality/__main__.py) compared {total['cases']:,} starting "
        "structures with their experimental references. It read no predictions or scores. No case was removed "
        "and the main results keep the original boxes. The [case records](../datasets/quality.csv) include every result.",
        "## Cases with a common coordinate frame",
        section(["astex", "astex-reverse", "wierbowski", "wierbowski-added", "tide", "tide-added",
                 "posebusters", "redocking"]),
        "## PoseX cross-docking",
        section(["posex", "posex-added"]),
        "PoseX requires a local protein alignment that normally depends on the predicted pose. Here a separate "
        "diagnostic uses the center of the search box as an approximation. Site flags on these two rows are "
        "less certain. The published pose evaluation uses the [actual predicted pose](../docs/posex.md).",
        *frame_sections(root),
        "## Which ligand marks the Astex site?",
        "In some receptors the first ligand file describes a small molecule at a different site. "
        "Selecting the largest numbered ligand by heavy-atom count changes 16 boxes. "
        "Here are the [alternative checks](../datasets/original/astex-site-checks.csv) "
        "with the other 1,096 cases held fixed.",
        table(["Rule for occupied sites", "Cases", "Outside box", "Over 2 Å outside"], site_rows),
        "We examined the locations before proposing this [alternative rule](../docs/sites.md). "
        "The rule itself uses only the numbered ligand files in the alternate receptor. "
        "A better-centered box does not guarantee a correct prediction.",
        "## Reading the columns",
        "A graph difference means the query and every available reference differ in their heavy-atom elements "
        "or connectivity. Matching graphs can still differ in bond order, charge or stereochemistry. "
        "Equal distance sets flag the same molecular shape up to the test tolerance, including possible "
        "reflections. Small rigid molecules can match naturally. The coordinate test also requires the same "
        "position and orientation.",
        "The last two columns count cases where every reference centroid is outside the box or more than "
        "2 Å outside it, respectively. A case with an unresolved placement is counted only under unplaced for "
        "the site test. A large gap can indicate a different binding site. It does not prove a dataset error "
        "or rule out recovery by a particular program.",
        f"The [first audit](../docs/quality.md) flagged {len(review):,} cases. "
        f"It could not place all references in {total['incomplete']} cases. "
        f"In {total['distant']} cases the closest reference centroid was more than 2 Å outside the box. "
        "We found no heavy-atom connectivity mismatches or identical sets of starting distances.",
        *metadata_sections(root),
        "The [correction log](CORRECTIONS.md) covers the input and reader problems fixed for the CPU study."
    ])
