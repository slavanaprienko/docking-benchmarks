"""Link all cases to archive entries and group redocking cases by their protein records."""

from collections import Counter, defaultdict
import csv
import json
import re

from ..companions.selection import protein_groups
from ..cpu.audit import require, valid_sha
from ..fingerprints import DATA

FILES = "metadata"
ENDPOINTS = "entries.csv"
PROTEINS = "polymers.json"
GROUPS = "redocking-groups.csv"
REDOCK = ("posebusters", "redocking")
COLUMNS = ("panel", "case", "receptor", "reference", "obsolete", "withdrawn", "successors",
           "identical_inputs", "representative", "selection")
GROUP_FIELDS = ("panel", "case", "panel_group", "joint_group")


def _rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def endpoints(data):
    """Case key, receptor PDB code, reference PDB code, in registered case order."""
    original = data / "original"
    added = data / "added"
    registry = json.loads((added / "posex/registration.json").read_text())
    posex = {r["key"]: r for r in registry["roster"] if r["panel"] == "cross"}
    posex.update({r["key"]: r for r in json.loads((added / "posex/candidates.json").read_text())})
    astex = {r["query"] + "_" + r["receptor"]: (r["receptor"], r["query"]) for r in _rows(original / "astex.csv")}
    wierbowski = {r["target"]: (r["receptor"], r["query"]) for f in
                  (original / "subset.csv", added / "wierbowski/roster.csv") for r in _rows(f)}
    tide = {r["target"]: (r["receptor"], r["query"]) for r in _rows(original / "tide/candidates.csv")}
    tide.update({r["target"]: (r["donor"], r["query"]) for r in json.loads((added / "tide/ledger.json").read_text())})
    pairs = {}
    for row in _rows(data / "boxes.csv"):
        panel, key = row["panel"], row["case"]
        if panel == "astex":
            codes = astex[key]
        elif panel.startswith("wierbowski"):
            codes = wierbowski[key]
        elif panel.startswith("tide"):
            codes = tide[key]
        elif panel.startswith("posex"):
            codes = posex[key]["receptor_entry"], posex[key]["reference_entry"]
        elif panel == "posebusters":
            codes = key[:4], key[:4]
        else:
            raise ValueError(f"Unrecognized panel {panel}")
        require(key not in pairs, f"Repeated case {key}")
        pairs[key] = panel, *codes
    for row in _rows(data / "companions/astex-reverse/roster.csv"):
        receptor, reference = astex[row["source"]]
        pairs[row["target"]] = "astex-reverse", reference, receptor
    for row in _rows(data / "companions/redocking/roster.csv"):
        code = row["target"][:4]
        pairs[row["target"]] = "redocking", code, code
    require(len(pairs) == 3612, "Incomplete PDB entry list")
    for key, (panel, receptor, reference) in pairs.items():
        require(all(re.fullmatch(r"[A-Z0-9]{4}", entry) for entry in (receptor, reference)),
                f"Invalid PDB code for {key}")
        require((panel in REDOCK) == (receptor == reference), f"Incorrect docking type for {key}")
    return pairs


def status_rows(pairs, obsolete):
    """Mark retired entries without replacing any coordinates or excluding their cases."""
    for key, (panel, receptor, reference) in pairs.items():
        ids = {receptor, reference}.intersection(obsolete)
        require(len(ids) <= 1, f"Both endpoints retired at {key}")
        code = next(iter(ids), "")
        date, successors = obsolete.get(code, ("", ""))
        yield dict(panel=panel, case=key, receptor=receptor, reference=reference,
                   obsolete=code, withdrawn=date, successors=successors)


def annotate(records, data):
    """Define a second, one-input-per-case view with no reference coordinates or scores."""
    from ..fingerprints import hashes, ENGINE_FILES

    pins = {panel: hashes(panel, data=data) for panel in {r["panel"] for r in records}}
    for panel in ("astex", "wierbowski-added"):
        pins[panel].update(hashes("repairs", data=data))
    inputs = {}
    for row in records:
        key = row["case"]
        inputs[key] = tuple(pins[row["panel"]][f"inputs/{key}/{name}"] for name in ENGINE_FILES)
    return choose(records, inputs)


def choose(records, inputs):
    """Retired codes take precedence. For identical inputs keep the lowest eligible case ID."""
    members = defaultdict(list)
    for row in records:
        members[inputs[row["case"]]].append(row)
    require(all(len({r["panel"] for r in values}) == 1 for values in members.values()),
            "A repeated input crosses panels. Review the selection rule.")
    selected = {k: min((r["case"] for r in items if not r["obsolete"]), default="")
                for k, items in members.items()}
    out = []
    for row in records:
        key = row["case"]
        matches = inputs[key]
        representative = selected[matches]
        reason = "retired" if row["obsolete"] else ("keep" if representative == key else "repeat")
        out.append(dict(row, identical_inputs=str(len(members[matches])), representative=representative, selection=reason))
    return out


def redocking_groups(pairs, entries):
    """Group within each panel and again across both panels, including transitive links."""
    ids = {k: (panel, rec) for k, (panel, rec, _) in pairs.items() if panel in REDOCK}
    require(len(ids) == len(entries) == 660 and {rec for _, rec in ids.values()} == entries.keys(),
            "Redocking entries must be unique across both panels")
    for code, item in entries.items():
        require(item["proteins"] and valid_sha(item["sha256"]), f"Missing structure metadata for {code}")
        for protein in item["proteins"]:
            require(valid_sha(protein["sequence_sha256"]) and protein["length"] > 0
                    and all(re.fullmatch(r"[A-Z0-9]+(?:-[0-9]+)?", value) for value in protein["uniprot"]),
                    f"Invalid protein record in {code}")

    def cluster(names):
        return protein_groups(entries, [{"key": k, "receptor_entry": code}
                                        for k, (panel, code) in ids.items() if panel in names])

    local = {key: group for panel in REDOCK for key, group in cluster([panel]).items()}
    joint = cluster(REDOCK)
    return [dict(panel=panel, case=k, panel_group=local[k], joint_group=joint[k])
            for k, (panel, _) in ids.items()]


def verify(data=DATA):
    """Offline verification uses only endpoint metadata. It never opens a score file."""
    folder = data / FILES
    pairs = endpoints(data)
    records = _rows(folder / ENDPOINTS)
    obsolete = {}
    for row in records:
        require(tuple(row) == COLUMNS, "Incorrect structure metadata columns")
        if row["obsolete"]:
            obsolete[row["obsolete"]] = row["withdrawn"], row["successors"]
    require(annotate(list(status_rows(pairs, obsolete)), data) == records, "Incorrect PDB or input selection")
    entries = json.loads((folder / PROTEINS).read_text())
    groups = redocking_groups(pairs, entries)
    require(_rows(folder / GROUPS) == groups, "Unexpected groups in the redocking studies")
    return records, groups


def summary(records, groups):
    structures = {r[k] for r in records for k in ("receptor", "reference")}
    retired = {r["obsolete"] for r in records if r["obsolete"]}
    overlapping = defaultdict(set)
    for row in groups:
        overlapping[row["joint_group"]].add(row["panel"])
    return dict(structures=len(structures), obsolete=len(retired),
                affected=sum(bool(r["obsolete"]) for r in records),
                selected=dict(Counter(r["selection"] for r in records)),
                panel_groups={p: len({r["panel_group"] for r in groups if r["panel"] == p}) for p in REDOCK},
                both_panels=sum(len(labels) == 2 for labels in overlapping.values()),
                joint=len(overlapping), largest=max(Counter(r["joint_group"] for r in groups).values()))
