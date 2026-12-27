"""Recount leakage and exclusions independently from the split allocator.

Runs without molecular libraries. Use the registered molecular builds to regenerate
fingerprints, structures, alignments or physical checks from source files.
"""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from ..protocol import FLAGS
from .catalog import SOURCES, TAXA, quality
from .common import (
    ADDED,
    ORIGINAL,
    ROLES,
    digest,
    endpoints,
    index,
    key,
    ordered,
    panels,
    records,
    require,
    table,
    write_json,
    write_table,
)
from .frames import check_transform
from .holdout import suite
from .partition import NAMESPACE
from .reader import SHA, ID, INPUTS
from .report import render
from .screen import benchmark_hashes
from .selection import counts, selected
from .sequences import related, SEQRES_SHA256


def metadata(path):
    return json.loads(path.read_bytes())


def read_map(root, name, field="pdb"):
    return index(records(root / f"{name}.jsonl.gz"), field)


def paired(root, name):
    entries = {}
    for row in records(root / f"{name}.jsonl.gz"):
        pair = row["query"], row["receptor"]
        require(pair[0] != pair[1] and pair not in entries, f"Invalid or repeated pair in {name}")
        entries[pair] = row
    return entries


def previous(root, candidates):
    prior = metadata(root / "prior.json")
    prior_ids, earlier = set(), set()
    registered = set().union(*(endpoints(r) for r in panels()))
    require(registered.isdisjoint(candidates), "Historical entry in PDB candidate pool")
    for name, r in prior["sources"].items():
        values, old = r["intersection"], r["historical"]
        require(
            len(values) + len(old) <= r["entries"]
            and values == sorted(set(values))
            and old == sorted(set(old))
            and registered.issuperset(old)
            and SHA.fullmatch(r["sha256"]),
            f"Invalid exposure inventory {name}",
        )
        prior_ids.update(values)
        earlier.update(old)
    require(
        prior["sources"] and prior_ids <= candidates.keys() and sorted(prior_ids) == prior["candidates"],
        "Exposure ledger mismatch",
    )
    return prior_ids | earlier


def historical(decisions, screened, seen):
    """Every historical row gets one forward-looking use and an explanation."""
    for r in panels():
        name = r["panel"] + "/" + r["case"]
        evidence, sample = {}, ""
        if r["panel"] in ADDED:
            result = decisions[name]
            require(result["role"] in ("train", "excluded"), f"Extension was reused for evaluation {name}")
            if name in seen:
                require(
                    result["role"] == "train" and r["selection"] == "keep", f"Unapproved extension {name}"
                )
                use, reason, sample = "train", "eligible", seen[name]
            else:
                use, reason = "quarantine", result.get("reason", "duplicate_input")
                evidence = screened[name]["exclusions"] or result.get("matches", {})
        else:
            require(name not in decisions and name not in seen, "Benchmark entered development")
            use = "original" if r["panel"] in ORIGINAL else "companion"
            reason = "historical_benchmark"
        yield {
            **{k: r[k] for k in ("panel", "case", "receptor", "reference", "selection")},
            "use": use,
            "reason": reason,
            "training_id": sample,
            "evidence": ordered(evidence),
        }


def boundaries(codes, chemistry, groups, data):
    fields = {
        k: set()
        for k in ("accessions", "c30", "c50", "pfam", "parent", "scaffold", "connectivity", "fingerprints")
    }
    fields.update(pdb=set(codes), groups=set(groups))
    for p in codes:
        for field in ("accessions", "c30", "c50", "pfam"):
            fields[field].update(data[p][field])
    for row in chemistry:
        for field in ("parent", "scaffold", "connectivity"):
            if row[field]:
                fields[field].add(row[field])
            else:
                require(field == "scaffold", "Missing ligand key")
        bits = int(row["fp"], 16)
        require(0 < bits < (1 << 2048), "Fingerprint out of range")
        fields["fingerprints"].add(bits)
    return fields


def exhaustive(left, right):
    """Direct popcounts with |x| + |y| - intersection. No approximate index."""
    require(left and right, "No chemistry records")
    other = [(x, x.bit_count()) for x in right]
    hits, best_i, best_u = 0, 0, 1
    for a in left:
        size = a.bit_count()
        for b, n in other:
            intersection = (a & b).bit_count()
            union = size + n - intersection
            if intersection * best_u > best_i * union:
                best_i, best_u = intersection, union
            if intersection * 5 >= union * 3:
                hits += 1
    return dict(
        fingerprint_pairs=len(left) * len(right),
        analogue_hits=hits,
        max_tanimoto=round(best_i / best_u, 6),
        max_fraction=[best_i, best_u],
    )


def compare_sets(label, left, right, edges, *, check_pfam=True):
    overlaps = {k: len(left[k] & right[k]) for k in left if k != "fingerprints"}
    for name, links in edges.items():
        overlaps[name] = sum(
            (p in left["pdb"] and q in right["pdb"]) or (q in left["pdb"] and p in right["pdb"])
            for p, q in links
        )
    direct = exhaustive(left["fingerprints"], right["fingerprints"])
    require(not direct["analogue_hits"], f"{label} contains a close ligand analogue")
    for name, n in overlaps.items():
        if name != "pfam" or check_pfam:
            require(n == 0, f"{label} shares {n} {name} keys or links")
    return dict(shared=overlaps, **direct)


def alignment_edges(root, maps):
    edges = {}
    for kind in ("sequence", "pocket"):
        info = metadata(root / f"{kind}s.json")
        links = set()
        for r in records(root / f"{kind}-links.jsonl.gz"):
            a, b = r["left"], r["right"]
            require(a < b and a in maps and b in maps and (a, b) not in links, f"Invalid {kind} pair")
            if kind == "sequence":
                require(related(*r["match"]), "Sequence link below cutoff")
            else:
                n, short, same, rmsd = (r[k] for k in ("matches", "shorter", "identical", "rmsd"))
                require(
                    8 <= n <= short
                    and 5 * n >= 3 * short
                    and 0 <= same <= n
                    and 0 <= rmsd <= 2
                    and (2 * same >= short or (5 * n >= 4 * short and rmsd <= 1.5)),
                    "Invalid site link",
                )
            links.add((a, b))
        require(info["links"] == len(links), f"Missing {kind} links")
        edges[kind] = links
    return edges


def check_physical(rows):
    for r in rows:
        require(
            isinstance(r["failed"], list)
            and all(t in FLAGS or t == "self_rmsd" or t.startswith("error_") for t in r["failed"]),
            "Invalid physical assessment",
        )


def quality_control(root, structures, candidates, screened, assignments, resources):
    raw = read_map(root, "sources")
    summary = metadata(root / "sources.json")
    inventory = read_map(root, "inventory")
    totals = metadata(root / "inventory.json")
    require({k: tuple(v) for k, v in totals["sources"].items()} == SOURCES, "Inventory snapshot differs")
    require(len(inventory) == totals["counts"]["entries_with_ligands"]["one_per_entry"], "Inventory size")
    require(
        set(inventory) | {r["panel"] + "/" + r["case"] for r in panels() if r["panel"] in ADDED}
        == screened.keys()
        == assignments.keys(),
        "Incomplete screening or role ledger",
    )
    require(
        {p for p in inventory if not screened[p]["exclusions"]} == candidates.keys() == raw.keys(),
        "Inventory and acquisition disagree",
    )
    require(
        summary["structures"] == len(raw)
        and summary["components"] == len({r["ccd"] for r in raw.values()})
        and SHA.fullmatch(summary["dictionary_sha256"]),
        "Incomplete provenance",
    )
    for p, r in candidates.items():
        require(
            inventory[p] == r
            and quality(r) == "eligible"
            and r["taxon"] in TAXA
            and 0 < r["resolution"] <= 2.8
            and 0.01 < r["rfree"] <= 0.32
            and 8 <= r["heavy"] <= 65
            and r["contacts"] >= 2
            and r["pocket"] >= 5
            and r["crystal"] < 0.25 * r["heavy"],
            f"Inventory mismatch {p}",
        )
        require(
            r["ccd"] == raw[p]["ccd"]
            and all(
                SHA.fullmatch(raw[p][field]) for field in ("ccd_sha256", "source_sha256", "mmcif_sha256")
            ),
            f"Missing source fingerprints {p}",
        )
    checked = read_map(root, "native-checks")
    added_checks = read_map(root, "added-checks")
    require(not (checked.keys() & added_checks.keys()), "Ambiguous physical result")
    assessed = {**checked, **added_checks}
    check_physical(assessed.values())
    require(
        {p for p, r in screened.items() if not r["exclusions"]} == structures.keys(),
        "Unprepared or unsolicited record",
    )
    require(
        {p for p, r in structures.items() if r["status"] == "pass"} == assessed.keys() == resources.keys(),
        "Incomplete checks or inputs",
    )
    for p, r in resources.items():
        stored = structures[p]
        require(
            stored["files"]["native.sdf"] == r["native"]
            and set(r["files"]) == set(INPUTS)
            and all(SHA.fullmatch(s) for s in (*r["files"].values(), r["native"])),
            f"Resource index {p}",
        )
        if p in candidates:
            require(
                all(stored[k] == raw[p][k] for k in ("ccd_sha256", "source_sha256")),
                f"Structure provenance {p}",
            )
    for p, r in assignments.items():
        require(r["role"] in (*ROLES, "excluded"), f"Unknown role for {p}")
        if r["role"] in ROLES:
            require(not screened[p]["exclusions"] and not assessed[p]["failed"], f"Ineligible unit {p}")
    return {
        name: dict(
            checked=len(data),
            passed=sum(not r["failed"] for r in data.values()),
            failures=dict(Counter(t for r in data.values() for t in r["failed"])),
        )
        for name, data in (("native", checked), ("added", added_checks))
    }


def projections(root, candidates, structures):
    alignments, checks = paired(root, "projections"), paired(root, "projected-checks")
    check_physical(checks.values())
    require(alignments.keys() == checks.keys(), "Missing projection or physical result")
    overview = read_map(root, "alignment", "query")
    queries = {p for p, r in structures.items() if p in candidates and r["status"] == "pass"}
    require(queries == overview.keys(), "Missing query alignment audit")
    sizes = Counter(candidates[p]["accession"] for p in queries)
    directed = Counter(q for q, _ in checks)
    ranks = defaultdict(set)
    for q in queries:
        counts_q = overview[q]["counts"]
        require(
            counts_q["selected"] == directed[q]
            and sum(counts_q.values()) == sizes[candidates[q]["accession"]] - 1,
            f"Alignment accounting error {q}",
        )
    for (q, p), a in alignments.items():
        check_transform(a["transform"])
        require(
            q in queries
            and p in queries
            and candidates[q]["accession"] == candidates[p]["accession"]
            and structures[q]["chemistry"]["connectivity"] != structures[p]["chemistry"]["connectivity"]
            and structures[q]["chemistry"]["parent"] != structures[p]["chemistry"]["parent"]
            and 0 <= a["rank"] < min(24, directed[q])
            and a["rank"] not in ranks[q]
            and 0 <= a["distance"] <= 6
            and 0 <= a["fit"] <= 1.5
            and a["closest"] >= 1.2
            and a["matched"] >= 10
            and 4 * a["matched"] <= 5 * a["aligned"] <= 5 * a["matched"]
            and SHA.fullmatch(checks[q, p]["truth"]),
            f"Invalid transfer {q}/{p}",
        )
        ranks[q].add(a["rank"])
        left, right = (int(structures[u]["chemistry"]["fp"], 16) for u in (q, p))
        overlap, union = (left & right).bit_count(), (left | right).bit_count()
        require(round(overlap / union, 5) == a["similarity"], "Wrong within-pair similarity")
        checks[q, p].update(
            rank=a["rank"], fit=a["fit"], similarity=overlap / union, close=5 * overlap >= 3 * union
        )
    return checks, dict(
        checked=len(checks),
        passed=sum(not r["failed"] for r in checks.values()),
        failures=dict(Counter(t for r in checks.values() for t in r["failed"])),
        alignment_counts=dict(sum((Counter(r["counts"]) for r in overview.values()), Counter())),
    )


def characteristics(rows, complexes, transfers):
    """Count depositions once for crystal quality and directed pairs once for transfer quality."""
    selected = [r for r in rows if r["source"] == "pdb"]
    deposits = [complexes[p] for p in {r[k] for r in selected for k in ("query", "receptor")}]
    pairs = [transfers[r["query"], r["receptor"]] for r in selected if r["task"] == "cross"]
    require(deposits and pairs, "No new structures to characterize")
    return dict(
        depositions=len(deposits),
        median_crystal={
            k: round(median(r[k] for r in deposits), 5)
            for k in ("resolution", "rfree", "rscc", "pocket_rscc", "heavy", "rotors")
        },
        pairs=len(pairs),
        median_site_rmsd=round(median(v["fit"] for v in pairs), 5),
        median_similarity=round(median(v["similarity"] for v in pairs), 5),
        similar_pairs=sum(v["close"] for v in pairs),
    )


def check_folds(root, maps, old, structures, queries, links):
    from .folds import FOLDS

    training = index(table(root / "train.csv"), "id")
    ledger = index(table(root / "folds.csv"), "id")
    require(ledger.keys() == training.keys(), "Inner folds must cover exactly the training cases")
    columns = {f"fold_{n}" for n in FOLDS}
    for row in ledger.values():
        require(
            row.keys() == columns | {"id"}
            and all(row[k] in ("fit", "check", "purge") for k in columns)
            and sum(row[k] == "check" for k in columns) == 1,
            "Invalid fold assignments",
        )
    result = {}
    for n in FOLDS:
        column = f"fold_{n}"
        counts = Counter(v[column] for v in ledger.values())
        parts = {}
        for action in ("fit", "check"):
            rows = [training[k] for k, r in ledger.items() if r[column] == action]
            groups = {r["group"] for r in rows}
            units = {r[k] for r in rows for k in ("query_unit", "receptor_unit")}
            codes, graphs = set(), []
            for u in units:
                if u in old:
                    codes.update(endpoints(old[u]))
                    graphs.append(queries[u])
                else:
                    codes.add(u)
                    graphs.append(structures[u]["chemistry"])
            require({r["task"] for r in rows} == {"cross", "redock"}, "Training fold lacks one task")
            parts[action] = boundaries(codes, graphs, groups, maps)
        check = compare_sets(column, parts["fit"], parts["check"], links)
        require(
            all(
                ledger[k][column] == "check"
                for k, r in training.items()
                if r["group"] in parts["check"]["groups"]
            ),
            "Split group within training",
        )
        result[str(n)] = dict(
            fit=counts["fit"],
            check=counts["check"],
            purge=counts["purge"],
            groups=len(parts["check"]["groups"]),
            **check,
        )
    return result


def inspect(root):
    """Audit the *emitted* splits and their upstream data, including both endpoints."""
    prior_panels = panels()
    queries = read_map(root, "queries", "id")
    old = {r["panel"] + "/" + r["case"]: r for r in prior_panels}
    require(queries.keys() == old.keys(), "Historical chemistry coverage")
    registered = benchmark_hashes()
    for name, case in old.items():
        expected = registered[case["panel"]][f"inputs/{case['case']}/query.sdf"]
        require(queries[name]["query"] == expected, f"All historical queries must be registered {name}")
    maps = read_map(root, "proteins")
    candidates = read_map(root, "candidates")
    previous_ids = previous(root, candidates)
    screened = read_map(root, "screen", "id")
    assignments = read_map(root, "decisions", "id")
    structures = {**read_map(root, "structures"), **read_map(root, "added", "id")}
    for name, r in structures.items():
        if name in old and r["status"] == "pass":
            case = old[name]
            for file in INPUTS:
                expected = registered[case["panel"]][f"inputs/{case['case']}/{file}"]
                require(r["files"][file] == expected, f"Unregistered training extension {name} {file}")
    resources = read_map(root, "resources", "id")
    stats = quality_control(root, structures, candidates, screened, assignments, resources)
    checked, stats["projected"] = projections(root, candidates, structures)
    seq = metadata(root / "sequences.json")
    linked = alignment_edges(root, maps)
    sites = metadata(root / "pockets.json")["coverage"]
    keys = set(candidates).union(*(endpoints(r) for r in prior_panels))
    require(
        seq["sha256"] == SEQRES_SHA256
        and not set(seq["unmapped"]) & candidates.keys()
        and seq["mapped"] + len(seq["unmapped"]) == len(keys),
        "Sequence alignment coverage",
    )
    roster, fields, sizes, audits, extras = {}, {}, {}, {}, {}
    unique_inputs, unique_ids = set(), set()
    input_roles, answer_roles = {}, {}
    seen_queries = set()
    for bucket, condition in [("benchmark", False), ("additions", True)]:
        ids = {k for k, r in old.items() if (r["panel"] in ADDED) == condition}
        entries = set().union(*(endpoints(old[k]) for k in ids))
        fields[bucket] = boundaries(entries, [queries[k] for k in ids], (), maps)
    for role in ROLES:
        rows = table(root / f"{role}.csv")
        index(rows, "id")
        groups, codes, molecules, units = set(), set(), [], set()
        file_counts = defaultdict(set)
        freq = Counter()
        for r in rows:
            name, q, p = r["id"], r["query_unit"], r["receptor_unit"]
            require(
                ID.fullmatch(name)
                and name == "hw_" + key(NAMESPACE, q, p)[:20]
                and name not in unique_ids
                and r["role"] == role
                and r["input_sha256"] not in unique_inputs,
                f"Wrong role or duplicate case {name}",
            )
            unique_ids.add(name)
            unique_inputs.add(r["input_sha256"])
            groups.add(r["group"])
            for u in {p, q}:
                require(
                    assignments[u]["role"] == role and assignments[u]["group"] == r["group"],
                    f"Wrong family or partition {name}",
                )
                if u in units:
                    continue
                units.add(u)
                if u in old:
                    require(role == "train" and old[u]["panel"] in ADDED, f"Legacy holdout breach {name}")
                    codes.update(endpoints(old[u]))
                    molecules.append(queries[u])
                else:
                    codes.add(u)
                    molecules.append(structures[u]["chemistry"])
            fp = resources[p]["files"]
            documents = {
                "protein.pdb": fp["protein.pdb"],
                "query.sdf": resources[q]["files"]["query.sdf"],
                "box.json": fp["box.json"],
            }
            pair = documents["protein.pdb"], documents["query.sdf"]
            require(pair not in seen_queries, "Repeated receptor and starting conformer")
            seen_queries.add(pair)
            expected = key(*(documents[k] for k in INPUTS))
            require(
                expected == r["input_sha256"] and resources[q]["files"]["query.sdf"] != r["truth_sha256"],
                f"Input mismatch {name}",
            )
            if q in old:
                meta = old[q]
                require(
                    q == p
                    and r["source"] == meta["panel"]
                    and r["query"] == meta["reference"]
                    and r["receptor"] == meta["receptor"]
                    and r["task"] == "cross"
                    and q not in extras,
                    "Incorrect historical training entry",
                )
                extras[q] = name
            else:
                require(
                    (r["receptor"], r["query"]) == (p, q)
                    and r["source"] == "pdb"
                    and r["ligand"] == candidates[q]["ccd"]
                    and r["task"] == ("redock" if q == p else "cross"),
                    f"Incorrect endpoints {name}",
                )
            require(sites.get(r["receptor"]), "Unmapped receptor site")
            if p == q:
                truth = resources[q]["native"]
                require(r["rank"] == "0", f"Unregistered single structure {name}")
            else:
                assessment = checked[q, p]
                require(not assessment["failed"], f"Invalid projected label {name}")
                require(r["rank"] == str(assessment["rank"]), f"Projection rank changed {name}")
                truth = assessment["truth"]
            require(truth == r["truth_sha256"], f"Label mismatch {name}")
            for field, signature in documents.items():
                file_counts[field].add(signature)
                require(
                    input_roles.setdefault(signature, role) == role, f"{field} bytes shared between roles"
                )
            file_counts["truth.sdf"].add(truth)
            require(answer_roles.setdefault(truth, role) == role, "Repeated label across roles")
            freq[q, r["task"]] += 1
        require(max(freq.values()) <= (24 if role == "train" else 3), f"Too many cases per query in {role}")
        require(role != "test" or codes.isdisjoint(previous_ids), "Release example in prior inventory")
        require(
            all(maps[p]["accessions"] and maps[p]["c30"] and maps[p]["c50"] for p in codes),
            f"Missing protein mapping in {role}",
        )
        fields[role] = boundaries(codes, molecules, groups, maps)
        metrics = {k: len(v) for k, v in fields[role].items()}
        metrics["pdb_without_pfam"] = sum(not maps[p]["pfam"] for p in codes)
        metrics["previously_listed_pdb"] = len(codes & previous_ids)
        metrics["characteristics"] = characteristics(rows, candidates, checked)
        metrics["distinct_files"] = {name: len(values) for name, values in file_counts.items()}
        metrics["structures_by_year"] = dict(
            Counter(candidates[u]["released"][:4] for u in units if u in candidates)
        )
        sizes[role] = metrics
        roster[role] = {
            "all": counts(rows),
            **{k: counts([r for r in rows if r["task"] == k]) for k in ("redock", "cross")},
        }
    require(input_roles.keys().isdisjoint(answer_roles), "An answer appeared in model inputs")
    require(metadata(root / "sizes.json")["roles"] == roster, "Roster summary differs")
    for a, b in [
        *combinations(ROLES, 2),
        *((r, "benchmark") for r in ROLES),
        ("validation", "additions"),
        ("test", "additions"),
    ]:
        label = a + "_vs_" + b
        audits[label] = compare_sets(label, fields[a], fields[b], linked, check_pfam=b in ROLES)
    legacy = list(historical(assignments, screened, extras))
    missing = {
        role: {
            field: sum(not maps[k][field] for k in fields[role]["pdb"])
            for field in ("accessions", "pfam", "c30", "c50")
        }
        for role in fields
    }
    result = dict(
        suite=suite(root),
        inner=check_folds(root, maps, old, structures, queries, linked),
        roles=sizes,
        comparisons=audits,
        physical=stats,
        unmapped=missing,
        history=dict(Counter(r["use"] for r in legacy)),
        retired_sequences=seq["unmapped"],
        entries_without_site_data=sum(not v for v in sites.values()),
        dispositions=dict(Counter(r.get("reason", r["role"]) for r in assignments.values())),
    )
    return result, legacy


def generate(root, output):
    report, ledger = inspect(root)
    write_json(output / "audit.json", report)
    write_table(output / "legacy.csv", ledger)
    (output / "AUDIT.md").write_text(render(root, report, ledger), encoding="utf-8")
    return report


def file_digest(path):
    if path.suffix != ".gz":
        return digest(path)
    h = sha256()
    with gzip.open(path, "rb") as stream:
        while chunk := stream.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def verify(root, *, replay=False):
    """Rebuild the reports. Optionally derive every assignment from frozen evidence again."""
    with TemporaryDirectory() as folder:
        generated = Path(folder)
        if replay:
            selected(root, generated)
        report = generate(root, generated)
        for item in sorted(generated.iterdir()):
            require(file_digest(root / item.name) == file_digest(item), f"Replay differs for {item.name}")
    return report
