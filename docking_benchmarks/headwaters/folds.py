"""Five internal training folds. Keep protein families together and purge chemical neighbours."""

from collections import Counter, defaultdict

from .chemistry import Chemistry
from .common import key, records, require, write_table

FOLDS = (1, 2, 3, 4, 5)
TASKS = ("cross", "redock")


def allocate(rows):
    """Greedily balance both task sizes and the number of independent groups."""
    loads = defaultdict(Counter)
    totals = Counter()
    for r in rows:
        require(r["role"] == "train" and r["task"] in TASKS, "Only training cases enter inner folds")
        loads[r["group"]][r["task"]] += 1
        totals[r["task"]] += 1
    require(len(loads) >= len(FOLDS) and all(totals[t] for t in TASKS), "Insufficient training groups")
    totals["groups"] = len(loads)
    for load in loads.values():
        load["groups"] = 1
    # Integer objective for identical decisions on different platforms.
    scale = {k: (totals.total() ** 2) // (n**2) for k, n in totals.items()}

    def delta(load, increment):
        return sum(scale[t] * n * (2 * load[t] + n) for t, n in increment.items())

    used = {i: Counter() for i in FOLDS}
    assignments = {}
    for g in sorted(loads, key=lambda x: (-delta(Counter(), loads[x]), key("inner", x))):
        dest = min(FOLDS, key=lambda i: (delta(used[i], loads[g]), i))
        used[dest].update(loads[g])
        assignments[g] = dest
    require(all(used[i][t] for t in TASKS for i in FOLDS), "A training fold lacks a task")
    return assignments


def plan(rows, molecules):
    assignments = allocate(rows)
    graphs = {f: Chemistry() for f in FOLDS}
    owners = {}
    for r in rows:
        f = assignments[r["group"]]
        for u in (r["query_unit"], r["receptor_unit"]):
            if u in owners:
                require(owners[u] == f, "A complex crossed training folds")
                continue
            owners[u] = f
            graphs[f].add(u, molecules[u])
    blocked = {
        u: {f for f in FOLDS if owners[u] != f and graphs[f].conflicts(molecules[u])} for u in owners
    }
    for r in rows:
        own = assignments[r["group"]]
        remove = blocked[r["query_unit"]] | blocked[r["receptor_unit"]]
        labels = {f"fold_{i}": ("check" if i == own else "purge" if i in remove else "fit") for i in FOLDS}
        yield dict(id=r["id"], **labels)


def create(root, output, training):
    units = {s[k] for s in training for k in ("query_unit", "receptor_unit")}
    molecules = {
        v["pdb"]: v["chemistry"] for v in records(root / "structures.jsonl.gz") if v["pdb"] in units
    }
    molecules.update({v["id"]: v for v in records(root / "queries.jsonl.gz") if v["id"] in units})
    require(molecules.keys() == units, "Missing training ligand")
    write_table(output / "folds.csv", list(plan(training, molecules)))
