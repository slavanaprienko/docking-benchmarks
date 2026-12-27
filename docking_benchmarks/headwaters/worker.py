"""Run one stateless inference command per case, using only the portable reader.

The command receives four absolute paths in order: PDB, SDF, JSON box, output SDF.
Use a dedicated account or container with no access to labels, manifests or external data.
This runner separates files and processes. It is not an OS sandbox.
"""

import argparse
from contextlib import suppress
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import hashlib
import json
import math
import multiprocessing
import os
from pathlib import Path
import signal
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

if __package__:
    from .reader import PoseData, INPUTS
else:
    from reader import PoseData, INPUTS


@lru_cache(maxsize=1)
def load(path):
    return PoseData(path, kind="inputs")


def run_settings(inputs, role, cases, command, workers, seconds):
    """The judge computes the same record independently from the pre-issue declaration."""

    def digest(path):
        with Path(path).open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()

    return dict(
        role=role,
        cases=cases,
        workers=workers,
        timeout=seconds,
        command_sha256=hashlib.sha256(json.dumps(command).encode()).hexdigest(),
        packet_sha256=digest(inputs),
        reader_sha256=digest(Path(__file__).with_name("reader.py")),
        worker_sha256=digest(__file__),
    )


def run_one(item):
    packet, folder, command, seconds, case = item
    data = load(packet)
    with TemporaryDirectory() as d:
        tmp = Path(d).resolve()
        source = data.extract(case, tmp / "input")
        target = tmp / "output.sdf"
        args = [*command, *(str(source / f) for f in INPUTS), str(target)]
        start = monotonic()
        with (tmp / "stderr").open("wb") as log:
            child = subprocess.Popen(
                args,
                cwd=tmp,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=log,
                start_new_session=True,
            )
            try:
                code = child.wait(timeout=seconds)
            except subprocess.TimeoutExpired:
                with suppress(ProcessLookupError):
                    os.killpg(child.pid, signal.SIGKILL)
                child.wait()
                code = None
        elapsed = monotonic() - start
        status, sha = "ok", None
        if code is None:
            status = "timeout"
        elif code:
            status = "error"
        elif target.is_symlink() or not target.is_file() or target.stat().st_size == 0:
            status = "no_output"
        else:
            blob = target.read_bytes()
            with (folder / "predictions" / f"{case}.sdf").open("xb") as stream:
                stream.write(blob)
            sha = hashlib.sha256(blob).hexdigest()
        return dict(id=case, status=status, exit=code, seconds=round(elapsed, 6), sha256=sha)


def run(inputs, output, command, workers, seconds):
    if workers < 1 or not (math.isfinite(seconds) and seconds > 0) or not command:
        raise ValueError("Supply a command, positive workers and a positive finite timeout")
    if os.name != "posix":
        raise ValueError("Run on Linux or macOS")
    with PoseData(inputs, kind="inputs") as data:
        data.verify()
        ids = list(data)
        role = data.role
    output.mkdir(parents=True, exist_ok=False)
    (output / "predictions").mkdir()
    with (output / "settings.json").open("x") as out:
        json.dump(run_settings(inputs, role, len(ids), command, workers, seconds), out)
    jobs = ((inputs, output, command, seconds, i) for i in ids)
    ok = 0
    with (output / "calls.jsonl").open("x") as out:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            for result in pool.map(run_one, jobs):
                out.write(json.dumps(result, sort_keys=True) + "\n")
                out.flush()
                ok += result["status"] == "ok"
    print(f"{role} returned {ok}/{len(ids)} outputs")
    return ok


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--timeout", type=float, default=300)
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("command", nargs=argparse.REMAINDER)
    a = p.parse_args()
    run(a.inputs, a.output, a.command, a.workers, a.timeout)
