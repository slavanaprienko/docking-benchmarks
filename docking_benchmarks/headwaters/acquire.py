"""Fetch PDB records directly and extract only the requested public CCD blocks."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import threading
import time
from urllib.request import Request, urlopen

from .common import digest, index, records, require, write_rows

CCD_URL = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"
PDB_URL = "https://files.rcsb.org/download/{}.cif.gz"
_lock = threading.Lock()
_last = 0.0


def request(url, path, expected=None):
    """Limit outgoing requests across all threads, tolerate interrupted transfers."""
    global _last
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_file():
        require(expected is None or digest(path) == expected, f"Changed file {path}")
        return
    for attempt in range(5):
        try:
            with _lock:
                time.sleep(max(0.0, 0.2 + _last - time.monotonic()))
                _last = time.monotonic()
            with NamedTemporaryFile(dir=path.parent, delete=False) as out:
                temp = Path(out.name)
                try:
                    req = Request(url, headers={"User-Agent": "docking-benchmarks/Headwaters"})
                    with urlopen(req, timeout=90) as f:
                        while chunk := f.read(1 << 20):
                            out.write(chunk)
                    out.flush()
                    if expected is not None:
                        require(digest(temp) == expected, f"Changed source {url}")
                    if path.suffix == ".gz":
                        with gzip.open(temp) as stream:
                            while stream.read(1 << 20):
                                pass
                    temp.replace(path)
                finally:
                    temp.unlink(missing_ok=True)
            return
        except (OSError, EOFError):
            if attempt == 4:
                raise
            time.sleep(2 ** (attempt + 1))


def unpack(source, dest, codes):
    dest.mkdir(parents=True, exist_ok=True)
    remaining = set(codes)
    current, buf = "", bytearray()
    with gzip.open(source, "rb") as f:
        for line in f:
            if line.startswith(b"data_") and re.fullmatch(rb"data_[a-zA-Z0-9]{1,5}\s*", line):
                if buf:
                    (dest / f"{current}.cif").write_bytes(bytes(buf).rstrip() + b"\n")
                    remaining.remove(current)
                    buf.clear()
                    if not remaining:
                        return
                current = line.strip()[5:].decode().upper()
            if current in remaining:
                buf.extend(line)
    if buf:
        (dest / f"{current}.cif").write_bytes(bytes(buf).rstrip() + b"\n")
        remaining.remove(current)
    require(not remaining, f"Missing CCD definitions {sorted(remaining)[:10]}")


def fetch(rows, dest, workers=5, dictionary=None, *, offline=False, registry=None):
    entries = index(rows, "pdb")
    require(1 <= workers <= 8, "Use one to eight network workers")

    def entry(r):
        p = r["pdb"]
        require(re.fullmatch("[A-Z0-9]{4}", p), "Invalid PDB identifier")
        path = dest / "structures" / f"{p}.cif.gz"
        if offline:
            require(path.is_file(), f"Missing local structure {p}")
        # A gzip timestamp change need not invalidate the underlying deposition.
        request(PDB_URL.format(p), path, None if "mmcif_sha256" in r else r.get("source_sha256"))
        if "mmcif_sha256" in r:
            with gzip.open(path) as reader:
                require(
                    sha256(reader.read()).hexdigest() == r["mmcif_sha256"],
                    f"Changed PDB structure {p}. Supply the registered snapshot.",
                )
        return {"pdb": p, "source_sha256": digest(path)}

    sources = []
    with ThreadPoolExecutor(workers) as pool:
        for r in pool.map(entry, entries.values()):
            sources.append(r)
            if len(sources) % 100 == 0:
                print(f"Retrieved {len(sources)}/{len(rows)} entries", flush=True)
    write_rows((registry or dest) / "sources.jsonl.gz", sources)
    codes = {r["ccd"] for r in rows}
    require(all(re.fullmatch("[A-Z0-9]{1,5}", c) for c in codes), "Invalid component code")
    missing = {c for c in codes if not (dest / "components" / (c + ".cif")).is_file()}
    if missing:
        if dictionary is None:
            dictionary = dest / "components.cif.gz"
            if offline:
                require(dictionary.is_file(), "Missing local CCD dictionary")
            request(CCD_URL, dictionary)
        unpack(dictionary, dest / "components", missing)
    for r in rows:
        if "ccd_sha256" in r:
            require(
                digest(dest / "components" / (r["ccd"] + ".cif")) == r["ccd_sha256"],
                f"Changed CCD {r['ccd']}",
            )
    print(f"Verified {len(sources)} structures and {len(set(r['ccd'] for r in rows))} components")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--dictionary", type=Path)
    p.add_argument("--registry", type=Path)
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    fetch(list(records(a.inventory)), a.output, a.workers, a.dictionary, registry=a.registry)
