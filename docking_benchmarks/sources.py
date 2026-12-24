"""Check dataset archives and optionally download missing public source files."""

import argparse
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .fingerprints import ORIGINAL
from .run import digest

PANELS = {
    "astex": ("astex_diverse_set.tar.gz", "astex_non_native_set.tar.gz"),
    "posebusters": ("posebusters_paper_data.zip",),
    "ccd": ("components-20250101.cif.gz",),
    "posex": ("posex_set.zip", "posex_cif.zip"),
    "wierbowski": ("ds_cd_input_pairs.txt", "cd_not_training.txt", "crossdocked_ds_data.tar.gz"),
}


def ensure(path, spec, *, fetch=False):
    """Never overwrite a local archive. Only install files that match the pinned digest."""
    def verify(candidate):
        actual = digest(candidate)
        if actual != spec["sha256"]:
            raise ValueError(f"{path}: expected {spec['sha256']}, found {actual}")

    if path.exists():
        verify(path)
        return
    if spec.get("manual"):
        raise ValueError(f"Obtain {path.name} from {spec['url']} under the provider's terms")
    if not fetch:
        raise ValueError(f"Missing {path}. Use --fetch to download it.")
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as temp:
        downloaded = Path(temp) / path.name
        subprocess.run(["curl", "--fail", "--location", "--proto", "=https", "--proto-redir", "=https",
                        "--retry", "3", "--silent", "--show-error", "--connect-timeout", "30",
                        "--speed-limit", "1024", "--speed-time", "120", "--output", downloaded, spec["url"]], check=True)
        verify(downloaded)
        path.hardlink_to(downloaded)


def catalog():
    specs = json.loads((ORIGINAL / "sources.json").read_text())["source_files"]
    extra = json.loads((ORIGINAL.parent / "companions/sources.json").read_text())
    if extra.keys() & specs.keys():
        raise ValueError("Duplicate source registration")
    return {**specs, **extra}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", nargs="+", choices=PANELS)
    parser.add_argument("--directory", type=Path, default=Path("sources"))
    parser.add_argument("--fetch", action="store_true", help="Download missing public files via curl")
    args = parser.parse_args()
    specs = catalog()
    errors = []
    for panel in dict.fromkeys(args.panels):
        for name in PANELS[panel]:
            try:
                ensure(args.directory / name, specs[name], fetch=args.fetch)
                print(f"Verified {name}", flush=True)
            except (ValueError, OSError, subprocess.CalledProcessError) as exc:
                errors.append(str(exc))
    if errors:
        parser.exit(1, "\n".join(errors) + "\n")


if __name__ == "__main__":
    main()
