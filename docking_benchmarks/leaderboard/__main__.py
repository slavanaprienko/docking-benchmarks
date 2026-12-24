"""Build or check the benchmark leaderboards."""

import argparse
from pathlib import Path

from .integrity import verify
from .model import Leaderboard, REGISTRY, ROOT
from .matched import published
from .report import generate, headline


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="Repository root containing registered evidence")
    parser.add_argument("--registry", type=Path, default=REGISTRY, help="Registry path relative to the repository root")
    parser.add_argument("--output", type=Path, help="Directory for generated Markdown (defaults to results)")
    parser.add_argument("--check", action="store_true", help="Validate evidence and check that generated files are current")
    args = parser.parse_args()
    output = args.output or args.root / "results"
    board = Leaderboard(args.root, args.registry)
    verify(board)
    current = published(board)
    documents = generate(board, current)
    if not args.output:
        readme = args.root / "README.md"
        start, end = "<!-- BEGIN RESULTS -->", "<!-- END RESULTS -->"
        text = readme.read_text()
        if text.count(start) != 1 or text.count(end) != 1 or text.index(start) >= text.index(end):
            parser.error("README needs one results section")
        prefix, suffix = text.split(start)[0], text.split(end)[1]
        block = headline(current)
        documents["../README.md"] = f"{prefix}{start}\n{block}\n{end}{suffix}"
    if args.check:
        stale = [name for name, content in documents.items() if not (output / name).is_file() or (output / name).read_text() != content]
        if stale:
            parser.exit(1, "Outdated benchmark tables: " + ", ".join(stale) + "\n")
        print("Benchmark evidence and generated tables are current.")
    else:
        output.mkdir(parents=True, exist_ok=True)
        for name, content in documents.items():
            (output / name).write_text(content)
            print(output / name)


if __name__ == "__main__":
    main()
