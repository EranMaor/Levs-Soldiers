"""Verify archived inputs and restore the original run directory layout."""
import argparse
import csv
import hashlib
import json
import platform
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "tools/layout.csv"


def inside(parent, name):
    path = (parent / name).resolve()
    if not path.is_relative_to(parent) or path == parent:
        raise ValueError(f"Invalid path {name}")
    return path


def records():
    with MANIFEST.open(newline="") as table:
        yield from csv.DictReader(table)


def prepare(destination=None, *, fresh=False, prebuilt=False):
    """Never merge results into an existing run or write to archived data."""
    seen = set()
    if destination is not None:
        destination = Path(destination).resolve()
        destination.mkdir(parents=True, exist_ok=False)
    # Public builds have a relocatable install name. Only the restored copy
    # uses the new library checksums. Archived measurements keep their hashes.
    library_hashes = {r["work_path"]: r["sha256"] for r in records()
                      if "/kernels" in r["work_path"] and r["work_path"].endswith(".so")}
    archives = {}
    count = 0
    with ExitStack() as stack:
        for row in records():
            name = row["work_path"]
            if name in seen:
                raise ValueError(f"Duplicate target {name}")
            seen.add(name)
            source = inside(ROOT, row["source"])
            if row["zip_member"]:
                if source not in archives:
                    archives[source] = stack.enter_context(ZipFile(source))
                data = archives[source].read(row["zip_member"])
            else:
                data = source.read_bytes()
            if len(data) != int(row["bytes"]) or hashlib.sha256(data).hexdigest() != row["sha256"]:
                raise ValueError(f"Checksum mismatch for {name}")
            if destination is None:
                continue
            target = inside(destination, name)
            target.parent.mkdir(exist_ok=True, parents=True)
            if target.suffix == ".so" and not prebuilt:
                continue
            if fresh and not row["source"].startswith(("code/", "results/inputs/")):
                continue
            if prebuilt and row["source"].startswith("results/protocols/") and b"/kernels" in data:
                for path, digest in json.loads(data).get("inputs", {}).items():
                    if path in library_hashes:
                        data = data.replace(digest.encode(), library_hashes[path].encode())
            with target.open("xb") as out:
                out.write(data)
            count += 1
    print(f"Verified {len(seen):,} archived files.")
    if destination is not None:
        print(f"Prepared {count:,} files in {destination}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify only. Do not create files.")
    parser.add_argument("--fresh", action="store_true", help="Stage code and matrices without past results.")
    parser.add_argument("--prebuilt", action="store_true", help="Include archived Apple silicon libraries.")
    parser.add_argument("--out", type=Path, default=ROOT / "work")
    args = parser.parse_args()
    if args.prebuilt and (platform.system(), platform.machine()) != ("Darwin", "arm64"):
        parser.error("The archived libraries require macOS arm64.")
    if not args.check and args.out.exists():
        parser.error("Directory exists. Give --out a new path to protect previous runs.")
    prepare(None if args.check else args.out, fresh=args.fresh, prebuilt=args.prebuilt)


if __name__ == "__main__":
    main()
