"""Build a joint index without pooling hardware, feedback rules or cohorts."""
import argparse
import csv
import io
import json
import math
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
COMPARISON = TABLES / "comparison.csv"
LOCAL = ("Full APP", "D-APP", "AGP", "D-AGP")
REMOTE = {"Full": "Full APP", "Damped": "D-APP", "AGP": "D-AGP"}


def read(name):
    with (TABLES / name).open(newline="") as f:
        return list(csv.DictReader(f))


def check(condition, detail):
    if not condition:
        raise ValueError(f"Result check failed for {detail}")


def summarize(study, feedback, depth, alpha, method, data):
    failures = sum(failed for failed, _ in data)
    total = math.fsum(seconds for _, seconds in data)
    return dict(study=study, feedback=feedback, r=depth, alpha=alpha, method=method,
                blocks=len(data), failures=failures, bler=failures/len(data),
                total_s=round(total, 9), mean_s=round(total/len(data), 12))


def local():
    groups = defaultdict(dict)
    for row in read("fig14_all/blocks.csv"):
        key = int(row["r"]), float(row["alpha"]), row["method"]
        i = int(row["index"])
        check(row["feedback"] == "posterior" and row["matrix_seed"] == "0", key)
        check(i not in groups[key] and key[2] in LOCAL, key)
        failed = int(row["errors"]) > 0
        check(failed == bool(int(row["failed"])), key)
        groups[key][i] = failed, float(row["seconds"])
    saved = read("fig14_all/summary.csv")
    check(len(groups) == len(saved) == 59*4, "local grid")
    for row in saved:
        key = int(row["r"]), float(row["alpha"]), row["method"]
        values = groups.pop(key)
        check(set(values) == set(range(100)), key)
        stats = summarize("mac_fig14_all", "posterior", *key, values.values())
        check(stats["failures"] == int(row["failures"]), key)
        check(stats["bler"] == float(row["bler"]), key)
        check(math.isclose(stats["total_s"], float(row["total_s"]), abs_tol=1e-8), key)
        yield stats


def remote():
    groups = defaultdict(list)
    blocks = read("remote/waterfall/results/blocks.csv")
    saved = {(round(100*float(b["alpha"])), int(b["block"]), b["method"]): b for b in blocks}
    check(len(blocks) == len(saved) == 4200, "remote blocks")
    with ZipFile(ROOT / "results/checkpoints/remote/waterfall/raw.zip") as archive:
        check(len(archive.namelist()) == 1400, "remote raw count")
        for a in range(105, 136, 5):
            for i in range(200):
                trial = json.loads(archive.read(f"{a}_{i:05}.json"))
                check(trial["seed"] == [7160453, a, i] and trial["unit"] == i
                      and trial["alpha"] == a/100, (a, i))
                runs = trial["runs"]
                check(runs["Full"][0] == runs["Damped"][0], (a, i))
                for label in REMOTE:
                    key = a, i, label
                    trajectory = runs[label]
                    final = trajectory[-1]
                    check(1 <= len(trajectory) <= 20, key)
                    check(len(trajectory) == 20 or final["parity"], key)
                    check(not any(t["parity"] for t in trajectory[:-1]), key)
                    for t in trajectory:
                        check(1 <= t["it"] <= 20 and (t["parity"] or t["it"] == 20), key)
                        check(math.isclose(t["seconds"], t["prep"]+t["app"]+t["ldpc"]), key)
                    failed = final["errors"] > 0
                    seconds = math.fsum(t["seconds"] for t in trajectory)
                    b = saved[key]
                    check(len(trajectory) == int(b["rounds"]) and failed == int(b["failed"]), key)
                    check(math.isclose(seconds, float(b["seconds"])), key)
                    check((failed and final["parity"]) == int(b["undetected"]), key)
                    groups[a/100, label].append((failed, seconds))
    for row in read("remote/waterfall/results/summary.csv"):
        if row["alpha"] == "pooled":
            continue
        key = float(row["alpha"]), row["method"]
        stats = summarize("linux_waterfall", "extrinsic", 100, key[0],
                          REMOTE[key[1]], groups.pop(key))
        check(stats["blocks"] == int(row["n"]) and stats["failures"] == int(row["errors"]), key)
        check(math.isclose(stats["mean_s"], float(row["mean_s"])), key)
        yield stats
    check(not groups, "remote summary coverage")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate comparison.csv.")
    args = parser.parse_args()
    rows = [*local(), *remote()]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.write:
        COMPARISON.write_text(buf.getvalue())
    else:
        check(COMPARISON.read_text() == buf.getvalue(), COMPARISON)
    print(f"Verified 23,600 local outcomes, 4,200 remote outcomes and {len(rows)} condition rows.")


if __name__ == "__main__":
    main()
