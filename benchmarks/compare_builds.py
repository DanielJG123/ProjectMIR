"""A/B-compare two builds of the projectmir package on a corpus.

Each (case, build) runs in a fresh process with a time limit. The builds
alternate within each case (order swapped on every repetition), so slow drift
in machine state affects both equally. Results are appended as JSON lines.
Example:

    python benchmarks/compare_builds.py benchmarks/data/corpus.json \
        --build old=path/to/old/parent --build new=src --repeats 1 \
        --output benchmarks/results/compare_builds.jsonl
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

WORKER = r"""
import json, sys, time
from projectmir import find_largest_rectangle
vertices = json.loads(sys.argv[1])
started = time.perf_counter()
try:
    r = find_largest_rectangle(vertices)
    print(json.dumps({"status": "solved", "seconds": time.perf_counter() - started,
                      "area": r.area, "type": str(r.rectangle_type.value),
                      "orientation": r.orientation,
                      "corners": [list(c) for c in r.geometry.exterior.coords]}))
except ValueError as error:
    print(json.dumps({"status": "rejected", "seconds": time.perf_counter() - started,
                      "error": str(error)}))
"""


def run(vertices, path: str, timeout: float) -> dict:
    env = dict(os.environ, PYTHONPATH=path)
    started = time.perf_counter()
    try:
        done = subprocess.run([sys.executable, "-c", WORKER, json.dumps(vertices)],
                              capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "seconds": time.perf_counter() - started}
    if done.returncode != 0:
        return {"status": "error", "seconds": time.perf_counter() - started,
                "stderr": done.stderr[-2000:]}
    return json.loads(done.stdout.strip().splitlines()[-1])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("corpus", nargs="+", type=Path)
    parser.add_argument("--build", action="append", required=True,
                        help="NAME=PYTHONPATH; give exactly two")
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--timeout", type=float, default=600.0)
    parser.add_argument("--max-vertices", type=int, default=12)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    builds = [tuple(b.split("=", 1)) for b in args.build]
    if len(builds) != 2:
        parser.error("give exactly two --build options")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("a", encoding="utf-8") as out:
        out.write(json.dumps({"meta": {"python": sys.version, "platform": platform.platform(),
                                       "builds": dict(builds), "timeout": args.timeout,
                                       "started": time.time()}}) + "\n")
        for corpus in args.corpus:
            for case in json.loads(corpus.read_text(encoding="utf-8"))["cases"]:
                if len(case["vertices"]) > args.max_vertices:
                    continue
                for repeat in range(args.repeats):
                    order = builds if repeat % 2 == 0 else builds[::-1]
                    for name, path in order:
                        record = {"case": case["id"], "n": len(case["vertices"]), "build": name,
                                  "repeat": repeat, **run(case["vertices"], path, args.timeout)}
                        out.write(json.dumps(record) + "\n")
                        out.flush()
                        print(record["case"], name, record["status"],
                              f"{record['seconds']:.2f}s", record.get("area", ""), flush=True)


if __name__ == "__main__":
    main()
