"""Compare the default superset scan with the Figure 2 test mode.

Each (case, mode) runs in a fresh process with a time limit, so a slow case
cannot stall the run and every timing starts cold. Results are appended as
JSON lines. Example:

    python benchmarks/compare_breaking_configurations.py \
        benchmarks/data/corpus.json --timeout 300 \
        --output benchmarks/results/breaking_configurations.jsonl
"""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

WORKER = r"""
import json, sys, time
from projectmir import find_largest_rectangle, profile_combined_rectangle_search
vertices, paper = json.loads(sys.argv[1]), sys.argv[2] == "paper"
started = time.perf_counter()
try:
    result = find_largest_rectangle(vertices, paper_breaking_configurations=paper)
    print(json.dumps({"status": "solved", "seconds": time.perf_counter() - started,
                      "area": result.area, "type": str(result.rectangle_type.value),
                      "orientation_degrees": result.orientation_degrees}))
except ValueError as error:
    print(json.dumps({"status": "rejected", "seconds": time.perf_counter() - started,
                      "error": str(error)}))
"""


def run(vertices, mode: str, timeout: float) -> dict:
    started = time.perf_counter()
    try:
        completed = subprocess.run(
            [sys.executable, "-c", WORKER, json.dumps(vertices), mode],
            capture_output=True, text=True, timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "seconds": time.perf_counter() - started}
    if completed.returncode != 0:
        return {"status": "error", "seconds": time.perf_counter() - started,
                "stderr": completed.stderr[-2000:]}
    return json.loads(completed.stdout.strip().splitlines()[-1])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("corpus", nargs="+", type=Path, help="JSON files with a 'cases' list")
    parser.add_argument("--timeout", type=float, default=300.0)
    parser.add_argument("--max-vertices", type=int, default=12)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("a", encoding="utf-8") as out:
        out.write(json.dumps({"meta": {"python": sys.version, "platform": platform.platform(),
                                       "timeout": args.timeout, "started": time.time()}}) + "\n")
        for corpus in args.corpus:
            for case in json.loads(corpus.read_text(encoding="utf-8"))["cases"]:
                if len(case["vertices"]) > args.max_vertices:
                    continue
                for mode in ("superset", "paper"):
                    record = {"case": case["id"], "n": len(case["vertices"]), "mode": mode,
                              **run(case["vertices"], mode, args.timeout)}
                    out.write(json.dumps(record) + "\n")
                    out.flush()
                    print(record["case"], mode, record["status"],
                          f"{record['seconds']:.2f}s", record.get("area", ""), flush=True)


if __name__ == "__main__":
    main()
