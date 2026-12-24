"""Run a group of paper instances or render both grid tables from saved JSON."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROWS = json.loads((HERE / "tables.json").read_text())
TITLES = {"table1": "Grid searches", "table2": "Grid lower bounds"}


def names(group, additional=False):
    for name, row in ROWS.items():
        if name.endswith("-reordered") or row.get("additional", False) != additional:
            continue
        if name.startswith("harper"):
            key = "hypercube"
        else:
            key = "table2" if "cutoff" in row else "table1"
        if group == key:
            yield name


def run(group, root, cores, data, additional):
    jobs = list(names(group, additional))
    folder = group + "-additional" if additional else group
    if group != "hypercube":
        if data is None:
            raise ValueError("pass --qapdata")
        for name in jobs:
            path = data / (name + ".dat")
            if not path.is_file():
                raise FileNotFoundError(path)
    for name in jobs:
        directory = root / folder / name
        if directory.exists():
            raise FileExistsError(f"use a fresh output directory: {directory}")
    failures = []
    for name in jobs:
        directory = root / folder / name
        cmd = [sys.executable, "-B", HERE / "run.py", name, directory, "--cores", str(cores)]
        if group != "hypercube":
            cmd.extend(["--qapdata", data])
        if subprocess.run(cmd).returncode:
            if not (directory / "result.json").is_file():
                raise ValueError(f"{name} failed without a result")
            failures.append(name)
    if failures:
        raise ValueError("reference mismatch: " + ", ".join(failures))


def render(root, group):
    lines = [r"\begin{table}", r"\centering", r"\caption{" + TITLES[group] + "}",
             r"\small", r"\begin{tabular}{lrrrlrrr}", r"\hline",
             r"Instance & $n$ & $P$ & LB & Status & Lists (s) & Search (s) & Total (s) \\",
             r"\hline"]
    for name in names(group):
        path = root / group / name / "result.json"
        z = json.loads(path.read_text())
        row = ROWS[name]
        bound = group == "table2"
        cutoff = row["cutoff"] if bound else row["upper_bound"] - 1
        if (z["instance"] != name or z["cutoff"] != cutoff or
                z["upper_bound"] != (None if bound else row["upper_bound"])):
            raise ValueError(f"wrong instance or threshold in {path}")
        status = z["status"]
        labels = {"infeasible_below_ub": "no improvement", "lower_bound": "bound",
                  "optimal": "optimal", "time_limit": "time limit"}
        lb = z["lower_bound"]
        if (status not in labels or type(z["n"]) is not int or
                (lb is not None and type(lb) is not int) or
                (status == "time_limit") != (lb is None)):
            raise ValueError(f"invalid result in {path}")
        times = [z[key] for key in ("lists_time", "search_time", "total_time")]
        if not all(math.isfinite(t) and t >= 0 for t in times):
            raise ValueError(f"invalid times in {path}")
        fields = [name, str(z["n"]), str(cutoff), "--" if lb is None else str(lb),
                  labels[status], *(f"{t:.3f}" for t in times)]
        lines.append(" & ".join(fields) + r" \\")
    return "\n".join(lines + [r"\hline", r"\end{tabular}", r"\end{table}", ""])


def main():
    import os
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", choices=[*TITLES, "hypercube"])
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--qapdata", type=Path, default=Path(os.getenv("QAPDATA") or HERE.parent / "data" / "qaplib"))
    parser.add_argument("--cores", type=int)
    parser.add_argument("--additional", action="store_true",
                        help="run the additional instances of the group instead of the paper rows")
    args = parser.parse_args()
    if args.run:
        cores = args.cores if args.cores is not None else (1 if args.run == "hypercube" else 24)
        if cores < 1:
            parser.error("--cores must be positive")
        run(args.run, args.out, cores, args.qapdata, args.additional)
    else:
        groups = [group for group in TITLES if (args.out / group).is_dir()]
        if not groups:
            raise FileNotFoundError(f"no table1 or table2 results under {args.out}")
        tables = {group: render(args.out, group) for group in groups}
        for group, text in tables.items():
            (args.out / (group + ".tex")).write_text(text)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, TypeError, ValueError) as exc:
        sys.exit(str(exc))
