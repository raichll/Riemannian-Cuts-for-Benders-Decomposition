"""Check the archived outcomes against the data, launch manifest and summaries. No solver needed."""
import csv
import json
from collections import Counter
from functools import cache
from math import isclose
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
CLASSES = {"NetExp": 30, "FLACP": 12, "NDR": 45, "p-median": 40, "MIPLIB": 30}
METHODS = {"C": 89, "CW": 94, "MW": 95, "MIS": 68, "Lp": 96, "RC": 112}


def check(condition, detail):
    if not condition:
        raise ValueError(str(detail))


def keyed(rows, *columns):
    index = {}
    for row in rows:
        key = tuple(row[c] for c in columns)
        check(key not in index, ("duplicate", key))
        index[key] = row
    return index


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def close(x, y):
    return isclose(float(x), float(y), rel_tol=1e-12, abs_tol=1e-10)


@cache
def model_name(path):
    return json.loads((ROOT / path).read_bytes())["name"]


def main():
    data = keyed(rows("Data/index.csv"), "family", "instance")
    check(Counter(f for f, i in data) == CLASSES, "class sizes")
    keys = ("family", "instance", "method")
    jobs = keyed(json.loads((ROOT / "Code/Settings/runs.json").read_bytes()), *keys)
    results = keyed(rows("Results/instances.csv"), *keys)
    summary = keyed(rows("Results/summary.csv"), "family", "method")
    check(results.keys() == jobs.keys() == {(f, i, m) for f, i in data for m in METHODS}, "run coverage")
    check(summary.keys() == {(f, m) for f in CLASSES for m in METHODS}, "summary coverage")
    project = ROOT / "Code/RiemannianCuts.csproj"
    tree = ElementTree.parse(project)
    profiles = {node.text.split(";")[1] for node in tree.iter("DefineConstants")}
    check(profiles == {j["project"] for j in jobs.values()}, "build profile coverage")
    for node in tree.iter("Compile"):
        path = project.parent / node.get("Include")
        check(path.is_file(), path)
    for m in ("C", "CW", "MW", "MIS"):
        path = ROOT / "Code/Settings/p-median" / (m + ".json")
        check(path.is_file(), path)

    for k, r in results.items():
        f, i, m = k
        j = jobs[k]
        check(j["project"] == r["project"] and j["args"].count("3600") == 1, k)
        raw = data[f, i]["original_input"]
        check((ROOT / raw).is_file(), raw)
        for v in j["args"]:
            if v.startswith("@"):
                path = ROOT / v[1:]
                check(path.exists(), path)
                if path.is_dir() and v.startswith("@Code/Settings/"):
                    check((path / (m + ".json")).is_file(), (m, path))
        if j["args"][0] == "tree":
            check(j["args"][2] == "@Data" and j["env"]["DBD_TEST_INSTANCE"] == i, k)
            check(raw == f"Data/{j['args'][1]}/{i}", k)
        elif f in ("FLACP", "NDR"):
            check("@" + raw in j["args"], k)
        else:
            model = next(v[1:] for v in j["args"] if "/prepared/" in v)
            check(model_name(model) == i, k)

        check(r["solution_file"] == f"Results/solutions/{f}/{i}/{m}.json", k)
        s = json.loads((ROOT / r["solution_file"]).read_bytes())
        check(s["ValidationStatus"] == r["validation_status"], k)
        check(close(s["Time"], r["seconds"]) and int(r["cuts"]) >= 0, k)
        check(int(s["HitTimeLimit"]) == int(r["hit_time_limit"]) == 1 - int(r["solved"]), k)
        if s["ValidationStatus"] == "NoIncumbent":
            check(not any(r[c] for c in ("terminal_gap_pct", "paper_reported_gap_pct", "objective", "best_bound")), k)
            check(r["solved"] == "0", k)
        else:
            check(s["ValidationStatus"] == "Validated", k)
            check(close(s["Objective"], r["objective"]) and close(s["Bound"], r["best_bound"]), k)
            check(close(100 * s["Gap"], r["terminal_gap_pct"]), k)
            reported = "0.1" if r["solved"] == "1" else r["terminal_gap_pct"]
            check(close(reported, r["paper_reported_gap_pct"]), k)

    for (f, m), row in summary.items():
        block = [r for (family, i, method), r in results.items() if family == f and method == m]
        counts = {"instances": len(block), "solved": sum(int(r["solved"]) for r in block),
                  "hit_time_limit": sum(int(r["hit_time_limit"]) for r in block),
                  "no_incumbent": sum(r["validation_status"] == "NoIncumbent" for r in block),
                  "terminal_gap_count": sum(bool(r["terminal_gap_pct"]) for r in block)}
        for col, count in counts.items():
            check(int(row[col]) == count, (f, m, col))
        for col in ("seconds", "cuts", "terminal_gap_pct", "paper_reported_gap_pct"):
            average = mean(float(r[col]) for r in block if r[col])
            check(close(row["mean_" + col], average), (f, m, col))

    for method, expected in METHODS.items():
        group = [r for r in results.values() if r["method"] == method]
        solved = sum(int(r["solved"]) for r in group)
        check(solved == expected, method)
        print(f"{method:4} {solved:3}/{len(data)} solved; mean time {mean(float(r['seconds']) for r in group):.2f} s")
    print(f"Verified {len(data)} instances, {len(jobs)} jobs and outcomes, {len(summary)} summaries.")


if __name__ == "__main__":
    main()
