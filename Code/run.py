"""Build a paper profile or run one recorded instance/method. No third-party Python packages."""
import argparse
from datetime import datetime
import json
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"


def build(tag, env):
    print("Building", tag, flush=True)
    project = ROOT / "Code" / "RiemannianCuts.csproj"
    folder = WORK / "build" / tag
    output = folder / "out"
    subprocess.run(["dotnet", "build", str(project), "-c", "Release", "--artifacts-path",
                    str(folder), "-o", str(output), "-p:CplexBin=" + env["CPLEX_BIN"],
                    "-p:Profile=" + tag, "-p:DebugType=None", "-p:DebugSymbols=false",
                    "-p:NuGetAudit=false", "--nologo", "--verbosity", "quiet"],
                   env=env, check=True)
    return output / "DBD.dll"


def launch(job, smoke, env):
    dll = build(job["project"], env)
    tag = "_".join(job[k] for k in ("family", "instance", "method"))
    path = WORK / ("smoke" if smoke else "runs") / (tag + datetime.now().strftime("_%Y%m%d_%H%M%S_%f"))
    path.mkdir(parents=True)
    (path / "nodes").mkdir()
    print("Output:", path, flush=True)

    def expand(v):
        if v == "$OUT":
            return str(path)
        if v == "3600" and smoke:
            strict = {"MIPLIB_Baselines", "MIPLIB_MIS", "NetExp_Baselines", "PMedian_Baselines"}
            return "10" if job["project"] in strict else "3"
        return str(ROOT / v[1:]) if v.startswith("@") else v

    env.update(DBD_AUDIT_DIR=str(path), DBD_NODE_DIR=str(path / "nodes"), DBD_AUDIT_DETAIL="1",
               DBD_AUDIT_GEN=job["metric"], DBD_AUDIT_RANK=job["metric"], DBD_PARAM_PROFILE="paper",
               DBD_STOP_POLICY=job["stop"], OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1")
    env.update({k: expand(v) for k, v in job["env"].items()})
    cmd = ["dotnet", str(dll), *map(expand, job["args"])]
    with (path / "stdout.log").open("wb") as log:
        subprocess.run(cmd, cwd=path, env=env, stdout=log, stderr=subprocess.STDOUT,
                       check=True, timeout=180 if smoke else 4500)
    if (path / "failure.json").exists():
        raise RuntimeError((path / "failure.json").read_text(encoding="utf-8-sig"))
    result = json.loads((path / "solution.json").read_bytes())
    status = result.get("ValidationStatus")
    if status not in {"Validated", "NoIncumbent"}:
        raise RuntimeError(f"Unexpected solver status: {status}")
    print("Status:", status, "(smoke only)" if smoke else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["list", "build", "smoke", "run"])
    keys = ["family", "instance", "method"]
    for key in keys:
        parser.add_argument(key, nargs="?")
    args = parser.parse_args()
    jobs = json.loads((ROOT / "Code/Settings/runs.json").read_bytes())
    selected = [j for j in jobs if all(not getattr(args, k) or
                getattr(args, k).casefold() == j[k].casefold() for k in keys)]
    if not selected:
        parser.error("No matching job. See list for the exact identifiers.")
    if args.action == "list":
        for j in selected:
            print(*(j[k] for k in keys), j["project"])
        return
    if not shutil.which("dotnet"):
        parser.error("Install the x64 .NET 10 SDK.")
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("DBD_")}
    cplex = Path(env.get("CPLEX_BIN", "")).resolve()
    for name in ("ILOG.CPLEX.dll", "ILOG.Concert.dll", "cplex2211.dll"):
        if not (cplex / name).is_file():
            parser.error("Set CPLEX_BIN to the CPLEX 22.1.1 x64 bin directory. Missing " + name)
    env.update(CPLEX_BIN=str(cplex), PATH=str(cplex) + os.pathsep + env["PATH"],
               DOTNET_CLI_TELEMETRY_OPTOUT="1")
    if args.action == "build":
        for tag in sorted({j["project"] for j in selected}):
            build(tag, env)
    elif len(selected) == 1:
        launch(selected[0], args.action == "smoke", env)
    else:
        parser.error("Specify exactly one family, instance and method.")


if __name__ == "__main__":
    main()
