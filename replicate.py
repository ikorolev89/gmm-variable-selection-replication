#!/usr/bin/env python3
"""Reproduce the tables, figure, and numerical comparisons in the paper."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("quick", "pilot", "full"),
                        help="archived summaries, 25-draw test, or 10,000-draw replication")
    parser.add_argument("--workers", type=int, default=2, choices=range(1, 5),
                        help="number of independent streams to run at once (Windows uses one)")
    parser.add_argument("--pdf", action="store_true", help="typeset results with latexmk and pdfLaTeX")
    args = parser.parse_args()
    if args.mode == "pilot" and args.pdf:
        parser.error("The pilot does not report paper estimates. Use quick or full with --pdf.")
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        parser.error("Disable Python optimization to keep validation checks enabled.")
    os.chdir(ROOT)
    if args.mode != "quick" and not shutil.which("Rscript"):
        parser.error("Install R and make Rscript available on PATH.")
    if args.pdf and not shutil.which("latexmk"):
        parser.error("Install latexmk to use --pdf, or omit the flag.")
    start = time.perf_counter()
    output = Path("output")
    output.mkdir(exist_ok=True)
    # New staging directory on each run. A failed run cannot replace an earlier
    # validated result, and old estimates cannot serve as simulation inputs.
    work = Path(tempfile.mkdtemp(prefix=args.mode + "-", dir=str(output.resolve()))).relative_to(ROOT)
    log = work / "run.log"
    runs = []
    environment = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    lib = ROOT / ".r-library"
    if lib.is_dir():
        environment["R_LIBS"] = os.pathsep.join(filter(None, [str(lib), os.getenv("R_LIBS")]))
    meta = dict(mode=args.mode, start_utc=datetime.now(timezone.utc).isoformat(),
                Python=platform.python_version(), OS=platform.system(), commands=runs)

    def run(*command, cwd=Path(".")):
        before = time.perf_counter()
        cmd = list(map(str, command))
        print("Running", " ".join(cmd), flush=True)
        with log.open("a", encoding="utf-8") as stream:
            print("Running", " ".join(cmd), file=stream, flush=True)
            job = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, errors="replace", env=environment)
            for line in job.stdout:
                stream.write(line)
                stream.flush()
                if cmd[0] != "latexmk":
                    print(line, end="", flush=True)
            rc = job.wait()
        if rc:
            raise SystemExit(f"Command failed ({rc}). Review {log} and the files in {work}.")
        runs.append(dict(command=cmd, seconds=round(time.perf_counter()-before, 3)))

    source = Path("reference")
    if args.mode != "quick":
        n = 25 if args.mode == "pilot" else 10000
        run("Rscript", "--vanilla", "R/simulate.R", work, n, args.workers)
        run("Rscript", "--vanilla", "R/grid.R", work, n, args.workers)
        run("Rscript", "--vanilla", "R/summarize.R", work, n)
        source = work / "summary"
        meta["draws_per_design_and_size"] = n
    if args.mode != "pilot":
        for script in ("tables", "grids", "figure"):
            run(sys.executable, f"scripts/{script}.py", source, work / "tables")
        run(sys.executable, "scripts/claims.py", source, work)
        run(sys.executable, "scripts/verify.py", work, *([source] if args.mode == "full" else []))
        if args.pdf:
            shutil.copyfile("scripts/results.tex", work / "results.tex")
            run("latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error",
                "-outdir=tex-build", "results.tex", cwd=work)
            shutil.copyfile(work / "tex-build/results.pdf", work / "results.pdf")
    meta["elapsed_seconds"] = round(time.perf_counter()-start, 2)
    (work / "run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    target = output / args.mode
    if target.exists():
        # Keep any earlier output, including files added by a researcher.
        previous = output / ("previous-" + work.name)
        target.rename(previous)
        print("Previous results preserved in", previous)
    work.rename(target)
    print(f"Completed {args.mode} in {meta['elapsed_seconds']} seconds. Results in {target}/")


if __name__ == "__main__":
    main()
