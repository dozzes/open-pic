#!/usr/bin/env python3
"""Run one verification case, several of them, or every case of a directory.

  python tools/run_verification.py                                   every case of sim/tasks/04_VERIFICATION
  python tools/run_verification.py ION_ACOUSTIC                      one case by name
  python tools/run_verification.py "SHOCK_*" ION_ACOUSTIC            name patterns, several cases
  python tools/run_verification.py sim/tasks/04_VERIFICATION         every case below a directory
  python tools/run_verification.py path/to/CASE/main.lua             one case by its script
  python tools/run_verification.py --list sim/tasks                  show what would run

A verification case is a main.lua that gives a verdict through sim/lib/verify.lua,
itself or in a sim/lib module it loads. Other scripts of a directory are skipped.

Each case runs in <runs>/<CASE> (default build/tests/verification, the directory
CTest uses, so tools/make_verification_page.py reads the results from there). The
engine output goes to out.log, the checks to verification_result.txt.

Exit code: 0 all passed, 1 some failed, 2 nothing to run or wrong arguments.
"""

import argparse
import concurrent.futures
import fnmatch
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TASKS_DIR = ROOT / "sim" / "tasks"
LIB_DIR = ROOT / "sim" / "lib"

RE_REQUIRE = re.compile(r"""require\s*\(?\s*["']([\w.]+)["']""")
RE_VERDICT = re.compile(r"\bverify\.(?:start|at_last_step|finish)\b")


def gives_verdict(script, seen=None):
    """True when the script, or a sim/lib module it loads, uses verify to give a verdict."""
    seen = set() if seen is None else seen
    seen.add(script)
    text = script.read_text(encoding="utf-8", errors="replace")
    if RE_VERDICT.search(text):
        return True
    modules = [LIB_DIR / (name.replace(".", "/") + ".lua") for name in RE_REQUIRE.findall(text)]
    return any(gives_verdict(m, seen) for m in modules
               if m.name != "verify.lua" and m not in seen and m.is_file())


def find_scripts(target):
    """The main.lua files of a path (script, case or directory) or of a case name pattern."""
    path = Path(target)
    if not path.exists():
        path = ROOT / target
    if path.is_file():
        return [path.resolve()]
    if path.is_dir():
        return sorted(p.resolve() for p in path.rglob("main.lua"))
    return sorted(p.resolve() for p in TASKS_DIR.rglob("main.lua")
                  if fnmatch.fnmatch(p.parent.name.upper(), target.upper()))


def find_exe():
    """The most recently built optimised executable of the build directory."""
    found = [ROOT / "build" / "bin" / sub / name
             for sub in ("Release", "RelWithDebInfo", "") for name in ("open-pic.exe", "open-pic")]
    found = [p for p in found if p.is_file()]
    return max(found, key=lambda p: p.stat().st_mtime) if found else None


def run_case(exe, script, runs, env, timeout):
    """Run one case -> (passed, seconds, lines to show)."""
    work = runs / script.parent.name
    work.mkdir(parents=True, exist_ok=True)
    result = work / "verification_result.txt"
    result.unlink(missing_ok=True)      # an old verdict must not count for this run
    for f in work.glob("series_*.csv"):
        f.unlink()

    start = time.monotonic()
    with (work / "out.log").open("wb") as log:
        try:
            code = subprocess.run([str(exe), str(script)], cwd=work, env=env, timeout=timeout,
                                  stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT).returncode
        except subprocess.TimeoutExpired:
            code = None
    seconds = time.monotonic() - start

    lines = result.read_text(encoding="utf-8", errors="replace").splitlines() if result.exists() else []
    passed = code == 0 and any(s.startswith("VERIFICATION PASSED") for s in lines)
    if passed:
        return True, seconds, []
    show = [s for s in lines if s.startswith("FAIL")]
    if code is None:
        show.append(f"stopped after {timeout} s")
    elif not lines:
        show.append(f"no verdict, exit code {code}")
    show.append(f"see {work / 'out.log'}")
    return False, seconds, show


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", nargs="*", default=[str(TASKS_DIR / "04_VERIFICATION")], metavar="case|directory",
                    help="case name or pattern, main.lua, case directory, or a directory of cases")
    ap.add_argument("--list", action="store_true", help="show the selected cases and stop")
    ap.add_argument("--exe", type=Path, help="open-pic executable (default: the newest one in build/bin)")
    ap.add_argument("--runs", type=Path, default=ROOT / "build" / "tests" / "verification",
                    help="directory for the working directories (default: build/tests/verification)")
    ap.add_argument("-j", "--jobs", type=int, default=4, help="cases run at the same time (default: 4)")
    ap.add_argument("--timeout", type=float, help="stop a case after this many seconds (default: no limit)")
    args = ap.parse_args()
    if args.jobs < 1:
        ap.error("--jobs must be at least 1")

    scripts = []
    for target in args.targets:
        found = find_scripts(target)
        cases = [s for s in found if gives_verdict(s)]
        if not cases:
            ap.error(f"{target}: " + ("no verification cases there" if found else "no such case or directory"))
        if len(found) > len(cases):
            print(f"{target}: scripts without a verdict skipped: {len(found) - len(cases)}")
        scripts += [s for s in cases if s not in scripts]

    names = [s.parent.name for s in scripts]
    twice = sorted({n for n in names if names.count(n) > 1})
    if twice:
        ap.error("cases with the same name would share a working directory: " + ", ".join(twice))

    if args.list:
        print("\n".join(names))
        return 0

    exe = args.exe or find_exe()
    if exe is None or not exe.is_file():
        ap.error(f"executable not found: {exe or ROOT / 'build' / 'bin'}; build open-pic or pass --exe")

    jobs = min(args.jobs, len(scripts))
    env = dict(os.environ, OPIC_NO_PAUSE="1")
    env.pop("OPIC_MAX_STEPS", None)     # a shortened run has no meaningful verdict
    env.setdefault("OMP_NUM_THREADS", str(max(1, (os.cpu_count() or 1) // jobs)))
    print(f"cases: {len(scripts)}, {jobs} at a time, {env['OMP_NUM_THREADS']} threads each\n"
          f"executable: {exe.resolve()}\nresults:    {args.runs.resolve()}\n", flush=True)

    failed = []
    pool = concurrent.futures.ThreadPoolExecutor(jobs)
    try:
        futures = {pool.submit(run_case, exe.resolve(), s, args.runs.resolve(), env, args.timeout): s.parent.name
                   for s in scripts}
        for future in concurrent.futures.as_completed(futures):
            passed, seconds, show = future.result()
            print(f"{'passed' if passed else 'FAILED'}  {futures[future]:<28} {seconds:7.1f} s", flush=True)
            for line in show:
                print("          " + line, flush=True)
            if not passed:
                failed.append(futures[future])
    finally:
        pool.shutdown(cancel_futures=True)      # after Ctrl+C do not start the remaining cases

    print(f"\n{len(scripts) - len(failed)} of {len(scripts)} passed")
    if failed:
        print("failed: " + ", ".join(sorted(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.stdout.reconfigure(errors="replace")
    sys.exit(main())
