#!/usr/bin/env python3
"""usage: python3 batch_compare.py [--out DIR] [--plip-args="--dnareceptor"] 1ane 1j2x ...

For each PDB ID, runs the PDB route and the mmCIF route (--fetch-cif) as
compare_routes.py -i does, then classifies the entry:
  clean     no differing contacts
  conect    differences vanish when CONECT records are removed from the PDB
  partial   fewer differences without CONECT, but not zero
  other     differences remain unchanged: look at them by hand
  error     a route failed or produced no report
"""
import argparse
import contextlib
import io
import os
import subprocess
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_routes as cr  # noqa: E402


def quiet_compare(cif_dir, pdb_dir):
    """Run cr.compare without printing; return (ndiff, text)."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        n = cr.compare(cif_dir, pdb_dir, quiet=True)
    return n, buf.getvalue()


def run_noconect(entry, base, pdb_dir, extra):
    """Run PLIP on the PDB without CONECT records; return the report dir."""
    src = os.path.join(pdb_dir, f"{entry}.pdb")
    if not os.path.exists(src):
        raise RuntimeError(f"downloaded PDB not found: {src}")
    stripped = os.path.join(base, f"{entry}_noconect.pdb")
    with open(src) as f, open(stripped, "w") as g:
        g.writelines(l for l in f if not l.startswith("CONECT"))
    outdir = os.path.join(base, "pdb_noconect")
    os.makedirs(outdir, exist_ok=True)
    cmd = [sys.executable, "-m", "plip.plipcmd", "-f", stripped, "-x",
           "-o", outdir] + extra
    proc = subprocess.run(cmd, env=dict(os.environ, PYTHONHASHSEED="0"),
                          capture_output=True, text=True)
    with open(os.path.join(outdir, "run.log"), "w") as h:
        h.write(" ".join(cmd) + "\n" + proc.stdout + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"noconect run failed (see {outdir}/run.log)")
    return outdir


def classify(entry, out, extra):
    base = os.path.join(out, entry)
    dirs = {}
    for route, fetch in (("cif", True), ("pdb", False)):
        d = os.path.join(base, route)
        code, log = cr.run_route(entry, d, fetch, extra)
        dirs[route] = d
        if code != 0:
            last = [l for l in log.splitlines() if l.strip()][-1:]
            return "error", f"{route} route failed: {last}"
    try:
        n, _ = quiet_compare(dirs["cif"], dirs["pdb"])
    except RuntimeError as exc:
        return "error", str(exc)
    if n == 0:
        return "clean", "0 differing contacts"
    try:
        nc_dir = run_noconect(entry, base, dirs["pdb"], extra)
        n2, _ = quiet_compare(dirs["cif"], nc_dir)
    except RuntimeError as exc:
        return "error", f"{n} diffs; noconect step: {exc}"
    detail = f"{n} diffs, {n2} without CONECT"
    if n2 == 0:
        return "conect", detail
    return ("partial" if n2 < n else "other"), detail


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="+")
    ap.add_argument("--out", default="/tmp/route_batch")
    ap.add_argument("--plip-args", default="",
                    help='use the = form: --plip-args="--dnareceptor"')
    args = ap.parse_args()
    extra = args.plip_args.split()
    tally = Counter()
    for entry in args.ids:
        entry = entry.lower()
        try:
            label, detail = classify(entry, args.out, extra)
        except Exception as exc:  # keep the batch going
            label, detail = "error", repr(exc)
        tally[label] += 1
        print(f"{entry}: {label}  ({detail})", flush=True)
    print("entries:", dict(tally))


if __name__ == "__main__":
    main()

