#!/usr/bin/env python3
"""Compare PLIP reports of the mmCIF route and the PDB route.

  compare_routes.py DIR_CIF DIR_PDB            compare two report directories
  compare_routes.py -i 10MH 6Z19 [options]     run both routes per PDB ID
"""
import argparse
import collections
import glob
import os
import subprocess
import sys

import lxml.etree as et

NUC = {"DA", "DC", "DG", "DT", "DU", "A", "C", "G", "U"}
TYPES = ("hydrogen_bond", "hydrophobic_interaction", "salt_bridge",
         "water_bridge", "pi_stack", "pi_cation_interaction",
         "halogen_bond", "metal_complex")
DIST_TAGS = ("dist", "dist_d-a", "dist_a-w", "centdist")


def run_route(pdb_id, outdir, fetch_cif, extra):
    os.makedirs(outdir, exist_ok=True)
    cmd = [sys.executable, "-m", "plip.plipcmd", "-i", pdb_id, "-x", "-o", outdir]
    if fetch_cif:
        cmd.append("--fetch-cif")
    cmd += extra
    env = dict(os.environ, PYTHONHASHSEED="0")
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    log = proc.stdout + proc.stderr
    with open(os.path.join(outdir, "run.log"), "w") as handle:
        handle.write(" ".join(cmd) + "\n" + log)
    return proc.returncode, log


def load(directory, with_sidechain):
    files = glob.glob(os.path.join(directory, "*_report.xml"))
    if len(files) != 1:
        raise RuntimeError(f"{directory}: expected one report, found {files}")
    root = et.parse(files[0]).getroot()
    rows = []
    for site in root.iter("bindingsite"):
        ident = site.find("identifiers")
        label = ":".join(ident.findtext(t) or "" for t in ("hetid", "chain", "position"))
        for t in TYPES:
            for e in site.iter(t):
                g = e.findtext
                dist = next((g(d) for d in DIST_TAGS if g(d)), "")
                key = (label, t, g("resnr"), g("restype"), g("reschain"),
                       g("resnr_lig"), g("restype_lig"), g("reschain_lig"))
                if with_sidechain:
                    key += (g("sidechain"),)
                rows.append((key, dist))
    return rows


def compare(cif_dir, pdb_dir, with_sidechain=False, quiet=False):
    """Print the comparison; return the number of differing contacts."""
    cif, pdb = load(cif_dir, with_sidechain), load(pdb_dir, with_sidechain)
    print("== counts per type (CIF / PDB), all and nucleotide receptor residues")
    for t in TYPES:
        c = [r for r in cif if r[0][1] == t]
        p = [r for r in pdb if r[0][1] == t]
        if c or p:
            cn = sum(r[0][3] in NUC for r in c)
            pn = sum(r[0][3] in NUC for r in p)
            print(f"{t:26s} {len(c):4d} / {len(p):4d}   nucleotide: {cn:4d} / {pn:4d}")
    cc = collections.Counter(k for k, _ in cif)
    pc = collections.Counter(k for k, _ in pdb)
    only_c, only_p = cc - pc, pc - cc
    ndiff = sum(only_c.values()) + sum(only_p.values())
    print(f"\n== differing contacts: CIF only {sum(only_c.values())}, "
          f"PDB only {sum(only_p.values())}")
    for name, diff, src in (("CIF only", only_c, cif), ("PDB only", only_p, pdb)):
        for k, n in sorted(diff.items()):
            dists = [d for kk, d in src if kk == k][:n]
            print(name, *k, dists)
    if not quiet:
        print("\n== salt bridges with nucleotides")
        for name, rows in (("CIF", cif), ("PDB", pdb)):
            sb = sorted((k[2], k[3], k[4], k[5], d) for k, d in rows
                        if k[1] == "salt_bridge" and k[3] in NUC)
            print(name, len(sb), sb)
    return ndiff


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", nargs="+",
                    help="two report directories, or PDB IDs with -i")
    ap.add_argument("-i", "--ids", action="store_true",
                    help="treat targets as PDB IDs and run both routes")
    ap.add_argument("--out", default="/tmp/route_compare",
                    help="base directory for -i runs (default %(default)s)")
    ap.add_argument("--plip-args", default="",
                    help='extra PLIP options for both routes, e.g. "--peptides A --dnareceptor"')
    ap.add_argument("--sidechain", action="store_true",
                    help="include the sidechain field in the contact key")
    args = ap.parse_args()

    if not args.ids:
        if len(args.targets) != 2:
            ap.error("give exactly two report directories, or use -i with PDB IDs")
        sys.exit(1 if compare(*args.targets, args.sidechain) else 0)

    extra = args.plip_args.split()
    failed = 0
    summary = []
    for pdb_id in args.targets:
        base = os.path.join(args.out, pdb_id.lower())
        dirs, ok = {}, True
        for route, fetch in (("cif", True), ("pdb", False)):
            outdir = os.path.join(base, route)
            code, log = run_route(pdb_id, outdir, fetch, extra)
            dirs[route] = outdir
            if code != 0:
                ok = False
                last = [l for l in log.splitlines() if l.strip()][-1:]
                print(f"[{pdb_id}] {route} route FAILED (exit {code}): {last} "
                      f"(log: {outdir}/run.log)")
        if not ok:
            failed += 1
            summary.append((pdb_id, "route failed"))
            continue
        print(f"\n######## {pdb_id} ########")
        try:
            ndiff = compare(dirs["cif"], dirs["pdb"], args.sidechain)
        except RuntimeError as exc:
            print(f"[{pdb_id}] {exc}")
            failed += 1
            summary.append((pdb_id, "no report"))
            continue
        summary.append((pdb_id, f"{ndiff} differing contacts"))
        failed += bool(ndiff)
    if len(args.targets) > 1:
        print("\n== summary")
        for pdb_id, result in summary:
            print(f"{pdb_id:8s} {result}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()

