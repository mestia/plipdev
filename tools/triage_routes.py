#!/usr/bin/env python3
"""triage_routes.py DIR_A DIR_B  -- classify differences between two PLIP XML reports."""
import collections, glob, os, sys
import lxml.etree as et

TYPES = ("hydrogen_bond", "hydrophobic_interaction", "salt_bridge", "water_bridge",
         "pi_stack", "pi_cation_interaction", "halogen_bond", "metal_complex")
PROPS = ("num_heavy_atoms", "num_hbd", "num_hba", "num_hal",
         "num_aromatic_rings", "num_rotatable_bonds")
LABELS = ("resnr", "restype", "reschain", "resnr_lig", "restype_lig",
          "reschain_lig", "sidechain")
DISTS = ("dist", "dist_d-a", "dist_a-w", "centdist")


def coords(e):
    out = []
    for c in sorted(e, key=lambda x: x.tag):
        if c.tag.endswith("coo"):
            out.append((c.tag, tuple(round(float(v.text), 2) for v in c)))
    return tuple(out)


def dist(e):
    return next((float(e.findtext(d)) for d in DISTS if e.findtext(d)), None)


def load(directory):
    files = glob.glob(os.path.join(directory, "*_report.xml"))
    if len(files) != 1:
        sys.exit(f"{directory}: expected one report, found {files}")
    root = et.parse(files[0]).getroot()
    head = {"excluded": sorted(x.text or "" for x in root.iter("excluded_ligand")),
            "covlinkages": sorted((x.findtext("res1"), x.findtext("res2"))
                                  for x in root.iter("covlinkage"))}
    sites = {}
    for s in root.iter("bindingsite"):
        i = s.find("identifiers")
        label = ":".join(i.findtext(t) or "" for t in ("hetid", "chain", "position"))
        props = {p: s.findtext("lig_properties/" + p) for p in PROPS}
        props["members"] = tuple(m.text for m in i.iter("member"))
        props["smiles"] = i.findtext("smiles")
        contacts = collections.defaultdict(list)
        for t in TYPES:
            for e in s.iter(t):
                contacts[(t, coords(e))].append(e)
        sites[label] = (props, contacts)
    return head, sites


def main(a_dir, b_dir, show=15):
    (ha, sa), (hb, sb) = load(a_dir), load(b_dir)
    n = 0
    print("== header")
    for k in ha:
        if ha[k] != hb[k]:
            n += 1
            print(f"  {k}: A-only {[x for x in ha[k] if x not in hb[k]]}"
                  f" | B-only {[x for x in hb[k] if x not in ha[k]]}")
    print("== sites: A-only", sorted(set(sa) - set(sb)), "B-only", sorted(set(sb) - set(sa)))
    tally, detail = collections.Counter(), []
    for site in sorted(set(sa) & set(sb)):
        pa, ca = sa[site]
        pb, cb = sb[site]
        pdiff = {k: (pa[k], pb[k]) for k in pa if pa[k] != pb[k]}
        if pdiff:
            print(f"== {site} ligand properties differ: {pdiff}")
        hint = "ligprops-differ" if pdiff else ""
        for key in set(ca) | set(cb):
            la, lb = ca.get(key, []), cb.get(key, [])
            for ea, eb in zip(la, lb):
                if any(ea.findtext(l) != eb.findtext(l) for l in LABELS):
                    tally[(key[0], "LABEL")] += 1
                    detail.append((site, key[0], "LABEL",
                                   [ea.findtext(l) for l in LABELS[:3]],
                                   [eb.findtext(l) for l in LABELS[:3]]))
                elif None not in (dist(ea), dist(eb)) and abs(dist(ea) - dist(eb)) > 0.02:
                    tally[(key[0], "GEOM")] += 1
                    detail.append((site, key[0], "GEOM", dist(ea), dist(eb)))
            for name, extra in (("A_ONLY", la[len(lb):]), ("B_ONLY", lb[len(la):])):
                for e in extra:
                    tally[(key[0], name + (" " + hint if hint else ""))] += 1
                    detail.append((site, key[0], name,
                                   [e.findtext(l) for l in LABELS[:3]], dist(e)))
    print("== tally (type, class)")
    for k, v in sorted(tally.items()):
        print(f"  {k[0]:26s} {k[1]:30s} {v}")
    print(f"== first {show} details")
    for d in detail[:show]:
        print(" ", *d)
    n += sum(tally.values())
    sys.exit(1 if n else 0)


if __name__ == "__main__":
    main(*sys.argv[1:3])

