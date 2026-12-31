#!/usr/bin/env python3
import gzip
import sys
from gemmi import cif


def read_block(path):
    """Read a plain or gzipped mmCIF; gzip is detected by file name."""
    if path.lower().endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return cif.read_string(handle.read()).sole_block()
    return cif.read(path).sole_block()


for path in sys.argv[1:]:
    try:
        b = read_block(path)
    except (OSError, EOFError, RuntimeError, ValueError) as exc:
        print(path, f"ERROR: {exc}")
        continue
    g = lambda t: list(b.find_values("_atom_site." + t))
    alt = {v for v in g("label_alt_id") if v not in (".", "?")}
    ins = {v for v in g("pdbx_PDB_ins_code") if v not in (".", "?")}
    models = set(g("pdbx_PDB_model_num"))
    sc = b.find_pair("_struct_conn.id")          # key-value form => exactly one link
    types = [v.lower() for v in b.find_values("_struct_conn.conn_type_id")]
    grp = g("group_PDB"); comp = g("label_comp_id")
    std = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
           "MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
    print(path,
          f"models={len(models)} altlocs={sorted(alt)} ins={sorted(ins)}",
          f"single_row_struct_conn={sc is not None}",
          f"disulf={sum(t.startswith('disulf') for t in types)}",
          f"hetatm_std={sorted({c for c, p in zip(comp, grp) if p == 'HETATM' and c in std})}",
          f"short_names={sorted({c for c in comp if len(c) < 3})}")

