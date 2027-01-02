"""Equality links of the Delone-sort graph: symmetry raised by two classes becoming equal.

The face edges of delone_graph.py set one class of Selling parameters to zero: the walls
of a sort's reduction domain. Symmetry can also rise inside a sort, where two classes
of nonzero Selling parameters become equal (oP -> tP at a = b). For every sort and every
pair of its nonzero classes, merge the pair, take the generic symmetry of the merged
pattern and its forced equalities, and record a link when the symmetry order rises.
The reduced cell does not change across such a link. Output: delone_equality_edges.json.
"""
import contextlib
import io
import itertools
import json
import pathlib
import numpy as np

here = pathlib.Path(__file__).parent
_g = {"__file__": str(here / "delone_graph.py")}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile((here / "delone_graph.py").read_text(), "delone_graph", "exec"), _g)
sorts, names, realize, holohedry, sort_of = (_g[k] for k in ("sorts", "names", "realize", "holohedry", "sort_of"))

links = []
for key, d in sorts.items():
    for c1, c2 in itertools.combinations(sorted(d["classes"], key=sorted), 2):
        merged = frozenset([c for c in d["classes"] if c not in (c1, c2)] + [c1 | c2])
        G = realize(d["zeros"], merged)
        if np.linalg.eigvalsh(G).min() <= 1e-9:
            continue
        tgt, order2 = sort_of(d["zeros"], merged)
        if order2 > d["order"]:
            links.append({"from": names[key], "to": names.get(tgt, "?"), "from_order": d["order"], "to_order": order2})
json.dump(links, open(here / "delone_equality_edges.json", "w"), indent=1)
print(f"equality links that raise the symmetry: {len(links)}")
for l in sorted(links, key=lambda l: (l["from"], l["to"])):
    print(f"  {l['from']} (|H| {l['from_order']}) -> {l['to']} (|H| {l['to_order']})")
