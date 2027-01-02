"""Interactive 3D space-group and unit-cell viewer, served from the package.

Operators, symmetry elements and metric constraints are computed when a group
is opened, then kept in memory; no symmetry table is stored. ``--db`` (default
``$AGENTSG_DB``) fills the PDB cell menu. Without it the menu is off.

Usage::

    python -m agentsg.explorer.viewer --db data/pdb_cells.duckdb
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import random
from fractions import Fraction as F
from functools import lru_cache
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

from ..cell.constraints import symmetrize_metric
from ..group import close_group
from ..hall import ops_from_hall, parse_hall
from ..ita_settings import ITA_SETTINGS
from ..asu import laue_class
from ..linalg import ZERO3
from ..space_groups import SpaceGroup, space_group
from ..symmetry_op import SymmetryOp

D = 720  # fractions are sent as integers over this denominator
HERE = Path(__file__).resolve().parent
_first = {}
for _r in ITA_SETTINGS:  # one row per Hall symbol
    _first.setdefault(_r[2], _r)
ROWS = list(_first.values())
INDEX = {r[2]: i for i, r in enumerate(ROWS)}


@lru_cache(maxsize=None)
def group(hall):
    """The group of exactly this Hall symbol ('P 2', 'B 2', ... also parse as short HM names)."""
    sg, row = space_group(hall), ROWS[INDEX[hall]]
    if sg.operations() != ops_from_hall(hall):
        sg = SpaceGroup((row[0], row[1], hall, space_group(row[0]).crystal_system))
    return sg


def enc(v):
    out = [F(x) * D for x in v]
    assert all(x.denominator == 1 for x in out), v
    return [int(x) for x in out]


@lru_cache(maxsize=None)
def metric_class(hall):
    """Which cell parameters are free, read off a random metric averaged over the point group."""
    Ws = [op.W for op in close_group([SymmetryOp(g.W, ZERO3) for g in parse_hall(hall)[0]], [])]
    rnd = random.Random(1)
    A = [[rnd.uniform(1, 3) if i == j else rnd.uniform(-.4, .4) for j in range(3)] for i in range(3)]
    S = symmetrize_metric([[sum(A[k][i] * A[k][j] for k in range(3)) for j in range(3)] for i in range(3)], Ws)
    L = [math.sqrt(S[i][i]) for i in range(3)]
    c = [S[1][2] / L[1] / L[2], S[0][2] / L[0] / L[2], S[0][1] / L[0] / L[1]]
    eq = lambda a, b: abs(a - b) < 1e-9
    z = [eq(x, 0) for x in c]
    if eq(L[0], L[1]) and eq(L[1], L[2]):
        return "cubic" if all(z) else "rhomb"
    if eq(L[0], L[1]):
        return "tetra" if all(z) else "hex"
    return "ortho" if all(z) else "mono" + "abc"[z.index(False)] if sum(z) == 2 else "tric"


@lru_cache(maxsize=None)
def listing():
    """Every setting, without operators."""
    out = []
    for n, hm, hall, tag, hm16 in ROWS:
        out.append([n, hm16 or hm, hm if hm16 else "", hall, tag, int(space_group(n).hall == hall),
                    space_group(n).crystal_system, laue_class(n), metric_class(hall)])
    return out


@lru_cache(maxsize=None)
def detail(hall):
    """Operators and symmetry elements of one setting."""
    from ..cell.diagrams import _element_copies, _sg_ops, classify_space_group
    sg, els, ix = group(hall), [], {}
    for e in _element_copies(sg):
        ax, loc = e["axis_exact"], e["location_exact"]
        ix.setdefault((e["symbol"], ax, loc), len(els))
        ix.setdefault((ax, loc), len(els))
        t = e["intrinsic_exact"]
        els.append([e["symbol"], [x for r in e["W_exact"] for x in r], list(ax or ()), enc(loc),
                    enc(t) if any(t) else 0, e.get("contained_in") or 0])
    found = {}
    for c in classify_space_group(sg):
        if c["type"] != "translation":
            ax, loc = c["axis_exact"], c["location_exact"]
            found[c["xyz"]] = ix.get((c["symbol"], ax, loc), ix.get((ax, loc), -1))
    ops = sorted(([xyz, found.get(xyz, -1)] for _, _, xyz in _sg_ops(sg)), key=lambda r: r[0] != "x,y,z")
    return {"ops": ops, "els": els}


TIE = {"tric": [0, 1, 2, 3, 4, 5], "monoa": [0, 1, 2, 3, -90, -90], "monob": [0, 1, 2, -90, 4, -90],
       "monoc": [0, 1, 2, -90, -90, 5], "ortho": [0, 1, 2, -90, -90, -90], "tetra": [0, 0, 2, -90, -90, -90],
       "hex": [0, 0, 2, -90, -90, -120], "rhomb": [0, 0, 0, 3, 3, 3], "cubic": [0, 0, 0, -90, -90, -90]}
# Deposited symbols that have no tabulated setting, and the tabulated one they are shown in.
ALT = {"C 1 21 1": "C 1 2 1", "I 1 21 1": "I 1 2 1", "P 21 21 2 A": "P 21 21 2",
       "C 4 21 2": "P 4 21 2", "F 4 2 2": "I 4 2 2"}


@lru_cache(maxsize=None)
def setting_of(hm, n, rhomb):
    tag = None
    if hm[0] in "HR":
        hm, tag = "R" + hm[1:], "R" if rhomb else "H"
    hm = ALT.get(hm, hm)
    m = [i for i, r in enumerate(ROWS) if r[0] == n and hm in (r[1], r[4]) and tag in (None, r[3])]
    return max(m, key=lambda i: space_group(n).hall == ROWS[i][2]) if m else None


@lru_cache(maxsize=1)
def pdb_csv(db):
    import duckdb
    num = lambda v: ("%.3f" % v).rstrip("0").rstrip(".")
    out = ["id,setting,a,b,c,alpha,beta,gamma,deposited"]
    with duckdb.connect(db, read_only=True) as con:
        rows = con.execute("select pdb_id,sg_hm,sg_number,a,b,c,alpha,beta,gamma from cells "
                           "where least(a,b,c)>=2 order by pdb_id").fetchall()
    for pid, hm, n, *cell in rows:
        i = setting_of(hm, n, abs(cell[5] - 120) > .5)
        if i is None:
            continue
        if hm in ("C 4 21 2", "F 4 2 2"):
            cell[0] /= math.sqrt(2)
            cell[1] /= math.sqrt(2)
        t = TIE[metric_class(ROWS[i][2])]
        ok = all(abs((-k if k < 0 else cell[k]) - v) <= .0015 for k, v in zip(t, cell))
        vals = [num(v) if not ok or t[k] == k else "" for k, v in enumerate(cell)]
        out.append(",".join([pid, str(i), *vals, hm if hm in ALT else ""]).rstrip(","))
    return "\n".join(out) + "\n"


class Handler(BaseHTTPRequestHandler):
    db = None

    def do_GET(self):
        u = urlsplit(self.path)
        js = lambda x: json.dumps(x, separators=(",", ":"))
        name = u.path.rsplit("/", 1)[-1]
        try:
            if name in ("", "index.html"):
                return self.send(200, "text/html; charset=utf-8", (HERE / "viewer.html").read_text("utf-8"))
            if name == "settings":
                return self.send(200, "application/json", js(listing()))
            if name == "group":
                hall = parse_qs(u.query).get("hall", [""])[0]
                if hall in INDEX:
                    return self.send(200, "application/json", js(detail(hall)))
            if name == "pdb.csv" and self.db:
                return self.send(200, "text/csv", pdb_csv(self.db))
        except BrokenPipeError:
            return
        self.send(404, "text/plain", "not found")

    def send(self, code, kind, text):
        body, gz = text.encode(), "gzip" in self.headers.get("Accept-Encoding", "")
        if gz:
            body = gzip.compress(body, 5)
        self.send_response(code)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        if gz:
            self.send_header("Content-Encoding", "gzip")
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *a):
        pass


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=os.environ.get("AGENTSG_DB"))
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8770)
    a = ap.parse_args(argv)
    if a.db and not Path(a.db).is_file():
        ap.error(f"no such file: {a.db}")
    Handler.db = a.db
    srv = ThreadingHTTPServer((a.host, a.port), Handler)
    print("Reading the settings from agentsg...", flush=True)
    listing()
    print(f"Space group explorer on http://{a.host}:{a.port}" + ("" if a.db else "  (no --db: PDB menu off)"), flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
