"""The 3D viewer sends what the package computes, one setting at a time."""
import json
import threading
import urllib.error
import urllib.parse
import urllib.request
from fractions import Fraction as F
from http.server import ThreadingHTTPServer

import pytest

pytest.importorskip("numpy")

from agentsg.explorer import viewer
from agentsg.hall import ops_from_hall
from agentsg.symmetry_op import SymmetryOp

HALLS = ["P 1", "-P 2ybc", "P 4nw 2abw", "P 31 2\"", "R 3", "P 3*", "F 4d 2 3"]


@pytest.fixture(scope="module")
def url():
    srv = ThreadingHTTPServer(("127.0.0.1", 0), viewer.Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_port}/"
    srv.shutdown()
    srv.server_close()


def _key(op):
    return op.W.rows, op.w.mod1().v


def test_listing_has_one_standard_setting_per_group():
    rows = viewer.listing()
    assert len({r[3] for r in rows}) == len(rows)
    assert sorted(r[0] for r in rows if r[5]) == list(range(1, 231))


@pytest.mark.parametrize("hall", HALLS + ["P 2", "A 2", "B 2", "I 2", "C 2"])
def test_operators_are_those_of_the_hall_symbol(hall):
    # 'P 2' and 'B 2' are also short Hermann-Mauguin names of other settings.
    sent = {_key(SymmetryOp.from_xyz(x)) for x, _ in viewer.detail(hall)["ops"]}
    assert sent == {_key(op) for op in ops_from_hall(hall)}


@pytest.mark.parametrize("hall", HALLS)
def test_every_element_is_an_operation_of_the_group(hall):
    ops = {_key(op) for op in ops_from_hall(hall)}
    d = viewer.detail(hall)
    for _, W, _, loc, intr, _ in d["els"]:
        rows = tuple(tuple(F(x) for x in W[3 * i:3 * i + 3]) for i in range(3))
        p = [F(x, viewer.D) for x in loc]
        t = [F(x, viewer.D) for x in intr or (0, 0, 0)]
        w = tuple((p[i] - sum(rows[i][j] * p[j] for j in range(3)) + t[i]) % 1 for i in range(3))
        assert (rows, w) in ops
    for xyz, i in d["ops"]:
        assert (i == -1) == (SymmetryOp.from_xyz(xyz).W.rows == ((1, 0, 0), (0, 1, 0), (0, 0, 1)))


@pytest.mark.parametrize("hall, free", [
    ("P 1", "tric"), ("P 2", "monoc"), ("P 2y", "monob"), ("P 2x", "monoa"), ("P 2 2", "ortho"),
    ("P 4", "tetra"), ("P 3", "hex"), ("P 3*", "rhomb"), ("P 2 2 3", "cubic")])
def test_metric_class(hall, free):
    assert viewer.metric_class(hall) == free


def test_http(url):
    page = urllib.request.urlopen(url).read().decode()
    assert "<title>" in page
    assert json.load(urllib.request.urlopen(url + "settings")) == viewer.listing()
    got = json.load(urllib.request.urlopen(url + "group?hall=" + urllib.parse.quote("P 4nw 2abw")))
    assert len(got["ops"]) == 8
    for bad in ("group?hall=nonsense", "pdb.csv"):
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(url + bad)
        assert e.value.code == 404


def test_pdb_rows(tmp_path):
    duckdb = pytest.importorskip("duckdb")
    db = str(tmp_path / "cells.duckdb")
    with duckdb.connect(db) as con:
        con.execute("create table cells(pdb_id varchar,sg_hm varchar,sg_number integer,"
                    "a double,b double,c double,alpha double,beta double,gamma double)")
        con.executemany("insert into cells values (?,?,?,?,?,?,?,?,?)", [
            ("193L", "P 43 21 2", 96, 78.54, 78.54, 37.77, 90, 90, 90),
            ("4GRT", "B 1 1 2", 5, 119.77, 84.98, 63.32, 90, 90, 58.15),
            ("1LLA", "R 3 2", 155, 117.002, 117.002, 117.002, 60.02, 60.02, 60.02),
            ("1C50", "P 43 21 2", 96, 129.174, 127.174, 116.22, 90, 90, 90),
            ("0XXX", "P 1", 1, 1, 1, 1, 90, 90, 90)])
    lines = viewer.pdb_csv(db).splitlines()[1:]
    rows = {x.split(",")[0]: x.split(",") for x in lines}
    hall = lambda k: viewer.ROWS[int(rows[k][1])][2]
    assert set(rows) == {"193L", "4GRT", "1LLA", "1C50"}  # placeholder cells are left out
    assert rows["193L"][2:] == ["78.54", "", "37.77"]
    assert hall("4GRT") == "B 2" and rows["4GRT"][-1] == "58.15"
    assert hall("1LLA") == 'P 3* 2'
    assert rows["1C50"][2:] == ["129.174", "127.174", "116.22", "90", "90", "90"]  # breaks its metric: sent in full
