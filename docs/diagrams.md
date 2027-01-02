# Space-group diagrams

ITA-style plates are drawn from the derived operations. There is no tabulated
diagram. This needs the `plot` extra (Matplotlib and NumPy). The drawing
modules load only when called, so the rest of the package stays free of that
dependency.

```python
from agentsg.cell import general_position_diagram, ita_plate, symmetry_element_diagram
from agentsg.setting import SpaceGroupSetting

fig = ita_plate(96)
fig = ita_plate(96, legend=True)
fig.savefig("P43212.png", dpi=200)

general_position_diagram(14, ax=ax1)
symmetry_element_diagram(14, ax=ax2, projection="c")

st = SpaceGroupSetting.parse("P 21 21 2 (2a,b-a,c)")
ita_plate(st, legend=True, show_centring=True)
```

`projection` is `"c"` (default), `"a"`, or `"b"`. For a monoclinic group the
standard plate is unique-axis *b* (`projection="b"`).

The general-position diagram replicates one general point through every
operation. The default point is the centre of the largest sphere inscribed in
the asymmetric unit. The symmetry-element diagram classifies each `(W, w)`
and draws the corresponding glyph: rotation axes, screws, rotoinversions,
mirrors, and glides. `full_cell=True` (the default) tiles every copy across
the cell. `symbol_legend` draws the glyph alphabet; `element_legend` draws
only the glyphs present in one group.

## Interactive 3D viewer

```bash
pip install -e ".[db]"
python -m agentsg.explorer.viewer --db data/pdb_cells.duckdb
```

Open `http://127.0.0.1:8770`. Choose a space group and setting, enter the cell,
and turn it with its symmetry elements and equivalent copies. Clicking an
element runs its operation on the starting copy. The menu lists the cells of
the [PDB snapshot](database.md); without `--db` (or `$AGENTSG_DB`) it is off and
the rest works with NumPy alone. Each group is computed by the package when it
is opened, which takes a few seconds for the F-centred cubic groups. The 3D
library loads from a public CDN.
