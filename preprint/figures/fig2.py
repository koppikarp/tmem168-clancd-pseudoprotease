"""Figure 2: Revised 12-TM cytosolic (N_in-C_in) membrane topology of TMEM168."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=183, height=116, style=STYLE)
fig.panel("panels/f2_zprofile_topology.py", x=4, y=2, w=175, h=52)
fig.panel("panels/f2_positive_inside.py", x=4, y=58, w=74, h=55)
fig.panel("panels/f2_topology_schematic.py", x=82, y=58, w=97, h=55)
