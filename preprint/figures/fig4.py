"""Figure 4: Atomic mechanism of Brugada p.Arg539Gln and human variant landscape of TMEM168."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=183, height=118, style=STYLE)
fig.panel("panels/f4_r539q_3d.py", x=4, y=2, w=82, h=55)
fig.panel("panels/f4_mutant_bonds.py", x=90, y=2, w=89, h=55)
fig.panel("panels/f4_gnomad_constraint.py", x=4, y=61, w=78, h=54)
fig.panel("panels/f4_clinvar_landscape.py", x=86, y=61, w=93, h=54)
