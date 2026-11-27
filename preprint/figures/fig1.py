"""Figure 1: Proteome-wide discovery of a hidden Clan CD pseudoprotease fold in TMEM168."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=183, height=116, style=STYLE)
fig.panel("panels/f1_foldseek.py", x=4, y=2, w=82, h=55)
fig.panel("panels/f1_superposition_3d.py", x=90, y=2, w=89, h=55)
fig.panel("panels/f1_evolution_clades.py", x=4, y=61, w=175, h=52)
