"""Figure 3: AlphaFold 3 screen identifies a conserved TMEM168-FAM174A complex and Patch 1 homodimer."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=183, height=130, style=STYLE)
fig.panel("panels/f3_af3_screen.py", x=4, y=2, w=88, h=125)
fig.panel("panels/f3_fam174a_3d.py", x=96, y=2, w=83, h=60)
fig.panel("panels/f3_homodimer_tetramer_3d.py", x=96, y=66, w=83, h=61)
