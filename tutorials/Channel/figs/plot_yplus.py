#!/usr/bin/env python3
"""First-cell y+ history on the channel walls.

The `yPlus` function object writes y+ directly to
postProcessing/yPlus/*/yPlus.dat, with one row per (time, patch) holding
the spatial min / max / average of y+ over the patch.  We plot that
straight: the min..max range as a shaded envelope, the average as the
solid line, for each wall.

Run after prep.py (for params.gp).  Produces yplus.png.
"""

import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
PP = os.path.join(CASE, "postProcessing", "yPlus")
FLOAT = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


# --- parse yPlus.dat (all run segments) ------------------------------------- #
# columns:  Time   patch   min   max   average
ROW = re.compile(r"^(" + FLOAT + r")\s+(\w+)\s+("
                 + FLOAT + r")\s+(" + FLOAT + r")\s+(" + FLOAT + r")")

rows = {}  # (time, patch) -> (min, max, average)
if not os.path.isdir(PP):
    raise SystemExit("no postProcessing/yPlus -- run the solver first")
for tdir in os.listdir(PP):
    f = os.path.join(PP, tdir, "yPlus.dat")
    if not os.path.isfile(f):
        continue
    for line in open(f):
        m = ROW.match(line.strip())
        if m:
            t, patch = float(m.group(1)), m.group(2)
            rows[(t, patch)] = (float(m.group(3)),
                                float(m.group(4)),
                                float(m.group(5)))

patches = sorted({p for (_, p) in rows})
data = {}
for p in patches:
    ts = sorted(t for (t, q) in rows if q == p)
    lo = np.array([rows[(t, p)][0] for t in ts])
    hi = np.array([rows[(t, p)][1] for t in ts])
    av = np.array([rows[(t, p)][2] for t in ts])
    data[p] = (np.array(ts), lo, hi, av)

# --- plot ------------------------------------------------------------------- #
colors = {"bottomWall": "#1f77b4", "topWall": "#d62728"}
plt.figure(figsize=(11, 6))
for p in patches:
    ts, lo, hi, av = data[p]
    # skip the t=0 initial field (uniform / not yet developed)
    mask = ts > 0
    ts, lo, hi, av = ts[mask], lo[mask], hi[mask], av[mask]
    c = colors.get(p, None)
    plt.fill_between(ts, lo, hi, color=c, alpha=0.15)
    plt.plot(ts, av, lw=2, color=c, label="%s (mean y+)" % p)
    plt.plot(ts, hi, lw=1, color=c, ls=":", alpha=0.8)
    plt.plot(ts, lo, lw=1, color=c, ls=":", alpha=0.8)

plt.axhline(1.0, color="0.5", ls="--", lw=1, label="y+ = 1")

tmax = max(data[p][0].max() for p in patches)
last = max(data[p][2][-1] for p in patches)
plt.text(tmax, last, "  shading: y+ min..max over patch",
         va="center", fontsize=8, color="0.4")

plt.title("Channel: first-cell y+ history (Re$_\\tau$=395), "
          "from yPlus function object")
plt.xlabel("t  (h/$u_\\tau$)")
plt.ylabel("y+")
plt.ylim(bottom=0)
plt.grid(True, alpha=0.3)
plt.legend(loc="upper right", framealpha=0.9)
plt.tight_layout()

out = os.path.join(HERE, "yplus.png")
plt.savefig(out, dpi=110)
print("wrote %s" % out)
for p in patches:
    ts, lo, hi, av = data[p]
    m = ts > 0
    print("  %-10s  mean y+ : %.2f   range %.2f..%.2f   (t=%.1f..%.1f)"
          % (p, av[m].mean(), lo[m].min(), hi[m].max(), ts[m].min(), ts[m].max()))
