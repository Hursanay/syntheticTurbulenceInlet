#!/usr/bin/env python3
"""Convergence of the running statistics toward the Re_tau=395 DNS input.

For every available time directory in postProcessing/spanAv_*, computes the
RMS error (in wall units) between the simulated profiles and DNS, aggregated
over all x-stations and the half-channel y/h in [0,1].  Plots:
  * per-quantity RMS error vs averaging time (U+, Ruu, Rvv, Rww, Ruv)
  * the total (all-quantity) RMS error
Run after prep.py.  Produces convergence.png.
"""

import os
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
PP = os.path.join(HERE, "..", "postProcessing", "spanAv_")
ALL_STATIONS = ["x1", "x2", "x3", "x5", "x7p5", "x10", "x15", "x20", "x25",
                "x30"]

# Stations to aggregate over: all by default, or those named on the command
# line (e.g. `python3 plot_convergence.py x30`).
STATIONS = sys.argv[1:] if len(sys.argv) > 1 else ALL_STATIONS
TAG = "_".join(STATIONS) if STATIONS != ALL_STATIONS else "all"


def pretty(s):
    """'x30' -> 'x=30h', 'x7p5' -> 'x=7.5h', 'inlet' -> 'inlet'."""
    if not s.startswith("x") or not s[1:2].isdigit():
        return s
    return "x=" + s[1:].replace("p", ".") + "h"


WHERE = (", ".join(pretty(s) for s in STATIONS)
         if STATIONS != ALL_STATIONS else "all %d x-stations" % len(ALL_STATIONS))

# --- normalisation constants (from prep.py) --------------------------------- #
params = dict(re.findall(r"(\w+)\s*=\s*([-\d.eE+]+)",
                         open(os.path.join(HERE, "params.gp")).read()))
h, Ub, Utau, Utau2 = (float(params[k]) for k in ("h", "Ub", "Utau", "Utau2"))

# --- DNS reference on its y/h grid ------------------------------------------ #
dns = np.loadtxt(os.path.join(HERE, "dns_Re395.dat"))
r = dns[:, 0]
m = (r >= 0) & (r <= 1)
DNS = {
    "U+":  dns[:, 2] * Ub / Utau,
    "Ruu": dns[:, 4],
    "Rvv": dns[:, 5],
    "Rww": dns[:, 6],
    "Ruv": dns[:, 7],
}
# sim column (0-indexed) and scale for each quantity
SIM = {"U+": (1, Utau), "Ruu": (4, Utau2), "Rvv": (7, Utau2),
       "Rww": (9, Utau2), "Ruv": (5, Utau2)}

# --- available times (intersection across all stations) --------------------- #
def times_in(station):
    d = PP + station
    return {t for t in os.listdir(d) if re.match(r"^[0-9]", t)
            and os.path.exists(os.path.join(d, t, "layerAverage.xy"))}

times = sorted(set.intersection(*[times_in(s) for s in STATIONS]), key=float)

# --- error per quantity per time -------------------------------------------- #
def errors(time, stations):
    res = {k: [] for k in DNS}
    for s in stations:
        a = np.loadtxt(f"{PP}{s}/{time}/layerAverage.xy")
        y = a[:, 0] / h
        o = np.argsort(y)
        y, a = y[o], a[o]
        for k, (col, sc) in SIM.items():
            sim = np.interp(r[m], y, a[:, col]) / sc
            res[k].append(sim - DNS[k][m])
    return {k: np.sqrt(np.mean(np.concatenate(v) ** 2)) for k, v in res.items()}

# Top panel (per quantity) tracks a single station; bottom panel (total)
# aggregates over all stations.  When STATIONS is overridden on the command
# line, fall back to the last requested station for the top panel.
TOP = ["x30"] if "x30" in STATIONS else STATIONS[-1:]

t = np.array([float(x) for x in times])
E = {k: np.empty(len(times)) for k in DNS}        # per quantity, TOP station
total = np.empty(len(times))                       # all-quantity, all-station
total_s = {s: np.empty(len(times)) for s in STATIONS}  # all-quantity, per station
for i, tt in enumerate(times):
    e_top = errors(tt, TOP)
    for k in DNS:
        E[k][i] = e_top[k]
    for s in STATIONS:
        e_s = errors(tt, [s])
        total_s[s][i] = np.sqrt(np.mean([e_s[k] ** 2 for k in DNS]))
    total[i] = np.sqrt(np.mean([total_s[s][i] ** 2 for s in STATIONS]))

# --- plot ------------------------------------------------------------------- #
# Fixed x-range (averaging window: fieldAverage startTime .. controlDict endTime)
# so the axis stays put as more time directories accumulate across reruns.
XLIM = (15.0, 70.0)

fig, ax2 = plt.subplots(1, 1, figsize=(8, 5))
# --- top panel (per-quantity error for the TOP station) disabled ------------ #
# fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
# colors = {"U+": "#1f77b4", "Ruu": "#d62728", "Rvv": "#2ca02c",
#           "Rww": "#9467bd", "Ruv": "#ff7f0e"}
# labels = {"U+": r"$U^+$", "Ruu": r"$R_{uu}$", "Rvv": r"$R_{vv}$",
#           "Rww": r"$R_{ww}$", "Ruv": r"$R_{uv}$"}
# for k in DNS:
#     ax1.plot(t, E[k], "-", color=colors[k], lw=1.6, label=labels[k])
# ax1.set_ylabel(r"RMS error vs DNS  (wall units)")
# ax1.set_title("Convergence of running statistics toward DNS "
#               r"(Re$_\tau$=395), per quantity  [%s]"
#               % pretty(TOP[0]))
# ax1.legend(ncol=5, loc="upper right", frameon=False)
# ax1.grid(alpha=0.3)

# One total-error line per station, cool (near inlet) -> warm (downstream).
ramp = plt.cm.coolwarm(np.linspace(0, 1, len(STATIONS)))
for s, c in zip(STATIONS, ramp):
    ax2.plot(t, total_s[s], "-", color=c, lw=1.6, label=pretty(s))
# plateau band: mean +/- std over the post-transient window (all-station
# aggregate).  For short runs with no data past the nominal t=30 cutoff, fall
# back to all available points.
CUT = 20.0
post = t >= CUT
if not post.any():
    CUT = t.min()
    post = np.ones_like(t, dtype=bool)
mu, sd = total[post].mean(), total[post].std()
ax2.axhspan(mu - sd, mu + sd, color="gray", alpha=0.2,
            label=f"plateau {mu:.3f} +/- {sd:.3f} (all)")
if (t < CUT).any():           # only mark the transient when some data precedes it
    ax2.axvline(CUT, color="gray", ls="--", lw=1)
    ax2.annotate("startup\ntransient", xy=(CUT - 8, total[t < CUT].max()),
                 ha="center", va="bottom", fontsize=9, color="gray")
ax2.set_xlabel(r"averaging time  $t \cdot u_\tau / h$")
ax2.set_ylabel(r"total RMS error vs DNS")
ax2.set_title("Total RMS error per station")
ax2.legend(ncol=6, loc="upper right", frameon=False, fontsize=8)
ax2.grid(alpha=0.3)
ax2.set_xlim(*XLIM)

fig.tight_layout()
out = os.path.join(HERE, "convergence.png" if TAG == "all"
                   else "convergence_%s.png" % TAG)
fig.savefig(out, dpi=130)
print("stations: %s" % WHERE)
print("wrote %s  (%d time points, t=%.2f..%.2f)" % (out, len(t), t.min(), t.max()))
print("post-transient (t>=%.0f): mean=%.4f  std=%.4f  -> noise is %.1f%% of gap"
      % (CUT, mu, sd, (sd / mu * 100) if mu else float("nan")))
