#!/bin/bash
# Regenerate the DNS-vs-simulation comparison plots for the Channel case.
#   1. prep.py            -> dns_Re395.dat, params.gp (Utau/Ub via the BC's
#                            Colebrook correlation; DNS table from dnsCatalog.H)
#   2. plot_stations.gp   -> cmp_{inlet,x2,x5,x10,x20}.png  (one figure/station)
#   3. plot_streamwise.gp -> cmp_streamwise.png  (all stations overlaid)
#   4. plot_convergence.py -> convergence.png  (RMS error vs DNS over time)
#   5. plot_cf.gp         -> cmp_cf.png  (skin friction Cf(x), both walls)
#   6. plot_yplus.py      -> yplus.png  (first-cell y+ history, both walls)
set -e
cd "$(dirname "$0")"
python3 prep.py
gnuplot plot_stations.gp
gnuplot plot_streamwise.gp
python3 plot_convergence.py
gnuplot plot_cf.gp
python3 plot_yplus.py
echo "Done. Figures: cmp_*.png, convergence.png, yplus.png"
