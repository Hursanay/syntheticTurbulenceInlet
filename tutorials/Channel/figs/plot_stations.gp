# Per-station comparison of simulated statistics vs the Re_tau=395 DNS input.
# One 3x2 figure per station (Ruu, Rvv, Rww, Ruv, U, L), all in wall units:
#   x-axis = y/h,  R/Utau^2,  U/Ub.   DNS = black points, sim = red line.
#
# Run after prep.py.  Produces cmp_<station>.png.

load "params.gp"

dns = "dns_Re395.dat"
# Latest time directory (cumulative time average) -- auto-detected.  The inlet
# is sampled more often than the x-stations, so detect from an x-station to
# guarantee a time the x-station files share (the inlet has it too).
TIME = system("ls -v ../postProcessing/spanAv_x30 | grep -E '^[0-9]' | tail -1 | tr -d /")

# DNS columns in dns_Re395.dat: 1=r 2=yplus 3=U 4=L 5=Ruu 6=Rvv 7=Rww 8=Ruv
dU = 3; dL = 4; dRuu = 5; dRvv = 6; dRww = 7; dRuv = 8

# Stations.  The inlet file (patchCutLayerAverage.xy) has a different column
# layout than the x-station files (layerAverage.xy), so column indices are
# stored per station.
N = 11
array name[N]  = ["inlet","x1","x2","x3","x5","x7p5","x10","x15","x20","x25","x30"]
array ttl[N]   = ["inlet (x=0)","x = 1h","x = 2h","x = 3h","x = 5h","x = 7.5h", \
                  "x = 10h","x = 15h","x = 20h","x = 25h","x = 30h"]
# inlet uses patchCutLayerAverage; all x-stations use layerAverage
array fbase[N] = ["patchCutLayerAverage","layerAverage","layerAverage","layerAverage", \
                  "layerAverage","layerAverage","layerAverage","layerAverage", \
                  "layerAverage","layerAverage","layerAverage"]
#                  inlet  then x-stations (uniform layout)
array cU[N]    = [ 9, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]
array cRuu[N]  = [ 3, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5]
array cRvv[N]  = [ 6, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8]
array cRww[N]  = [ 8,10,10,10,10,10,10,10,10,10,10]
array cRuv[N]  = [ 4, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6]

set terminal pngcairo size 1000,1100 enhanced font "Helvetica,12"
set pointsize 0.5
set xrange [0:2]
set grid

do for [s=1:N] {
    f = "../postProcessing/spanAv_".name[s]."/".TIME."/".fbase[s].".xy"
    set output "cmp_".name[s].".png"
    set multiplot layout 3,2 title "Channel: simulation vs DNS (Re_{/Symbol t}=395) -- ".ttl[s]." -- t=".TIME

    set xlabel "y/h"

    # DNS is a half-channel dataset (y/h in [0,1]); mirror it about the
    # centerline to cover the full duct.  Normal stresses, U and L are
    # symmetric; the shear stress R_uv is antisymmetric (sign flips).
    set ylabel "R_{uu}/u_{/Symbol t}^2"
    set key top center
    plot dns u 1:dRuu w lp pt 6 lc 'black' ti 'DNS input', \
         dns u (2-$1):dRuu w lp pt 6 lc 'black' notitle, \
         f u ($1/h):(column(cRuu[s])/Utau2) w l lw 2 lc 'red' ti 'simulation'

    set ylabel "R_{vv}/u_{/Symbol t}^2"; unset key
    plot dns u 1:dRvv w lp pt 6 lc 'black' not, \
         dns u (2-$1):dRvv w lp pt 6 lc 'black' not, \
         f u ($1/h):(column(cRvv[s])/Utau2) w l lw 2 lc 'red' not

    set ylabel "R_{ww}/u_{/Symbol t}^2"
    plot dns u 1:dRww w lp pt 6 lc 'black' not, \
         dns u (2-$1):dRww w lp pt 6 lc 'black' not, \
         f u ($1/h):(column(cRww[s])/Utau2) w l lw 2 lc 'red' not

    set ylabel "R_{uv}/u_{/Symbol t}^2"
    plot dns u 1:dRuv w lp pt 6 lc 'black' not, \
         dns u (2-$1):(-column(dRuv)) w lp pt 6 lc 'black' not, \
         f u ($1/h):(column(cRuv[s])/Utau2) w l lw 2 lc 'red' not

    # U in friction units U+ = U/Utau (matches channel_poletto). The catalog
    # stores U/Ub, so DNS U+ = (U/Ub)*(Ub/Utau).
    set ylabel "U^+ = U/u_{/Symbol t}"
    plot dns u 1:(column(dU)*Ub/Utau) w lp pt 6 lc 'black' not, \
         dns u (2-$1):(column(dU)*Ub/Utau) w lp pt 6 lc 'black' not, \
         f u ($1/h):(column(cU[s])/Utau) w l lw 2 lc 'red' not

    # No simulation length-scale output: DNS input shown for reference only.
    set ylabel "L/h"
    set label 1 "DNS input only\n(no simulation counterpart)" at graph 0.05,0.9 left
    plot dns u 1:dL w lp pt 6 lc 'black' not, \
         dns u (2-$1):dL w lp pt 6 lc 'black' not
    unset label 1

    unset multiplot
    print "wrote cmp_".name[s].".png"
}
