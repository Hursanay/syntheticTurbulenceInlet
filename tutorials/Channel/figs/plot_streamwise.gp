# Streamwise development of the simulated statistics, all 11 stations overlaid
# on the Re_tau=395 DNS input.  One 3x2 figure (Ruu, Rvv, Rww, Ruv, U, L) in
# wall units (x-axis y/h, R/Utau^2, U/Ub).  DNS = black points; stations = a
# cool->warm ramp inlet -> x=30h, showing the post-inlet dip and the recovery
# toward DNS.  Run after prep.py + postProcess.  Produces cmp_streamwise.png.

load "params.gp"

dns  = "dns_Re395.dat"
pp   = "../postProcessing/spanAv_"
# Latest time directory (cumulative time average) -- auto-detected.  The inlet
# is sampled more often than the x-stations, so detect from an x-station to
# guarantee a time the x-station files share (the inlet has it too).
TIME = system("ls -v ".pp."x30 | grep -E '^[0-9]' | tail -1 | tr -d /")

# DNS columns: 1=r 3=U 4=L 5=Ruu 6=Rvv 7=Rww 8=Ruv
dU = 3; dL = 4; dRuu = 5; dRvv = 6; dRww = 7; dRuv = 8

# The 10 x-stations share a layout (1=y 2=Ux 5=Rxx 6=Rxy 8=Ryy 10=Rzz).
M = 10
array xname[M] = ["x1","x2","x3","x5","x7p5","x10","x15","x20","x25","x30"]
array xttl[M]  = ["1h","2h","3h","5h","7.5h","10h","15h","20h","25h","30h"]
# cool (near inlet) -> warm (downstream) coolwarm ramp (10 steps)
array xcol[M]  = ["#3b4cc0","#5d7ce6","#7ea1fa","#a3c2ff","#c5d6f2", \
                  "#ead4c8","#f6b69a","#ee8468","#d65244","#b40426"]
inlet = pp."inlet/".TIME."/patchCutLayerAverage.xy"   # cols 3,6,8,4,9
inletcol = "#444444"

set terminal pngcairo size 1100,1200 enhanced font "Helvetica,12"
set pointsize 0.4
set xrange [0:2]
set grid
set output "cmp_streamwise.png"
set multiplot layout 3,2 title "Channel: streamwise development of synthetic turbulence vs DNS (Re_{/Symbol t}=395), t=".TIME

set xlabel "y/h"

xfile(i) = pp.xname[i]."/".TIME."/layerAverage.xy"

# DNS is a half-channel dataset; mirror about the centerline (y/h=1) to cover
# the full duct.  Normal stresses, U and L are symmetric; R_uv flips sign.
# --- Ruu ---
set ylabel "R_{uu}/u_{/Symbol t}^2"
set key at graph 0.5,0.97 top center samplen 1.5 spacing 1.1 maxcols 2
plot dns u 1:dRuu w p pt 6 lc 'black' ti 'DNS', \
     dns u (2-$1):dRuu w p pt 6 lc 'black' not, \
     inlet u ($1/h):($3/Utau2) w l lw 2 lc 'black' ti 'inlet', \
     for [i=1:M] xfile(i) u ($1/h):($5/Utau2) w l lw 2 lc rgb xcol[i] ti xttl[i]

unset key
# --- Rvv ---
set ylabel "R_{vv}/u_{/Symbol t}^2"
plot dns u 1:dRvv w p pt 6 lc 'black' not, \
     dns u (2-$1):dRvv w p pt 6 lc 'black' not, \
     inlet u ($1/h):($6/Utau2) w l lw 2 lc 'black' not, \
     for [i=1:M] xfile(i) u ($1/h):($8/Utau2) w l lw 2 lc rgb xcol[i] not

# --- Rww ---
set ylabel "R_{ww}/u_{/Symbol t}^2"
plot dns u 1:dRww w p pt 6 lc 'black' not, \
     dns u (2-$1):dRww w p pt 6 lc 'black' not, \
     inlet u ($1/h):($8/Utau2) w l lw 2 lc 'black' not, \
     for [i=1:M] xfile(i) u ($1/h):($10/Utau2) w l lw 2 lc rgb xcol[i] not

# --- Ruv ---
set ylabel "R_{uv}/u_{/Symbol t}^2"
plot dns u 1:dRuv w p pt 6 lc 'black' not, \
     dns u (2-$1):(-column(dRuv)) w p pt 6 lc 'black' not, \
     inlet u ($1/h):($4/Utau2) w l lw 2 lc 'black' not, \
     for [i=1:M] xfile(i) u ($1/h):($6/Utau2) w l lw 2 lc rgb xcol[i] not

# --- U+ = U/Utau (friction units, matches channel_poletto) ---
set ylabel "U^+ = U/u_{/Symbol t}"
plot dns u 1:(column(dU)*Ub/Utau) w p pt 6 lc 'black' not, \
     dns u (2-$1):(column(dU)*Ub/Utau) w p pt 6 lc 'black' not, \
     inlet u ($1/h):($9/Utau) w l lw 2 lc 'black' not, \
     for [i=1:M] xfile(i) u ($1/h):($2/Utau) w l lw 2 lc rgb xcol[i] not

# --- L (DNS input only) ---
set ylabel "L/h"
set label 1 "DNS input only" at graph 0.05,0.9 left
plot dns u 1:dL w p pt 6 lc 'black' not, \
     dns u (2-$1):dL w p pt 6 lc 'black' not
unset label 1

unset multiplot
print "wrote cmp_streamwise.png"
