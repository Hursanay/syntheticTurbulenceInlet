# Streamwise development of the skin-friction coefficient Cf(x) along the
# bottom and top walls, against the equilibrium target Cf_target = 2*(u_tau/Ub)^2.
# The Cf_x_bottom / Cf_x_top function objects sample the spanwise-averaged
# time-mean (kinematic) wall shear stress <tau_w>_t; here we form
#     Cf = 2*mag(<tau_w>_t)/Ub^2.
# Run after prep.py + postProcess.  Produces cmp_cf.png.

load "params.gp"

ppb  = "../postProcessing/Cf_x_bottom"
ppt  = "../postProcessing/Cf_x_top"
# Latest time directory (cumulative time average) -- auto-detected.
TIME = system("ls -v ".ppb." | grep -E '^[0-9]' | tail -1 | tr -d /")

# cols: 1=x 2,3,4 = wallShearStressMean (x,y,z).  axis=x + interpolate=no -> no
# thickness column.  Cf = 2*|<tau_w>_t|/Ub^2 (tau_w kinematic, so /Ub^2 not /(rho Ub^2)).
bot = ppb."/".TIME."/patchCutLayerAverage.xy"
top = ppt."/".TIME."/patchCutLayerAverage.xy"
Cf(tx,ty,tz) = 2.0*sqrt(tx*tx + ty*ty + tz*tz)/(Ub*Ub)

# Equilibrium target: Cf = 2*(u_tau/Ub)^2.
Cf_target = 2.0*(Utau/Ub)**2

set terminal pngcairo size 1100,650 enhanced font "Helvetica,12"
set pointsize 0.5
set grid
set output "cmp_cf.png"

set title "Channel: spanwise-averaged skin friction C_f(x) (Re_{/Symbol t}=395), t=".TIME
set xlabel "x/h"
set ylabel "C_f = 2{/Symbol t}_w/U_b^2"
set key top right samplen 2 spacing 1.2

plot Cf_target w l lw 2 dt 2 lc rgb '#000000' ti sprintf('target 2(u_{/Symbol t}/U_b)^2 = %.5f', Cf_target), \
     bot u 1:(Cf($2,$3,$4)) w l lw 2 lc rgb '#1f77b4' ti 'bottom wall', \
     top u 1:(Cf($2,$3,$4)) w l lw 2 lc rgb '#d62728' ti 'top wall'

print "wrote cmp_cf.png"
