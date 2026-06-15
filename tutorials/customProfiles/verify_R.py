#!/usr/bin/env pvbatch
"""Verify that the BC reproduces the target Reynolds-stress tensor R.

After running this tutorial, the inlet patch's time-averaged <u'u'> is
extracted via the UPrime2Mean field written by the fieldAverage function
object. We area-average it over the inlet and compare with the user-
supplied R (the value set in 0/R).

Usage: pvbatch verify_R.py
"""
import os
import sys

import paraview.simple as ps

ps._DisableFirstRenderCameraReset()

case_dir = os.path.dirname(os.path.abspath(__file__))
case_name = os.path.basename(case_dir)
foam_file = os.path.join(case_dir, f"{case_name}.foam")
if not os.path.exists(foam_file):
    open(foam_file, "w").close()

reader = ps.OpenFOAMReader(FileName=foam_file)
reader.SkipZeroTime = 0
reader.UpdatePipeline()
available = list(reader.MeshRegions.Available)
inlet_key = next(r for r in available if r.endswith("/inlet"))
reader.MeshRegions = [inlet_key]
reader.UpdatePipeline()

times = reader.TimestepValues
last_t = times[-1] if times else 0.0
reader.UpdatePipeline(time=last_t)

merger = ps.MergeBlocks(Input=reader)
merger.UpdatePipeline(time=last_t)
d = ps.servermanager.Fetch(merger)
UP2_arr = d.GetCellData().GetArray("UPrime2Mean")
if UP2_arr is None:
    sys.exit("UPrime2Mean not found - did the run produce it?")
n = d.GetNumberOfCells()
avg = [0.0]*6
for i in range(n):
    t = UP2_arr.GetTuple(i)
    for k in range(6):
        avg[k] += t[k]/n

# ParaView returns symmTensor as (xx, yy, zz, xy, yz, xz)
xx, yy, zz, xy, yz, xz = avg
obs = (xx, xy, xz, yy, yz, zz)
target = (1.0, 0.2, 0.1, 0.5, 0.05, 0.3)  # value in 0/R

print(f"  t = {last_t}")
print(f"  observed <u'u'>  (xx,xy,xz,yy,yz,zz) = "
      f"({obs[0]:.4f}, {obs[1]:.4f}, {obs[2]:.4f}, "
      f"{obs[3]:.4f}, {obs[4]:.4f}, {obs[5]:.4f})")
print(f"  target R                            = "
      f"({target[0]:.4f}, {target[1]:.4f}, {target[2]:.4f}, "
      f"{target[3]:.4f}, {target[4]:.4f}, {target[5]:.4f})")

max_rel = max(abs(obs[k] - target[k])/max(abs(target[k]), 1e-9) for k in range(6))
print(f"  max relative error: {max_rel*100:.2f}%")
if max_rel < 0.10:
    print("  PASS (<10%)")
    sys.exit(0)
else:
    print("  FAIL")
    sys.exit(1)
