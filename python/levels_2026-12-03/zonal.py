#!/usr/bin/env python3
"""Read fields of a zonal (lat x level) VTK slice. python3 zonal.py FILE j levels... ; prints a level table at latitude row j."""
import sys, vtk
from vtk.util.numpy_support import vtk_to_numpy
r = vtk.vtkStructuredGridReader(); r.SetFileName(sys.argv[1]); r.ReadAllScalarsOn(); r.Update()
g = r.GetOutput(); nx, ny, _ = g.GetDimensions()        # nx = 181 latitudes (fast), ny = 41 levels
pd = g.GetPointData()
def f(name): return vtk_to_numpy(pd.GetArray(name)).reshape(ny, nx)
j = int(sys.argv[2]); levels = [int(x) for x in sys.argv[3:]]
names = ["Temperature", "Pressure_bar", "WaterVapour", "CloudWater", "CloudIce", "HumidityRel", "FluidPhase", "S_c_c", "S_c", "S_i", "S_v"]
F = {n: f(n) for n in names}
print("lev " + " ".join("%12s" % n for n in names))
for i in levels: print("%3d " % i + " ".join("%12.4g" % F[n][i, j] for n in names))
