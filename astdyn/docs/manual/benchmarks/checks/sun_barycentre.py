"""Distance of the Sun from the solar-system barycentre, 2000-2050, de440s.
usage: python sun_barycentre.py de440s.bsp"""
import sys
import numpy as np
from jplephem.spk import SPK

AU_KM = 149597870.7
kernel = SPK.open(sys.argv[1])
jd = np.arange(2451544.5, 2469807.5, 1.0)  # 2000-01-01 .. 2050-01-01
sun = kernel[0, 10].compute(jd)
r_au = np.linalg.norm(sun, axis=0) / AU_KM
print(f"|Sun - SSB| 2000-2050: min {r_au.min():.5f} AU, max {r_au.max():.5f} AU")
