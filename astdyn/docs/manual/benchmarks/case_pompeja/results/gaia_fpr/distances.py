"""Distance of each state of states.txt from Horizons and from AstDyS."""
import math

AU_KM = 149597870.7
DAY_S = 86400.0
rows = {}
for line in open("states.txt"):
    if line.startswith("#"):
        continue
    name, *values = line.split()
    rows[name] = [float(v) for v in values]

def distance(a, b):
    position_km = math.dist(a[:3], b[:3]) * AU_KM
    velocity_mm_s = math.dist(a[3:], b[3:]) * AU_KM / DAY_S * 1e6
    return position_km, velocity_mm_s

for name, state in rows.items():
    to_jpl = distance(state, rows["horizons_jpl151"])
    to_astdys = distance(state, rows["astdys_start"])
    print(f"{name:18s} JPL {to_jpl[0]:8.2f} km {to_jpl[1]:6.2f} mm/s"
          f"   AstDyS {to_astdys[0]:8.2f} km")
