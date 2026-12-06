"""Spostamento della traccia d'ombra a terra fra due esecuzioni di event_path
(stessi istanti, punto per punto), per tipo di linea; distanza su ellissoide
WGS84 con pyproj se disponibile, altrimenti sfera di 6371 km."""
import math, sys
def load(path):
    pts = {}
    for line in open(path):
        if line.startswith("punto"):
            _, k, kind, lat, lon = line.split()
            pts[int(k)] = (int(kind), float(lat), float(lon))
    return pts
try:
    from pyproj import Geod
    geod = Geod(ellps="WGS84")
    dist = lambda a, b: geod.inv(a[2], a[1], b[2], b[1])[2]
except ImportError:
    def dist(a, b):
        p1, p2 = math.radians(a[1]), math.radians(b[1]); dl = math.radians(b[2] - a[2])
        return 6371000 * math.acos(min(1, math.sin(p1)*math.sin(p2) + math.cos(p1)*math.cos(p2)*math.cos(dl)))
before, after = load(sys.argv[1]), load(sys.argv[2])
names = {0: "centro", 1: "bordo N", 2: "bordo S", 3: "1sigma N", 4: "1sigma S"}
for kind in sorted({v[0] for v in before.values()}):
    d = [dist(before[k], after[k]) for k in before if before[k][0] == kind and k in after]
    print(f"{names.get(kind, kind):9s} punti {len(d):4d}  spostamento medio {sum(d)/len(d):7.2f} m  max {max(d):7.2f} m")
