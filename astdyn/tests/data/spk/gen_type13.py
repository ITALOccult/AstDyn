# Usage: python3 gen_type13.py type13_de440s.bsp type13_de440s_ref.txt (needs spiceypy)
# Test fixture: SPK type 13 segments of real DE440s states (Mars and Jupiter
# barycentres w.r.t. the SSB, daily, 110 states so the epoch directory is
# present), written with SPICE spkw13; reference states from SPICE spkezr.
import spiceypy as s, os, sys
de = '/home/claude/data/ephemerides/de440s.bsp'
out = sys.argv[1]; ref = sys.argv[2]
s.furnsh(de)
t0 = (2461041.5 - 2451545.0) * 86400.0  # 2026-01-01 0h TDB
n = 110; step = 86400.0
epochs = [t0 + i*step for i in range(n)]
if os.path.exists(out): os.remove(out)
h = s.spkopn(out, 'astdyn type13 test', 0)
for body, degree in ((4, 7), (5, 9)):
    states = [s.spkgeo(body, et, 'J2000', 0)[0] for et in epochs]
    s.spkw13(h, body, 0, 'J2000', epochs[0], epochs[-1], 'B%d' % body, degree, n, states, epochs)
s.spkcls(h)
s.kclear()
s.furnsh(out)
with open(ref, 'w') as f:
    f.write('# body et x y z vx vy vz (km, km/s), SPICE N0067 spkgeo on the type 13 file\n')
    for body in (4, 5):
        for et in [epochs[0], epochs[0]+0.5*step, epochs[1], epochs[7]+0.37*step, epochs[60]+0.5*step, epochs[101]+0.25*step, epochs[105], epochs[-2]+0.9*step, epochs[-1]]:
            st = s.spkgeo(body, et, 'J2000', 0)[0]
            f.write('%d %.17g %s\n' % (body, et, ' '.join('%.17g' % v for v in st)))
