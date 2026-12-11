# Usage: python3 gen_type21.py type21_spice.bsp type21_spice_ref.txt (needs spiceypy)
# Test fixture: SPK type 21 written with SPICE N0067 spkw21_
# from constructed difference lines (MAXDIM 25 as in JPL Horizons files);
# reference states from SPICE spkgeo. The records are not an orbit: the
# test checks that SPKReader evaluates them exactly as SPICE does.
import ctypes, os, random, sys, spiceypy as s
from spiceypy.utils import libspicehelper as h
L = h.libspice
out = sys.argv[1]; ref = sys.argv[2]
random.seed(1)
maxdim = 25; dlsize = 4*maxdim + 11; n = 12
t0 = 8.2e8; step = 4*86400.0
recs = []; epochs = []
for i in range(n):
    tl = t0 + i*step
    r = [0.0]*dlsize
    r[0] = tl
    for j in range(maxdim): r[1+j] = step*(j+1)*0.37 + random.random()*1e4
    for k in range(3):
        r[maxdim+1+2*k] = 1e8*(k+1) + i*1e5
        r[maxdim+2+2*k] = 10.0*(k+1) + 0.01*i
    for k in range(3):
        for j in range(maxdim): r[maxdim+7+k*maxdim+j] = (random.random()-0.5)*1e-6/(j+1)**2
    kqmax1 = 16
    r[4*maxdim+7] = kqmax1
    r[4*maxdim+8] = 15; r[4*maxdim+9] = 14; r[4*maxdim+10] = 15
    recs += r; epochs.append(tl + step)
if os.path.exists(out): os.remove(out)
hd = s.spkopn(out, 'syn21', 0)
H = ctypes.c_int(hd); body = ctypes.c_int(2099942); cen = ctypes.c_int(10)
first = ctypes.c_double(t0); last = ctypes.c_double(epochs[-1])
N = ctypes.c_int(n); DL = ctypes.c_int(dlsize)
buf = (ctypes.c_double*len(recs))(*recs); ep = (ctypes.c_double*n)(*epochs)
L.spkw21_(ctypes.byref(H), ctypes.byref(body), ctypes.byref(cen), b'J2000', ctypes.byref(first), ctypes.byref(last), b'SYN', ctypes.byref(N), ctypes.byref(DL), buf, ep, ctypes.c_long(5), ctypes.c_long(3))
if s.failed(): print(s.getmsg('LONG',1840)); sys.exit(1)
s.spkcls(hd)
s.furnsh(out)
with open(ref,'w') as f:
    f.write('# body et x y z vx vy vz (km, km/s), SPICE N0067 spkgeo on the type 21 file\n')
    for et in [t0, t0+0.3*step, t0+step, t0+5.5*step, t0+8.01*step, t0+11.9*step, epochs[-1]]:
        st = s.spkgeo(2099942, et, 'J2000', 10)[0]
        f.write('2099942 %.17g %s\n' % (et, ' '.join('%.17g' % v for v in st)))
