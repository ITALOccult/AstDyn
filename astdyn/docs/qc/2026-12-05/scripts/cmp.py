import numpy as np, re, sys
S = sys.argv[1]
MJDS = [61020,61110,61140,61170,61200,61230,61260,61290,61380]
months = {m:i+1 for i,m in enumerate('Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split())}
from astropy.time import Time
def astdys(n):
    out = {}
    for l in open(f'{S}/astdys/{n}.eph'):
        m = re.match(r'\s*(\d+) (\w{3}) (\d{4})\s+0:00\s+(\d+) (\d+) ([\d.]+)\s+([+-])(\d+) (\d+) ([\d.]+)\s.*?\s([\d.]+)\s+([\d.]+)\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[\d.]+"', l)
        if not m: continue
        d,mo,y,h,mi,s,sg,dd,dm,ds,R,Delta = m.groups()
        mjd = round(Time(f'{y}-{months[mo]:02d}-{int(d):02d}', scale='utc').mjd)
        ra = (int(h)+int(mi)/60+float(s)/3600)*15
        de = (int(dd)+int(dm)/60+float(ds)/3600)*(1 if sg=='+' else -1)
        out[mjd] = (ra, de, float(Delta))
    return out
def sep(r1,d1,r2,d2):
    dra = ((r1-r2+180)%360-180)*np.cos(np.radians(d2))*3.6e6; dde=(d1-d2)*3.6e6
    return np.hypot(dra,dde)
rows = {}
for l in open(f'{S}/astdys/three.txt'):
    f = l.split()
    n, t, ok = f[0], float(f[1]), int(f[3])
    rows.setdefault(n, []).append((t, ok, *map(float, f[4:7]), *map(float, f[8:11]), *map(float, f[12:15])))
print('obj   MJD    AstDyS-Hor  AstDyS-AstDyn(eq1)  AstDyS-AstDyn(JPL)  Hor-AstDyn(eq1)  Delta(AstDyS-Hor) [mas,mas,mas,mas,km]')
for n in ['9091','1','2','433','101955','420248']:
    A = astdys(n)
    for (t, ok, rh, dh, sh, rj, dj, sj, re_, de_, se), m in zip(rows[n], MJDS):
        ra, de, D = A[m]
        print(f'{n:>6} {m} {sep(ra,de,rh,dh) if ok==0 else float("nan"):9.1f} {sep(ra,de,re_,de_):12.1f} {sep(ra,de,rj,dj):16.1f} {sep(re_,de_,rh,dh) if ok==0 else float("nan"):14.1f}   {(D-sh)*1.495978707e8:+9.0f}')
