import numpy as np, sys
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric, solar_system_ephemeris
import astropy.units as u
lines = open(sys.argv[1]).read().split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
jd, P, V = [], [], []
for l in lines:
    f = [x.strip() for x in l.split(',')]
    jd.append(float(f[0])); P.append([float(x) for x in f[2:5]]); V.append([float(x) for x in f[5:8]])
jd, P, V = np.array(jd), np.array(P), np.array(V)          # JD UT, km, km/s (ICRF, geocentric, astrometric)
t_ut = Time(jd, format='jd', scale='utc')
# star: Gaia DR3 at J2016.0, propagate with space motion, then geocentric (parallax) direction
ra, dec, pmra, pmdec, plx = 103.2901068304, 24.8000769828, -1.2359185765409964, -1.8737109770532126, 0.79269784876649885
def star_dir(t, with_plx=True, with_pm=True):
    c = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, pm_ra_cosdec=(pmra if with_pm else 0)*u.mas/u.yr,
                 pm_dec=(pmdec if with_pm else 0)*u.mas/u.yr, distance=(1000/plx)*u.pc,
                 radial_velocity=0*u.km/u.s, obstime=Time(2016.0, format='jyear', scale='tcb'), frame='icrs')
    c2 = c.apply_space_motion(new_obstime=t.tdb)
    xs = c2.cartesian.xyz.to(u.km).value
    if with_plx:
        xs = xs - get_body_barycentric('earth', t.tdb).xyz.to(u.km).value
    return xs / np.linalg.norm(xs)
def solve(s):
    # fundamental plane basis
    z = s; k = np.array([0, 0, 1.0]); x = np.cross(k, z); x /= np.linalg.norm(x); y = np.cross(z, x)
    xi, eta = P @ x, P @ y
    # fine interpolation (quadratic over 1-min samples is ample)
    tt = (jd - jd[0]) * 86400.0
    cx, cy = np.polyfit(tt, xi, 3), np.polyfit(tt, eta, 3)
    ts = np.linspace(tt[0], tt[-1], 600001)
    d = np.hypot(np.polyval(cx, ts), np.polyval(cy, ts))
    i = np.argmin(d)
    vx, vy = np.polyval(np.polyder(cx), ts[i]), np.polyval(np.polyder(cy), ts[i])
    t = Time(jd[0] + ts[i] / 86400, format='jd', scale='utc')
    return d[i], t, np.hypot(vx, vy), np.degrees(np.arctan2(np.polyval(cx, ts[i]), np.polyval(cy, ts[i])))
tmid = t_ut[len(t_ut)//2]
for label, kw in [('completo', {}), ('senza parallasse', {'with_plx': False}), ('senza moto proprio', {'with_pm': False})]:
    s = star_dir(tmid, **kw)
    d, t, v, pa = solve(s)
    print(f'{label:20s} impatto {d:8.1f} km  TCA {t.iso} UT  v {v:.3f} km/s')
s0 = star_dir(tmid); dist = np.linalg.norm(P[len(P)//2])
print('distanza geocentrica %.5f AU; 1 km = %.4f mas' % (dist/1.495978707e8, 1/dist*206264806.247))
