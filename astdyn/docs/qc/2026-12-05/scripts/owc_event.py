"""Evento OWC generico: grandezze OWC ricavate dall'XML reale
(formato occelmnt, documentato in astdyn/include/astdyn/astrometry/OccultationEvent.hpp:
<Elements> source, duration, year, month, day, UT at closest, x, y, dX, dY, d2X, d2Y, d3X, d3Y
in raggi terrestri e ore) e stella OWC contro Gaia DR3 del catalogo locale.
Uso: python3 -I owc_event.py <xml> <gaia_dr3_occult_pro.db> <source_id Gaia DR3> <JD 0h UT del giorno>"""
import math, re, sqlite3, sys

xml = open(sys.argv[1]).read()
field = lambda tag: re.search(rf"<{tag}>(.*?)</{tag}>", xml).group(1).split(",")
el, star, obj, err = field("Elements"), field("Star"), field("Object"), field("Errors")
R_EARTH = 6378.137
dur, ut0 = float(el[1]), float(el[5])
X, Y, dX, dY, d2X, d2Y, d3X, d3Y = map(float, el[6:14])
pos = lambda t: (X + dX*t + d2X*t*t + d3X*t**3, Y + dY*t + d2Y*t*t + d3Y*t**3)
vel = lambda t: (dX + 2*d2X*t + 3*d3X*t*t, dY + 2*d2Y*t + 3*d3Y*t*t)
t = -(X*dX + Y*dY) / (dX*dX + dY*dY)
for _ in range(20):  # Newton su d/dt (x^2+y^2)/2
    (px, py), (vx, vy) = pos(t), vel(t)
    ax, ay = 2*d2X + 6*d3X*t, 2*d2Y + 6*d3Y*t
    t -= (px*vx + py*vy) / (vx*vx + vy*vy + px*ax + py*ay)
px, py = pos(t); vx, vy = vel(t)
impact_km = math.hypot(px, py) * R_EARTH
speed = math.hypot(vx, vy) * R_EARTH / 3600
tca = (ut0 + t) * 3600
print(f"UT di riferimento {ut0} h = {int(ut0*60):02d}:{ut0*3600-60*int(ut0*60):05.2f}")
print(f"sqrt(x^2+y^2) all'ora di riferimento = {math.hypot(X,Y):.7f} R = {math.hypot(X,Y)*R_EARTH:.2f} km")
print(f"minimo: t = {t*3600:+.3f} s, TCA = 00:{int(tca//60):02d}:{tca%60:05.2f} UT, impatto = {impact_km:.2f} km")
print(f"velocita' dell'ombra = {speed:.3f} km/s; durata = diametro {obj[3]} km / v = {float(obj[3])/speed:.3f} s (OWC {dur} s)")
print(f"Errors: path_widths {err[0]}, major {err[1]}\", minor {err[2]}\", PA {err[3]}, 1sigma {err[4]}\" "
      f"= {float(err[4])*1000:.1f} mas = {float(err[4])/206264.806*float(obj[4])*149597870.7:.2f} km a {obj[4]} AU, base {err[5]}")
ra_owc, dec_owc = float(star[1])*15, float(star[2])
gaia = sqlite3.connect(sys.argv[2]).execute(
    "select ra,dec,pmra,pmdec,plx from stars where sid=?", (int(sys.argv[3]),)).fetchone()
ra, dec, pmra, pmdec, plx = gaia
years = (float(sys.argv[4]) + tca/86400 - 2457389.0) / 365.25   # J2016.0 -> evento
ra_e = ra + pmra*years/3.6e6/math.cos(math.radians(dec)); dec_e = dec + pmdec*years/3.6e6
dra = (ra_owc - ra_e)*math.cos(math.radians(dec))*3.6e6; ddec = (dec_owc - dec_e)*3.6e6
km_per_mas = float(obj[4])*149597870.7/206264806.2
print(f"stella OWC {ra_owc:.8f} {dec_owc:.7f}; Gaia DR3 propagata col moto proprio a {2016+years:.3f}: "
      f"{ra_e:.8f} {dec_e:.7f}; differenza {dra:+.3f} mas in RA*, {ddec:+.3f} mas in Dec = {math.hypot(dra,ddec)*km_per_mas:.3f} km")
