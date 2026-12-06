import numpy as np, sys
sys.path.insert(0,'.')
from spk import SPK
AU=149597870.7; DAY=86400.0; K=0.01720209895
eps=np.radians(84381.448/3600); c,s=np.cos(eps),np.sin(eps); EQ2EC=np.array([[1,0,0],[0,c,s],[0,-s,c]])
names={1:'Ceres',2:'Pallas',3:'Juno',4:'Vesta',7:'Iris',10:'Hygiea',15:'Eunomia',16:'Psyche',31:'Euphrosyne',52:'Europa',65:'Cybele',87:'Sylvia',88:'Thisbe',107:'Camilla',511:'Davida',704:'Interamnia',134340:'Pluto'}
gm_iom={}
for l in open('../iom/iom_perturbers.csv').readlines()[1:]:
    f=l.strip().split(','); 
    if f[1]: gm_iom[int(f[1])]=float(f[4])
def eq1(n):
    for l in open(f'{n}.eq1'):
        if l.startswith(' EQU'): a,h,k,p,q,lam=map(float,l.split()[1:7])
        if l.startswith(' MJD'): mjd=float(l.split()[1])
    e=np.hypot(h,k); i=2*np.arctan(np.hypot(p,q)); Om=np.arctan2(p,q); vp=np.arctan2(h,k)
    om=vp-Om; M=np.radians(lam)-vp
    w=lambda x: np.degrees(x)%360
    return dict(a=a,e=e,i=np.degrees(i),om=w(om),Om=w(Om),M=w(M),mjd=mjd,n=np.degrees(K/a**1.5))
def kep(el,mjd):
    a,e=el['a'],el['e']; i,om,Om=map(np.radians,(el['i'],el['om'],el['Om']))
    M=np.radians(el['M']+el['n']*(mjd-el['mjd']))
    E=M
    for _ in range(50): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); r=a*(1-e*np.cos(E))
    x,y=r*np.cos(nu),r*np.sin(nu); cO,sO,co,so,ci,si=np.cos(Om),np.sin(Om),np.cos(om),np.sin(om),np.cos(i),np.sin(i)
    return np.array([(cO*co-sO*so*ci)*x+(-cO*so-sO*co*ci)*y,(sO*co+cO*so*ci)*x+(-sO*so+cO*co*ci)*y,so*si*x+co*si*y])
if __name__=='__main__':
    sb=SPK('/Users/michelebigi/.ioccultcalc/ephemerides/sb441-n16.bsp')
    epochs=[51544.5,60835.0,61200.0,61565.0,63000.0]
    print('%-11s'%'body'+''.join('%12s'%('d@%d'%e) for e in epochs)+'   [AU]')
    for n in names:
        el=eq1(n)
        if n==134340:
            print('%-11s'%names[n]+'   (non in sb441-n16)'); continue
        d=[]
        for t in epochs:
            p,_=sb.pos(2000000+n,(t-51544.5)*DAY); d.append(np.linalg.norm(EQ2EC@p/AU-kep(el,t)))
        print('%-11s'%names[n]+''.join('%12.2e'%x for x in d))
