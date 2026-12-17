import collections,statistics as st, datetime
def mjd(y,m,d):
    return (datetime.date(y,m,1)-datetime.date(1858,11,17)).days + d-1
rwo={}
for l in open('/home/claude/pr7/astdyn/tools/203.rwo'):
    q=l.split()
    if len(q)<20 or q[0]!='203' or q[2]=='s': continue
    try: t=mjd(int(q[3]),int(q[4]),float(q[5]))
    except: continue
    rwo[round(t,4)]=(float(q[14]),float(q[22]),q[-2],q[-4])
dec=collections.defaultdict(list); miss=0
for o in (l.split() for l in open(__import__('sys').argv[1] if len(__import__('sys').argv)>1 else 'ours.txt')):
    k=round(float(o[1]),4)
    if k not in rwo: miss+=1; continue
    rr,dr,sel,code=rwo[k]
    if sel!='1': continue
    y=int(1858.9+float(o[1])/365.25)
    dec[(y//10)*10].append((float(o[2])-rr,float(o[3])-dr,o[0]))
print('miss',miss)
for k in sorted(dec):
    v=dec[k]; print(k,len(v),'dRA med %.3f  dDec med %.3f'%(st.median(a for a,b,c in v),st.median(b for a,b,c in v)))
