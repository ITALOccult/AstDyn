import collections,statistics as st, datetime
def mjd(y,m,d): return (datetime.date(y,m,1)-datetime.date(1858,11,17)).days + d-1
rwo={}
for l in open('/home/claude/pr7/astdyn/tools/203.rwo'):
    q=l.split()
    if len(q)<20 or q[0]!='203' or q[2]=='s': continue
    try: t=mjd(int(q[3]),int(q[4]),float(q[5]))
    except: continue
    rwo[round(t,4)]=(float(q[14]),float(q[22]),q[-2],q[-4])
by=collections.defaultdict(list)
for o in (l.split() for l in open(__import__('sys').argv[1])):
    k=round(float(o[1]),4)
    if k not in rwo: continue
    rr,dr,sel,code=rwo[k]
    if sel!='1' or float(o[1])<55000: continue
    by[o[0]].append((float(o[2])-rr,float(o[3])-dr, rr, float(o[2])))
for c,v in sorted(by.items(), key=lambda kv:-len(kv[1]))[:12]:
    print(c,len(v),'dRA med %.3f dDec med %.3f | theirs RA med %.3f ours RA med %.3f'%(st.median(a[0] for a in v),st.median(a[1] for a in v),st.median(a[2] for a in v),st.median(a[3] for a in v)))
