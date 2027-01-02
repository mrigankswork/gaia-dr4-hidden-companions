import sys; key,rot=sys.argv[1],float(sys.argv[2]); base=[float(x) for x in sys.argv[3].split(',')]; sys.argv=['x',key]; exec(open('gpper.py').read().split('z0s=[')[0].replace('2<z[3]<60','%f<z[3]<%f'%(rot-.5,rot+.5))); import itertools
z0s=[np.array([.5,np.log(v.std()),np.log(20),rot,-.6]),np.array([.5,2.7,3.5,rot,-.3])]; f0=fit((),z0s).fun
def al(p): 
    o=[('',p)]
    for nm,y in (('+1/yr',1/365.25),('-1/yr',-1/365.25),('1/day-',None),('1/day+',0)):
        q=1/p+y if y not in (None,0) else (1.00274-1/p if y is None else 1.00274+1/p); o.append((nm,1/q))
    return o
def best(ps,it=(0,.002,-.002,.004,-.004,.007,-.007)):
    b=None
    for d in it:
        m=fit(tuple(p*(1+d*(p/50)) if p>2 else p*(1+d*p/50) for p in ps),z0s[:1] if b is not None and m is not None else z0s)
        if b is None or m.fun<b[0]: b=(m.fun,tuple(p*(1+d*(p/50)) if p>2 else p*(1+d*p/50) for p in ps))
    return b
R_=[]
if len(base)==1: L=[(a,) for a in al(base[0])]
else: L=[c for c in itertools.product(al(base[0]),al(base[1])) if c[0][0]=='' or c[1][0]=='']
for c in L: b=best([x[1] for x in c]); R_.append((f0-b[0],' & '.join('%.4g%s'%(p,(' ('+x[0]+')') if x[0] else '') for p,x in zip(b[1],c))))
for g,nm in sorted(R_,reverse=True): print(key,'gain %.1f  %s'%(g,nm))
