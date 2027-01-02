import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); import numpy as np,pandas as pd
d=pd.read_csv('exo/out/HD136257.csv'); d=d[~d.t.between(60491,60493.5)]; t,v=d.t.values,d.v.values; I=sorted(d.ins.unique()); Z=np.array([(d.ins==i).values*1. for i in I]).T; x=(t-58000)/3000
def sc(Z,Pg,j,t=t,v=v,s=d.s.values):
    w=1/(s**2+j**2); W=np.sqrt(w)[:,None]; Q,_=np.linalg.qr(Z*W); y=v*W[:,0]; y=y-Q@(Q.T@y); o=[]
    for P in Pg:
        a=2*np.pi*t/P; X=np.c_[np.cos(a),np.sin(a)]*W; X=X-Q@(Q.T@X); b,*_=np.linalg.lstsq(X,y,rcond=None); o.append(.5*(y@y-((y-X@b)**2).sum()))
    return np.array(o),.5*(y@y)
Pg=np.exp(np.linspace(np.log(20),np.log(3000),4000)); rng=np.random.default_rng(1)
for nm,base in(('line',np.c_[Z,x]),('parabola',np.c_[Z,x,x*x])):
    o,c=sc(base,Pg,10.); k=[i for i in range(5,len(Pg)-5) if o[i]==o[max(0,i-60):i+61].max()]; k=sorted(k,key=lambda i:-o[i])[:5]
    m=[]; res=v-base@np.linalg.lstsq(base,v,rcond=None)[0]; fit=v-res
    for _ in range(100):
        q=np.concatenate([rng.permutation(np.where(d.ins==i)[0]) for i in I]); p=np.concatenate([np.where(d.ins==i)[0] for i in I]); u=v.copy(); u[p]=fit[p]+res[q]; m.append(sc(base,Pg[::4],10.,v=u)[0].max())
    print(nm,'chi2/2 before %.1f'%c,[(round(Pg[i],1),round(o[i],1)) for i in k],'shuffles best %.1f'%max(m))
# same inside C14+C24 only
m=d.ins.isin(['C14','C24']).values; o,c=sc(np.c_[Z[m][:,[I.index('C14'),I.index('C24')]],x[m],x[m]**2],Pg,10.,t[m],v[m],d.s.values[m]); k=sorted([i for i in range(5,len(Pg)-5) if o[i]==o[max(0,i-60):i+61].max()],key=lambda i:-o[i])[:4]; print('C14+C24 parabola before %.1f'%c,[(round(Pg[i],1),round(o[i],1)) for i in k])
for q in('fwhm','bis','con'):
    o,c=sc(np.c_[Z,x],Pg,{'fwhm':15,'bis':8,'con':.1}[q],v=d[q].values,s=np.zeros(len(t))); i=o.argmax(); j=abs(np.log(Pg/412))<.06; print(q,'top',round(Pg[i],1),round(o[i],1),'near 412 d',round(o[j].max(),1))
for s in('HD823','HD24045','HD361','HD149079','HD109252'):
    e=pd.read_csv(f'exo/out/{s}.csv'); z=e.groupby('ins').z.first(); print(s,{a:round(z[a]-z['C07'],1) for a in z.index if 'C07' in z.index and a[0]=='C'})
