"""HD 22946 b, c, d: weights from public ESPRESSO velocities.   python3 hd22946/fit.py   (about a minute; needs numpy and pandas)
Periods and transit times are fixed by TESS (Garai et al. 2023). One signed swing K per planet, circular orbits, a free zero point per instrument block, one trend, free extra scatter."""
import sys,numpy as np,pandas as pd
P=[4.040295,9.573083,47.42489]; T0=[2458385.7321,2459161.60861,2459136.5372]; M,eM=1.098,.040; RP=[(1.362,.040),(2.328,.039),(2.607,.060)]; N='bcd'; rng=np.random.default_rng(22946)
me=lambda K,p:K/.0894583*(p/365.25)**(1/3)*M**(2/3)   # Earths, edge-on
def nightly(d,cols=()):
    o=[]
    for b,q in d.groupby('blk'):
        q=q[q.e<3*q.e.median()]; q=q[abs(q.v-q.v.median())<15]
        for n,z in q.groupby(np.floor(q.t-.1)): w=1/z.e**2; o.append(dict(blk=b,t=np.average(z.t,weights=w),v=np.average(z.v,weights=w),e=max(w.sum()**-.5,.1),**{c:np.average(z[c],weights=w) for c in cols}))
    d=pd.DataFrame(o).sort_values('t').reset_index(drop=True); c=d.blk.value_counts(); return d[d.blk.isin(c[c>=4].index)].reset_index(drop=True)
def dace():
    d=pd.read_csv('hd22946/velocities.csv'); d=d[d.source_product_file_ext.notna()&d.drs_qc.astype(str).ne('False')&(d.rv_err>0)]; t=d.rjd+2400000; cols=['ccf_fwhm','ccf_bispan','ccf_contrast','spectro_smw','spectro_halpha','spectro_na']
    return nightly(pd.DataFrame(dict(t=t,v=d.rv,e=d.rv_err,blk=np.where(d.instrument_name!='ESPRESSO19','E18',np.where(t<2459200,'E19a','E19b')),**{c:d[c] for c in cols})),cols)
def other(c,ec):
    d=pd.read_csv('hd22946/velocities_second_third.csv'); d=pd.DataFrame(dict(t=d.bjd,v=d[c],e=d[ec],blk=d.block)); d['v']-=d.groupby('blk').v.transform('median'); return nightly(d)
def gls(X,v,C):
    L=np.linalg.cholesky(C); A=np.linalg.solve(L,X); y=np.linalg.solve(L,v); F=np.linalg.inv(A.T@A); b=F@(A.T@y); r=y-A@b; return b,F,-.5*r@r-np.log(np.diag(L)).sum()+.5*np.linalg.slogdet(F)[1]
def design(d,P=P,T0=T0): x=(d.t-d.t.mean())/np.ptp(d.t); return np.c_[np.array([-np.sin(2*np.pi*(d.t.values-t)/p) for p,t in zip(P,T0)]).T,np.array([(d.blk==b)*1. for b in sorted(d.blk.unique())]).T,x]
def avg(R): l=np.array([r[2] for r in R]); w=np.exp(l-l.max()); w/=w.sum(); m=sum(a*r[0][:3] for a,r in zip(w,R)); return m,np.sqrt(sum(a*(np.diag(r[1])[:3]+r[0][:3]**2) for a,r in zip(w,R))-m*m)
def white(d): X=design(d); v=d.v.values-d.v.mean(); return avg([gls(X,v,np.diag(d.e**2+j*j)) for j in np.geomspace(.3,30,40)])
def gp(d,n=1500):
    X=design(d); v=d.v.values-d.v.mean(); D=abs(d.t.values[:,None]-d.t.values[None]); R=[]
    for _ in range(n):
        a=2.3*np.exp(rng.uniform(-2.5,.9)); p=np.exp(rng.uniform(*np.log((4,80)))); l=p*np.exp(rng.uniform(0,np.log(6))); g=np.exp(rng.uniform(np.log(.3),np.log(2))); j=np.exp(rng.uniform(np.log(.2),np.log(4.6)))
        try: R.append(gls(X,v,a*a*np.exp(-D**2/2/l**2-np.sin(np.pi*D/p)**2/2/g**2)+np.diag(d.e**2+j*j)))
        except np.linalg.LinAlgError: pass
    return avg(R)
def show(t,m,s): print('%-34s'%t+'   '.join('%s K %.2f+-%.2f, %.1f+-%.1f Earths'%(n,a,b,me(a,p),me(b,p)) for n,a,b,p in zip(N,m,s,P)),flush=True)
if __name__=='__main__':
    d=dace(); print(len(d),'nights',dict(d.blk.value_counts())); m0,s0=white(d); show('official velocities (DACE)',m0,s0)
    md=d.t[d.blk=='E19b'].median()
    for t,k in(('  first half',d.t<md),('  second half',d.t>=md)):
        q=d[k]; c=q.blk.value_counts(); show(t,*white(q[q.blk.isin(c[c>=4].index)].reset_index(drop=True)))
    show('ESO header velocities',*white(other('eso_header_m_s','eso_header_err'))); show('our own template matching',*white(other('own_template_m_s','own_template_err'))); show('with star noise (GP)',*gp(d))
    n=200000; K=rng.normal(m0,s0,(n,3))
    for i,x in enumerate(N): w=K[:,i]/.0894583*(P[i]/365.25)**(1/3)*rng.normal(M,eM,n)**(2/3); r=5.513*w/rng.normal(*RP[i],n)**3; print(x,'mass %.1f (%.1f to %.1f) Earths   density %.1f (%.1f to %.1f) g/cm3'%(*np.percentile(w,[50,16,84]),*np.percentile(r,[50,16,84])))
    X=design(d); v=d.v.values-d.v.mean(); W=1/np.sqrt(d.e.values**2+2.3**2); hit=np.zeros(3); n=20000   # wrong period and wrong time for one planet at a time, the others kept
    for i in range(3):
        Z=np.delete(X,i,1)*W[:,None]; Q=np.linalg.qr(Z)[0]; y=v*W; y=y-Q@(Q.T@y); f=rng.uniform(.6,1.6,n); f=np.where(abs(f-1)<.03,1.1,f)*P[i]; S=-np.sin(2*np.pi*(d.t.values[None]-T0[i]-rng.uniform(0,1,n)[:,None]*f[:,None])/f[:,None])*W; S=S-(S@Q)@Q.T; z=(S@y)/np.sqrt((S*S).sum(1)); s=X[:,i]*W; s=s-Q@(Q.T@s); hit[i]=(z>=(s@y)/np.sqrt(s@s)).sum()
    print('wrong orbits with a swing as significant, of %d: b %d, c %d, d %d'%(n,*hit))
