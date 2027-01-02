import sys; part=sys.argv[1]; sys.argv=['x']; exec(open('exo/lead.py').read().split("if __name__=='__main__'")[0]); M=1.07
o=load('HD146817'); o['v']-=o.v.median(); bad=(abs(o.bi-o.bi.median())>100); print('dropped nights',o[bad][['t','v','fw','bi','co']].round(3).values.tolist()) if part=='a' else None; o=o[~bad].reset_index(drop=True)
def fit(d,P=[2660.],n=14,wd=.25,tr=True,x0=None):
    s=S(d,trend=tr)
    for _ in range(4): q,X=s.fit(P,n=n,wd=wd,x0=x0); b,_,r=s.lin(X); s.jit(r)
    return s,q,X,b,r
def peri(x,near=58700): P=np.exp(x[0]); t0=57000+P*x[3]; return t0+P*np.round((near-t0)/P)
D=lambda q,b:'P %.0f e %.2f K %.1f msini %.2f periastron MJD %.0f next %.0f trend %.1f'%(np.exp(q.x[0]),q.x[1]**2+q.x[2]**2,abs(b[0]),msini(np.exp(q.x[0]),q.x[1]**2+q.x[2]**2,abs(b[0]),M),peri(q.x),peri(q.x)+np.exp(q.x[0]),b[-1])
if part=='a':
    for lab,d,tr in(('all',o,True),('all, no trend',o,False),('without C98',o[o.ins!='C98'],True),('without C07',o[o.ins!='C07'],True),('C14+C24 only',o[o.ins.isin(['C14','C24'])],False),('before 2014-11 (C98+C07)',o[o.ins.isin(['C98','C07'])],False)):
        d=d.reset_index(drop=True); s,q,X,b,r=fit(d,tr=tr); c0=(s.lin(None)[1]**2).sum(); print(f'{lab}: n {len(d)}',D(q,b) if tr else D(q,np.r_[b,0]),'chi2 %.0f -> %.0f'%(c0,2*q.cost),{g:round(float(r[(d.ins==g).values].std()),1) for g in s.G})
if part=='b':
    s,q,X,b,r=fit(o); rng=np.random.default_rng(3); B=[]
    for j in range(300):
        v=s.v-r+rng.normal(size=len(r))*s.sg; q2,X2=s.fit([2660.],n=1,v=v,x0=q.x,wd=.25,seed=j); b2=s.lin(X2,v)[0]; P=np.exp(q2.x[0]); e=q2.x[1]**2+q2.x[2]**2; B.append([P,e,abs(b2[0]),msini(P,e,abs(b2[0]),M),peri(q2.x),peri(q2.x)+P,b2[-1],(M*(P/365.25)**2)**(1/3)])
    B=np.array(B); np.save('exo/leads/hd146817_boot.npy',B); [print('%s %.3f (68%% %.3f to %.3f; 95%% %.3f to %.3f)'%(n,*np.percentile(B[:,i],[50,16,84,2.5,97.5]))) for i,n in enumerate(['P','e','K','msini','last periastron','next periastron','trend','a'])]
if part=='c':
    s,q,X,b,r=fit(o); g0=.5*((s.lin(None)[1]**2).sum()-2*q.cost); G=[]; rng=np.random.default_rng(9); 0
    P=np.exp(np.linspace(np.log(30),np.log(9000),260))
    for k in range(25):   # shuffled nights inside each era, eccentric orbits allowed, whole period range
        v=s.v.copy()
        for g in s.G: m=np.where(o.ins==g)[0]; v[m]=s.v[rng.permutation(m)]
        z=S(o); z.sg=np.hypot(o.s.values,np.array([max(np.std(v[(o.ins==g).values]),5) for g in s.G])[[s.G.index(g) for g in o.ins]]); c0=(z.lin(None,v)[1]**2).sum(); W=[]
        for p in P: A=np.c_[np.cos(TAU*z.t/p),np.sin(TAU*z.t/p)]; W.append((z.lin(A,v)[1]**2).sum())
        for i in np.argsort(W)[:3]: qq,_=z.fit([P[i]],n=3,v=v,wd=.08,seed=k); W.append(2*qq.cost)
        G.append(.5*(c0-min(W)))
    z=S(o); z.sg=np.hypot(o.s.values,np.array([max(np.std(s.v[(o.ins==g).values]),5) for g in s.G])[[s.G.index(g) for g in o.ins]]); qq,_=z.fit([2660.],n=8,wd=.25); print('gain with the same loose errors: real %.1f, shuffles max %.1f median %.1f'%(.5*((z.lin(None)[1]**2).sum()-2*qq.cost),max(G),np.median(G)),'; gain with fitted errors %.1f'%g0)
if part=='d':
    s,q,X,b,r=fit(o); orb=b[0]*X[:,0]
    for g in s.G: m=(o.ins==g).values; print(g,m.sum(),{c:(round(float(np.corrcoef(o[c][m],orb[m])[0,1]),2),round(float(np.corrcoef(o[c][m],r[m])[0,1]),2)) for c in('fw','bi','co')},'(with orbit, with leftover)')
    for P2 in(200.,420.,900.,5300.,7500.):
        q2,X2=s.fit([np.exp(q.x[0]),P2],n=10,wd=.3); b2=s.lin(X2)[0]; print('second orbit near %.0f: P %.0f K %.1f gain %.1f'%(P2,np.exp(q2.x[4]),abs(b2[1]),q.cost-q2.cost))
