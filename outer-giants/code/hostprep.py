# nightly speeds of a host star with the known inner planet removed -> exo/out/<star>.csv for jfit.py; also HARPS activity check. H15 offset free (+-30 m/s)
import sys,os; star,P=sys.argv[1:3]; sys.argv=[sys.argv[0],star,P]; exec(open('exo/hostrv.py').read().split("if __name__=='__main__'")[0])
o=load(); k=[(float(x),float(w)) for x,w in zip(P.split(','),os.environ.get('W',','.join(['.03']*9)).split(','))]; L0,_,_,B0,F0=run(o,k,0); best=None
for c,w in((3500,1.2),(15500,1.35)):
    R=run(o,k+[(c,w)],0,16); print('outer start %d: gain %.1f'%(c,R[0]-L0)); show(R[3],R[4],len(k)+1); best=R if best is None or R[0]>best[0] else best
L2=run(o,k,2); print('parabola gain %.1f, line gain %.1f'%(L2[0]-L0,run(o,k,1)[0]-L0)); L,J,r,B,F=best; inner=F.A[:,:2*len(k)]@F.b[:2*len(k)]; n0=2*len(k); slow=F.A[:,n0:n0+2]@F.b[n0:n0+2]
print('offsets',dict(zip(sorted(o.g.unique()),F.b[-o.g.nunique():].round(1)))); sg=np.hypot(o.e,o.g.map(J))
for c in('fw','bi','co'):
    for g in('C98','C07','C14','H03','H15'):
        m=(o.g==g)&np.isfinite(o[c]); 
        if m.sum()>8: a=o[c][m]-o[c][m].median(); print('   %s %s: correlation with slow signal %.2f, with residual %.2f, scatter %.1f'%(c,g,np.corrcoef(a,slow[m])[0,1],np.corrcoef(a,r[m])[0,1],a.std()),end=';')
    print()
# gain when width and bisector enter as linear terms
def act(o,st):
    sg=np.hypot(o.e.values,4.)
    for _ in range(3):
        F=Fit(o,sg); X=[]
        for c in('fw','bi'):
            for G in('C','H'): a=(o[c]-o.groupby('g')[c].transform('median')).where(o.g.str[0]==G,0).fillna(0).values; X.append(a/(a.std()+1e-9))
        n=F.B.shape[1]; F.B=np.c_[np.array(X).T,F.B]; F.pr=np.r_[np.full(len(X),1/50.),F.pr]; Bb=F.best(st,0,12); L,J,r=lnl(o,F,Bb,len(st),0); sg=np.hypot(o.e.values,o.g.map(J).values)
    return L
a0,a1=act(o,k),max(act(o,k+[(15500,1.35)]),act(o,k+[(3500,1.2)])); print('with width and bisector terms: gain %.1f'%(a1-a0))
pd.DataFrame(dict(ins=o.g,t=o.t,v=o.v-inner,s=o.e)).to_csv(f'exo/out/{star}.csv',index=False)
