# shuffle test with the SAME search for data and shuffles (12 starts, e<=.9, no gap between period ranges). usage: hostnull.py star P nshuf seed (env as hostrv.py)
import sys; n,seed=int(sys.argv[3]),int(sys.argv[4]); a=sys.argv[:]; sys.argv=[a[0],a[1],a[2],'0']; src=open('exo/hostrv.py').read().split("if __name__=='__main__'")[0].replace('.93)','.90)'); exec(src)
import json
o=load(); known=[(P,w) for P,w in zip(PK,WD)]; O=[(2000,.75),(15500,1.37)]
def gain(q): R=run(q,known,0,12); return max(run(q,known+[x],0,12)[0] for x in O)-R[0],R
g0,(L0,J,r,B,F)=gain(o); m0=F.A@F.b; rng=np.random.default_rng(seed); s=np.hypot(o.e,o.g.map(J)).values; G=[]
for k in range(n):
    q=o.copy(); z=(r/s).copy()
    for g in o.g.unique(): i=np.where(o.g==g)[0]; z[i]=z[rng.permutation(i)]
    q['v']=m0+z*s; G.append(round(gain(q)[0],2)); json.dump(dict(star=star,nights=len(o),data=round(g0,2),shuf=G),open(f'exo/out/null_{star}_{seed}.json','w'))
print(star,'data',round(g0,1),'shuffles',len(G),'max',max(G))
