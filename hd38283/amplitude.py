# run predict.py for circ and ecc first:  python3 amplitude.py <tinney2011|wittenmyer2013>
# how large is the swing HARPS sees at the orbit predicted from the AAT?  And is exactly one year as good for the AAT?
import sys; SET=sys.argv[1]; sys.argv=['x','x',SET]; exec(open('predict.py').read().split("if __name__")[0])
for m in('ecc','circ'):
    S=np.load('post_%s_%s.npy'%(m,SET))[::8]
    for which in('mlc','drs'):
        t,v,e=harps(which); C=curve(S,t,m)/S[:,1:2]; w=1/(e*e+9.); K=[];
        for c in C: A=np.c_[np.ones(len(t)),c]; M=np.linalg.inv(A.T@(A*w[:,None])); q=M@(A.T@(v*w)); K.append((q[1],M[1,1]**.5))
        K=np.array(K); x=K[:,0]+rng.normal(size=len(K))*K[:,1]; d=S[:,1]-x; print(SET,m,which,'HARPS K at the predicted orbit %.1f +- %.1f (AAT %.1f +- %.1f); share of draws where HARPS reaches the AAT value: %.4f'%(np.mean(x),np.std(x),S[:,1].mean(),S[:,1].std(),np.mean(d<0)))
t,v,e=harps('mlc'); best=[]   # largest circular planet allowed at any phase, 350-375 d
w=1/(e*e+9.)
for P in np.arange(350,376,2.5):
    A=np.c_[np.ones(len(t)),np.cos(2*np.pi*t/P),np.sin(2*np.pi*t/P)]; M=np.linalg.inv(A.T@(A*w[:,None])); q=M@(A.T@(v*w)); z=q[1:]+rng.multivariate_normal([0,0],M[1:,1:],4000); best.append((np.hypot(*q[1:]),np.quantile(np.hypot(*z.T),.95)))
b=np.array(best); print('circular orbit, any phase, 350-375 d: best K %.1f to %.1f, 95%% limit at most %.1f'%(b[:,0].min(),b[:,0].max(),b[:,1].max()))
def top(P,P2=None):   # best AAT log-likelihood with the periods fixed (circular or two circular), jitter profiled
    X=[np.ones(len(ta))]+[f(2*np.pi*ta/p) for p in([P] if P2 is None else [P,P2]) for f in(np.cos,np.sin)]; X=np.array(X).T; o=-1e9
    for j in J: w=1/(ea**2+j*j); q=np.linalg.lstsq(X*w[:,None]**.5,va*w**.5,rcond=None)[0]; o=max(o,-.5*np.sum(w*(va-X@q)**2)+.5*np.log(w).sum())
    return o
G=np.arange(350,380,.25); l=np.array([top(P) for P in G]); print('AAT circular: best P %.2f, lnL lower by %.1f at 365.25'%(G[l.argmax()],l.max()-top(365.25))); H=np.arange(118,125,.1); z=max((top(P,Q),P,Q) for P in np.arange(358,370,.5) for Q in H); print('AAT two circular: best %.1f and %.1f, lnL lower by %.1f at 365.25 and 121.75'%(z[1],z[2],z[0]-top(365.25,121.75)))
