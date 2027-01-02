"""second signal in HD 823? planet 1 refitted to first order at every trial period; CORALIE + HARPS, shuffles"""
import sys,numpy as np,pandas as pd; from scipy.optimize import least_squares
R='../../../release-exo/four-planets/'; sys.path.insert(0,R)
import os; 
ZERO={'C98':-51.,'C07':0.,'C14':2.5,'C24':8.}; TAU=2*np.pi
d=pd.read_csv(R+'data/HD823_CORALIE_nights.csv'); d['v']=d.velocity_ms-d.instrument.map(ZERO); d=d.rename(columns={'bjd_2400000':'t','formal_error_ms':'e','instrument':'g'})
h=pd.read_csv(R+'data/HD823_HARPS_nights.csv').rename(columns={'bjd_2400000':'t','formal_error_ms':'e','velocity_ms':'v'}).assign(g='H'); D=pd.concat([d[['t','v','e','g']],h[['t','v','e','g']]]).reset_index(drop=True); D['v']-=D.groupby('g').v.transform('median').where(D.g=='H',d.v.median())
t,v=D.t.values,D.v.values; G=sorted(D.g.unique()); Z=np.array([(D.g==x)*1. for x in G]).T; s0=np.array([1e4 if g=='H' else 20. for g in G])
def kep(t,P,e,w,tp):
    M=TAU*(((t-tp)/P)%1); E=M+e*np.sin(M)
    for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.cos(f+w)+e*np.cos(w)
def mod(q): P,K,a,b,tp=q; e=min(np.hypot(a,b),.9); return K*kep(t,P,e,np.arctan2(b,a),tp)
def lin(r,sg,B,pr): W=1/sg; A=np.vstack([B*W[:,None],np.diag(1/pr)]); y=np.r_[r*W,np.zeros(len(pr))]; x,*_=np.linalg.lstsq(A,y,rcond=None); return x,y-A@x
B0=np.c_[np.ones(len(t)),Z]; p0=np.r_[1e5,s0]
def sig(r):
    o=np.zeros(len(t))
    for g in G: m=(D.g==g).values; o[m]=np.sqrt(max(np.var(r[m])-np.median(D.e[m])**2,1. if g=='H' else 4.))
    return np.hypot(D.e.values,o)
def fit(y,sg,extra=None):
    B=B0 if extra is None else np.c_[B0,extra]; pr=p0 if extra is None else np.r_[p0,np.full(extra.shape[1],1e4)]; q=np.array([5350,28,.2,-.42,58290.]); S=np.array([300,5,.1,.1,200])
    r=least_squares(lambda z:lin(y-mod(q+z*S),sg,B,pr)[1],np.zeros(5),max_nfev=80); return q+r.x*S,2*r.cost
sg=np.full(len(t),7.); 
for _ in range(4): q,c=fit(v,sg); x,_=lin(v-mod(q),sg,B0,p0); r=v-mod(q)-B0@x; sg=sig(r)
print('one planet',q.round(3),'chi2 %.1f'%c,'rms by era',{g:round(np.std(r[D.g==g]),2) for g in G},'sigma',{g:round(np.median(sg[D.g==g]),2) for g in G})
fr=np.arange(1/9000,1/2.,1/9000/3); S=np.array([50,1,.02,.02,30]); J=np.array([(mod(q+np.eye(5)[k]*S*.2)-mod(q-np.eye(5)[k]*S*.2))/(.4*S[k]) for k in range(5)]).T*S
B=np.c_[B0,J]; pr=np.r_[p0,np.full(5,100.)]; W=1/sg; A=np.vstack([B*W[:,None],np.diag(1/pr)]); Q,_=np.linalg.qr(A); qa=Q[:len(t)]
def power(Y,fr):
    o=[]
    for f in np.array_split(fr,40):
        C=np.cos(TAU*np.outer(t-57000,f))*W[:,None]; X=np.sin(TAU*np.outer(t-57000,f))*W[:,None]; Yw=Y*W[:,None]; cq,sq,yq=qa.T@C,qa.T@X,qa.T@Yw
        cc=(C**2).sum(0)-(cq**2).sum(0); ss=(X**2).sum(0)-(sq**2).sum(0); cs=(C*X).sum(0)-(cq*sq).sum(0); yc=C.T@Yw-cq.T@yq; ys=X.T@Yw-sq.T@yq; De=cc*ss-cs**2+1e-9
        o.append(.5*((yc**2)*ss[:,None]-2*yc*ys*cs[:,None]+(ys**2)*cc[:,None])/De[:,None])
    return np.vstack(o)
p=power(r[:,None],fr)[:,0]; rng=np.random.default_rng(1); N=200; Y=np.empty((len(t),N)); z=r/sg
for k in range(N):
    i=np.arange(len(t))
    for g in G: m=np.where(D.g==g)[0]; i[m]=rng.permutation(m)
    Y[:,k]=z[i]*sg
g=power(Y,fr).max(0); o=np.argsort(-p); pk=[]
for i in o:
    if all(abs(np.log(fr[i]/fr[j]))>.01 for j in pk): pk.append(i)
    if len(pk)==12: break
print('peaks (period, ln gain):',[(round(1/fr[i],2),round(p[i],1)) for i in pk]); print('shuffles: median %.1f, 95%% %.1f, max %.1f; share as good %.3f'%(np.median(g),np.quantile(g,.95),g.max(),(g>=p.max()).mean()))
u=np.where(D.g=='C07',(t-t[D.g=='C07'].mean())/365.25,0.)[:,None]; q2,c2=fit(v,sg,u); print('with C07-only slope: chi2 %.1f -> %.1f'%(c,c2),q2.round(3),'slope',lin(v-mod(q2),sg,np.c_[B0,u],np.r_[p0,1e4])[0][-1].round(2))
D['r']=r; D['yr']=((t-51544.5)/365.25+2000).astype(int); print(D.groupby(['g','yr']).r.agg(['median','size']).round(1).T.to_string())
