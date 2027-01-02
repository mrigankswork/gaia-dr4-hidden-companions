import sys; sys.path.insert(0,'.'); sys.path.insert(0,'exo'); sys.argv=['x','none']+sys.argv[1:]; from rob136 import *
k=sys.argv[2]; d=pd.read_csv('exo/out/HD136257c.csv').reset_index(drop=True)
R={'echo':((600,5000),(1500,40000)),'real':((380,450),(1500,40000)),'single':None,'y333':((310,350),(1500,40000)),'y207':((195,215),(1500,40000))}[k]
if k=='single': F=RV(d,Pmax=40000.); 
else: F=R2(d,*R)
best=None
for s in(1,2):
    c,l,a=run(F,s,nw=90,nopt=2500,nb=600,ns=600); i=l.argmax()
    if best is None or l[i]>best[0]: best=(l[i],c[i])
x=best[1]; F2_=F; y=F.curve(x[None],F.t)[0]; r=F.v-y; B=np.linalg.lstsq(F.B/np.sqrt(F.e**2+49)[:,None],r/np.sqrt(F.e**2+49),rcond=None)[0]; r=r-F.B@B
t=F.t; seas=np.floor((t+T0-51544.5-120)/365.25); sl=[]
for q in np.unique(seas):
    m=(seas==q)
    if m.sum()>=8 and np.ptp(t[m])>60: sl.append('%d: data %.0f model %.0f'%(2000+q,*(np.polyfit(t[m]/100,z[m],1)[0] for z in(F.v,y))))
print('%-7s best ln post %.1f | P %s e %s K %s | rms %.1f | change per 100 d within seasons (m/s): %s'%(k,best[0],*( [np.exp(x[[0,5]]).round(0) if k!='single' else np.exp(x[:1]).round(0)]),(x[[1,6]]**2+x[[2,7]]**2).round(2) if k!='single' else (x[1]**2+x[2]**2).round(2),np.exp(x[[4,9]]).round(1) if k!='single' else np.exp(x[4:5]).round(1),np.std(r),'; '.join(sl)))
