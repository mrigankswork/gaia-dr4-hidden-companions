import sys; m=sys.argv[1]; sys.argv=['x',m,'1','0']; src=open('lrt.py').read(); exec(src.split("if __name__")[0]); z0=np.array([-.5,0,1.95,3.45,18.7,-.68]); Gd,p,z,z1=gain(v,z0,True); Gs=gain(v,z); print(m,'real deep %.2f shallow %.2f at %.1f'%(Gd,Gs[0],Gs[1]))
Lz=ch(z); U=np.linalg.cholesky(Lz@Lz.T-BB+1e-9*np.eye(n)); rng=np.random.default_rng(5); d=[]
for i in range(25): y=U@rng.normal(size=n); a=gain(y,z); b2=gain(y,z,True); d.append((a[0],b2[0],a[1],b2[1]))
d=np.array(d); print(m,'deep minus shallow: mean %.2f, largest %.2f; top deep %.2f'%((d[:,1]-d[:,0]).mean(),(d[:,1]-d[:,0]).max(),d[:,1].max()))
