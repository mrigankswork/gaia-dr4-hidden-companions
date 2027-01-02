"""line-shape test: besides the shift, fit a width change (second derivative) and an asymmetry change (third derivative) of the lines. usage shape.py TARGET ; orders 12-32 and 37-47; prints night means against the template night"""
import re,sys,os; s=open('rvm.py').read()
s=s.replace("A=np.c_[z,z*x,z*x*x,z*x**3,g]*W[:,None]; cov","A=A")
i=s.index("for d in F:\n    V=np.full((3,67),np.nan); E=V.copy()"); j=s.index("np.savez(f'map_")
new='''
for d in F:
    V=np.full((3,67,3),np.nan); E=V.copy()
    for (i,k),(w,t) in TP.items():
        if k not in list(range(12,33))+list(range(37,48)): continue
        l=d['w'][i,k]*(1+d['bv']/C); y=d['fl'][i,k]; v=d['vr'][i,k]; o=1 if w[1]>w[0] else -1; cs=CubicSpline(w[::o],gf(t[::o],1.5)); cs0=CubicSpline(w[::o],t[::o]); m=(px>150)&(px<3930)&(v>0)&np.array(np.logical_or.reduce([(l>a)&(l<b) for a,b in ok]))&(l>w.min()+.5)&(l<w.max()-.5)&~air(d['w'][i,k])&~air(l/(1+ref[0]['bv']/C))
        if m.sum()<400 or np.median(y[m])<50: continue
        L,Y,W=l[m],y[m],1/np.sqrt(v[m]); x=(px[m]-2040)/2040; s_=0.
        for _ in range(7):
            q=L*(1-s_/C); z=cs0(q); u=L/C*1e3; g1=-cs(q,1)*u; g2=cs(q,2)*u*u/2; g3=-cs(q,3)*u**3/6; A=np.c_[z,z*x,z*x*x,z*x**3,g1,g2,g3]*W[:,None]; c=np.linalg.lstsq(A,Y*W,rcond=None)[0]; r=Y*W-A@c; sd=1.48*np.median(abs(r)); W=np.where(abs(r)>5*sd,0,W); s_+=np.clip(c[4]/c[0]*1e3,-3000,3000)
        cv=np.sqrt(np.diag(np.linalg.pinv(A.T@A)))*max(sd,1)/abs(c[0]); V[i,k]=(s_,c[5]/c[0],c[6]/c[0]); E[i,k]=(cv[4]*1e3,cv[5],cv[6])
    d['V'],d['E']=V,E
def wm(v,e):
    m=np.isfinite(v)&np.isfinite(e); v,e=v[m],e[m]; u=np.median(v)
    for _ in range(8): q=abs(v-u)<4*np.maximum(e,1.48*np.median(abs(v-u))*.7); u=np.average(v[q],weights=1/e[q]**2)
    w=1/e[q]**2; return u,w.sum()**-.5*max(1,np.sqrt(np.mean((v[q]-u)**2*w)))
print(T,'night: shift with shape terms free (m/s); width change, km2/s2 (+ = broader); asymmetry, km3/s3   [green | red]')
for n in sorted(N_):
    D_=N_[n]; o=[]
    for b in(slice(12,33),slice(37,48)):
        for j in range(3): o+=list(wm(np.array([d['V'][:,b,j] for d in D_]).ravel(),np.array([d['E'][:,b,j] for d in D_]).ravel()))
    print(n-2460000,len(D_),'green %.1f+-%.1f  %.3f+-%.3f  %.3f+-%.3f | red %.1f+-%.1f  %.3f+-%.3f  %.3f+-%.3f'%tuple(o))
'''
s=s[:i]+new; exec(compile(s,'shape','exec'))
