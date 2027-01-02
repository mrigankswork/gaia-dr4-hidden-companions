"""Does the transit alone want an oval orbit? a/R* free, no prior on the star: round against oval."""
import re; src=open('transit.py').read().split("best=min(")[0].replace("import batman","import batman"); exec(src)
from scipy.optimize import least_squares
for nm,e_,w_ in (('round',0.,90.),('oval',.425,156.)):
    def rs(x): m,_=model(q,x[0],x[1],x[2],x[3],e=e_,w=w_,t0=x[4]); return np.r_[(B.y-m)/B.s,(x[3]-.33)/.1]
    b=min((least_squares(rs,[.107,b0,24.,.33,0.],bounds=([.05,0,5,0,-.05],[.3,1.,60,1,.05]),x_scale=[.01,.1,1,.1,.001]) for b0 in (.1,.4,.6)),key=lambda r:r.cost); s=np.sqrt(np.diag(np.linalg.inv(b.jac.T@b.jac))); ar=b.x[2]; rho=(ar**3)*3*np.pi/(6.674e-8*(P0*86400)**2); print(nm,'a/R %.1f±%.1f b %.2f±%.2f'%(ar,s[2],b.x[1],s[1]),'star density %.2f ± %.2f g/cc (Sun 1.41)'%(rho,3*rho*s[2]/ar),'chi2 %.1f'%(2*b.cost))
