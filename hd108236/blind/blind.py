from fit import *
C=np.diag(s*s+9)
def proj(Z):
 Q=np.linalg.inv(C);U=Q@Z;return Q-U@np.linalg.solve(Z.T@U,U.T)
Z=(r[:,None]==np.unique(r)).astype(float)
freq=np.arange(1/60,1/2,1/15000)
F=np.exp(2j*np.pi*t[:,None]*freq)
for k in range(6):
 q=proj(Z);u=F.real;v=F.imag
 U=q@u;V=q@v
 l=(u*U).sum(0);h=(v*V).sum(0);g=(v*U).sum(0)
 d=y@U;f=y@V
 power=(d*d*h+f*f*l-2*g*d*f)/(l*h-g*g)
 j=power.argmax();print('peak',1/freq[j],power[j]);Z=np.c_[Z,u[:,j],v[:,j]]
