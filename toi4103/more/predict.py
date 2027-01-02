"""Hide some nights, fit Gaia orbit + inner planet to the rest, predict the hidden ones. usage: predict.py which"""
import sys,numpy as np; which=sys.argv[1]; import lib
T=lib.t.copy(); V=lib.v.copy(); SG=lib.s.copy(); hid={'2024':T<2460600,'2025':T>2460600,'odd':np.arange(len(T))%2==1,'even':np.arange(len(T))%2==0,'spring25':T>2460720}[which]
lib.t,lib.v,lib.s=T[~hid],V[~hid],SG[~hid]
src=open('joint.py').read().replace('from lib import *','from lib import *\nimport lib\nt,v,s=lib.t,lib.v,lib.s').replace('N=9000','N=6000'); src=src.split('def msol')[0].replace('np.save(','(lambda *a:None)('); sys.argv=['x','1','joint']; exec(src)
Z=Z[Z[:,-1]>-1e200]; n=len(Z); TT=T[hid]; p,a,w,W,inc,e,P,Tp=Z[:,:8].T; K1,h,kk,gam,lj=Z[:,8:13].T; e1=h*h+kk*kk; w1=np.arctan2(kk,h); nu=np.pi/2-w1; E=2*np.arctan(np.sqrt((1-e1)/(1+e1))*np.tan(nu/2)); tp=T1-P1/(2*np.pi)*(E-e1*np.sin(E))
m=gam[:,None]+K1[:,None]*rv_(TT,np.full(n,P1),tp,e1,w1)+Kout(a,p,P,e,inc)[:,None]*rv_(TT,P,REF+Tp,e,np.radians(w)); o=Kout(a,p,P,e,inc)[:,None]*rv_(TT,P,REF+Tp,e,np.radians(w))
q=np.percentile(m,[16,50,84],axis=0); z=(V[hid]-q[1])/np.sqrt(((q[2]-q[0])/2)**2+SG[hid]**2+10**2)
print('hidden',which,len(TT),'nights; fitted',len(t)); print(' seen     ',V[hid].round().tolist()); print(' predicted',q[1].round().tolist()); print(' error    ',((q[2]-q[0])/2).round().tolist()); print(' z',z.round(1).tolist(),'chi2 %.1f'%(z@z),'rms miss %.0f'%np.std(V[hid]-q[1]),'rms hidden %.0f'%V[hid].std())
