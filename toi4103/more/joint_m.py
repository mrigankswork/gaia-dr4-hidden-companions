import numpy as np
AU=1.495978707e8
def mass(z,M=1.05):
    p,a,w,W,i,e,P,Tp=z[:8]; K=2*np.pi*(a/p)*AU*np.sin(np.radians(i))/(P*86400*np.sqrt(1-e*e))*1e3; f=K**3*(P*86400)*(1-e*e)**1.5/(2*np.pi*6.674e-11)/1.989e30/np.sin(np.radians(i))**3; m=(f*M*M)**(1/3)
    for _ in range(50): m=(f*(M+m)**2)**(1/3)
    return m*1047.57
