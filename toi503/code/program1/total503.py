import numpy as np
a=np.load('finalG0_48.npz');b=np.load('finalSun0_48.npz')
z=a['p'];ang=np.degrees(np.arctan2(-z[1],z[0]));f,x,y=a['g'];sl=np.degrees(1/(z[0]*np.average(y,weights=f*f)))
jk=max(np.std(d[k][:,2])*np.sqrt(len(d[k])-1) for d in (a,b) for k in d.files if 'JK' in k)
terms=np.array([sl,jk,a['phot'][:,2].std(),max(abs(ang-np.array([2.125,-.18,-.177,1.004]))),abs(ang-.556),abs(ang-.961)])
print('angle',ang,'errors zero, time and order JK envelope, geometry, fiber and baseline envelope, shape, mask',terms,'total',np.linalg.norm(terms))
