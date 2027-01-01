"""extra, not in the posted rules, decided after the test was opened: the spectra WITHOUT the gas cell, air lines as the ruler.  Reported whatever it gives."""
import sys,numpy as np; sys.path.insert(0,'nirps'); import crv_comb as c, crv_test as T
Z=c.read('h'); A=c.combine(Z); B=c.combine(Z,False); a,b=T.nights(A),T.nights(B)
print('no-cell: %d spectra, %d nights, scatter %.1f, error %.1f'%(len(B['v']),len(b),b[:,1].std(ddof=1),np.median(b[:,2])))
k,e,s=T.swing(*b.T[:3]); print('no-cell swing %.2f +- %.2f (extra %.1f)'%(k,e,s),T.verdict(k,e),T.rand(*b.T[:3]))
N=[int(x) for x in np.floor(b[:,0]) if x in np.floor(a[:,0])]; x=np.array([a[np.floor(a[:,0])==n,1][0] for n in N]); y=np.array([b[np.floor(b[:,0])==n,1][0] for n in N]); d=y-x; print('shared nights',len(N),'difference rms %.1f'%d.std(ddof=1),'correlation %.2f'%np.corrcoef(x,y)[0,1],'nights only in no-cell',[int(q) for q in np.floor(b[:,0]) if q not in np.floor(a[:,0])])
# joint: two zero points, one swing.  Extra scatter common to both within a night is handled by averaging the night first
o=np.median(d); M=[]
for n in sorted(set(np.floor(a[:,0]))|set(np.floor(b[:,0]))):
    r=[(q[0],q[1],q[2]) for q in a if np.floor(q[0])==n]+[(q[0],q[1]-o,np.hypot(q[2],0)) for q in b if np.floor(q[0])==n]; r=np.array(r); w=r[:,2]**-2; M.append((np.average(r[:,0],weights=w),np.average(r[:,1],weights=w),w.sum()**-.5))
M=np.array(M); k,e,s=T.swing(*M.T); print('both together: %d nights, swing %.2f +- %.2f (extra %.1f)'%(len(M),k,e,s),'%.1f errors'%(k/e),T.rand(*M.T))
