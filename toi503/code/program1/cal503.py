exec(open('extract.py').read().split('if __name__')[0])
exec(open('fit.py').read().split('def main')[0].replace('def fit(', 'def rmfit('))
z=np.load('shadow503G.npz');fs=z['f'];t=z['t']
a=np.stack([read(f)[1][3] for f in fs]);w=wave(fs[0])[3];D=np.zeros((1,48,len(fs),7))
for k in range(48):
 D[0,k]=fit(a[:,k],np.full(len(t),12),w[k],t*0,cal=True)
for lo,hi in [(0,48),(0,33),(35,48)]:
 y,e=combine(D,lo,hi,slice(1));print('etalon',lo,hi,'min med max err rms, slope m/s/hr',np.round([y.min(),np.median(y),y.max(),np.median(e),y.std(),np.polyfit(t*24,y,1)[0]],3))
 if lo==0 and hi==48:np.savez('cal503.npz',t=t,y=y,e=e)
for ctl in ['95128_20250210','95128_20250613','110897_20250425','HD221354_20250613','109358_20250613']:
 z=np.load(ctl+'.npz');print(ctl,len(z['t']))
 for lo,hi in [(0,48),(0,33),(35,48)]:
  y,e=combine(z['data'],lo,hi,slice(3));print('science',lo,hi,'min med max err rms',np.round([np.nanmin(y),np.nanmedian(y),np.nanmax(y),np.nanmedian(e),np.nanstd(y)],3))

