import sys,glob; sys.argv=['x','none']; exec(open('t3822.py').read()); from scipy.linalg import cho_factor,cho_solve; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Helvetica','font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b','figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb'})
CH,CN,INK='#2a78d6','#1baf7a','#0b0b0b'
t,v,s,B=setup(o); hm=o.ins.str.startswith('H').values; C=np.concatenate([np.load(f'gp_{k}.npy') for k in '12']); x=C[C[:,-1].argmax()]; n=len(t); dt=t[:,None]-t[None]
K=np.exp(2*x[7])*np.exp(-dt**2/2/np.exp(2*x[8])-np.sin(np.pi*dt/x[9])**2/2/np.exp(2*x[10])); K[np.diag_indices(n)]+=s**2+np.exp(2*np.where(hm,x[5],x[6])); c=cho_factor(K); orb=lambda q:hs.kepl(q,*x[:4])[:,0]*x[4]
r=v-orb(t); iB=cho_solve(c,B); off=np.linalg.solve(B.T@iB,iB.T@r); y=v-B@off; P0=np.exp(x[0]); print('drawn orbit',P0,x[1]**2+x[2]**2,x[4])
def bins(q,y,edges):
    out=[]
    for a,b in zip(edges[:-1],edges[1:]):
        k=(q>=a)&(q<b)
        if k.sum()>=3: out.append((q[k].mean(),y[k].mean(),y[k].std(ddof=1)/np.sqrt(k.sum())))
    return np.array(out)
pd.DataFrame(dict(bjd_minus_2400000=t,telescope=np.where(hm,'HARPS','HARPS-N'),group=o.ins,speed_ms=y.round(3),error_ms=s.round(3))).to_csv('speeds3822.csv',index=False)
F=plt.figure(figsize=(12,8.4)); gs=F.add_gridspec(2,3,height_ratios=[1,1.02],hspace=.42,wspace=.3,left=.06,right=.985,top=.93,bottom=.075)
A=F.add_subplot(gs[0,:]); yr=lambda m:2000+(m-51544.5)/365.25; tt=np.linspace(54500,60250,1500); A.plot(yr(tt),orb(tt),color=INK,lw=1.6,alpha=.75,zorder=2)
for m,col,nm in((hm,CH,'HARPS (Chile)'),(~hm,CN,'HARPS-N (Canary Islands)')):
    A.plot(yr(t[m]),y[m],'o',ms=3,color=col,alpha=.28,mew=0); b_=bins(t[m],y[m],np.arange(54500,60300,45)); A.errorbar(yr(b_[:,0]),b_[:,1],b_[:,2],fmt='o',ms=7.5,color=col,mec='#fcfcfb',mew=1.2,lw=1.6,label=nm,zorder=4)
A.set_ylim(-22,24); A.set_xlim(2008,2023.95); A.set_ylabel('speed of the star (m/s)'); A.set_title('15 years of speeds and one orbit of 632 days',loc='left',fontweight='bold',fontsize=12); A.legend(frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(1,1.13),handletextpad=.3); A.grid(axis='y',color='#e1e0d9',lw=.7)
A=F.add_subplot(gs[1,0]); ph=lambda q:((q-t0)/P0)%1; g=np.linspace(0,1,400); z=np.arange(60000,60000+P0); t0=z[orb(z).argmax()]-P0/2; A.plot(g,orb(t0+g*P0),color=INK,lw=1.6,alpha=.75,zorder=2)
for m,col in((hm,CH),(~hm,CN)):
    b_=bins(ph(t[m]),y[m],np.linspace(0,1,9)); A.errorbar(b_[:,0],b_[:,1],b_[:,2],fmt='o',ms=7.5,color=col,mec='#fcfcfb',mew=1.2,lw=1.6,zorder=4)
A.set_ylim(-13,13); A.set_xlim(0,1); A.set_xticks([0,.25,.5,.75,1]); A.set_xlabel('part of the 632-day orbit'); A.set_ylabel('speed of the star (m/s)'); A.set_title('Both telescopes, folded on one orbit',loc='left',fontweight='bold',fontsize=12); A.grid(axis='y',color='#e1e0d9',lw=.7)
A=F.add_subplot(gs[1,1]); rows=[('HARPS, 2008–2013',.89,.10),('HARPS-N, first half',1.10,.13),('HARPS-N, second half',.95,.15),('blue light only',.90,.13),('green light only',.97,.13),('red light only',1.08,.10)]
A.axvline(1,color='#898781',lw=1); A.axvline(0,color='#c3c2b7',lw=1)
for i,(nm,a_,e_) in enumerate(rows): A.errorbar(a_,-i,xerr=e_,fmt='o',ms=8,color=CH if i==0 else CN,mec='#fcfcfb',mew=1.2,lw=2); A.text(.06,-i+.0,nm,va='center',fontsize=10,color='#52514e')
A.set_xlim(-.06,1.4); A.set_ylim(-5.6,.6); A.set_yticks([]); A.spines['left'].set_visible(False); A.set_xticks([0,.5,1]); A.set_xticklabels(['0\nno planet','0.5','1\nsame planet']); A.set_title('Same strength every time',loc='left',fontweight='bold',fontsize=12)
A=F.add_subplot(gs[1,2]); L=np.concatenate([np.loadtxt(f)[:,0] for f in glob.glob('lrt_L_?.txt')]); G=21.3; A.hist(L,np.arange(0,25,.75),color='#a9a79c',rwidth=.9); A.axvline(G,color=INK,lw=2); A.set_yscale('log'); A.set_ylim(.6,2500); A.text(G-.5,900,'real star',ha='right',fontweight='bold'); A.text(9.3,160,'%s made-up stars\nwith spots, no planet'%format(len(L),','),color='#52514e'); A.set_xlabel('how much an orbit helps (log-likelihood)'); A.set_ylabel('number of made-up stars'); A.set_title('Spotty stars without a planet fall short',loc='left',fontweight='bold',fontsize=12); A.set_xlim(0,24.5)
F.savefig('GJ-3822.png',dpi=150); print(len(L),L.max())
