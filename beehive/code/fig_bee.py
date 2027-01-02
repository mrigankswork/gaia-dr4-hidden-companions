import sys,glob,warnings; warnings.filterwarnings('ignore'); import numpy as np,pandas as pd; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; import hs; from scipy.linalg import cho_factor,cho_solve
plt.rcParams.update({'font.family':'Helvetica','font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','xtick.color':'#52514e','ytick.color':'#52514e','axes.labelcolor':'#52514e','text.color':'#0b0b0b','figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb'}); B1,B2,INK='#2a78d6','#1baf7a','#0b0b0b'
def prep(key,f,N):
    g={}; sys.argv=['x',key]; exec(open('gpper.py').read().split('z0s=[')[0],g); C=np.load(f); x=C[C[:,-1].argmax()]; t,v,s,B,n=g['t'],g['v'],g['s'],g['B'],g['n']; D=t[:,None]-t[None]; z=x[5*N:5*N+5]; Kq=np.exp(2*z[1]-D**2/2/np.exp(2*z[2])-np.sin(np.pi*D/z[3])**2/2/np.exp(2*z[4])); K=Kq.copy(); K[np.diag_indices(n)]+=s**2+np.exp(2*z[0]); c=cho_factor(K); orb=[lambda q,a=x[5*j:5*j+5]:hs.kepl(q,*a[:4])[:,0]*a[4] for j in range(N)]; r=v-sum(o(t) for o in orb); iB=cho_solve(c,B); off=np.linalg.solve(B.T@iB,iB.T@r); r=r-B@off; sp=Kq@cho_solve(c,r); return t,v-B@off,s,sp,orb,x
F=plt.figure(figsize=(12,8.2)); gs=F.add_gridspec(2,3,hspace=.46,wspace=.27,left=.062,right=.985,top=.9,bottom=.075); k=0
S={'JS 142':prep('s129.167+20.610','k142_5.npy',1),'JS 196':prep('s129.443+19.599','k196_5.npy',2)}
for nm,j,lab in (('JS 142',0,'JS 142 b: 76.3 days'),('JS 196',0,'JS 196 b: 42.0 days'),('JS 196',1,'JS 196 c: 113.8 days')):
    t,v,s,sp,orb,x=S[nm]; A=F.add_subplot(gs[0,k]); k+=1; P=np.exp(x[5*j]); g=np.arange(57000,57000+P,P/2000); t0=g[orb[j](g).argmax()]-P/2; ph=((t-t0)/P)%1; raw=v-sum(o(t) for i,o in enumerate(orb) if i!=j); cl=raw; md=np.median(t); u=np.linspace(0,1,300); A.plot(u,orb[j](t0+u*P),color=INK,lw=1.7,alpha=.8,zorder=2); A.plot(ph,cl,'o',ms=3.2,color='#a9a79c',alpha=.55,mew=0,zorder=1)
    for m,col,lb in ((t<md,B1,'first half of the nights'),(t>=md,B2,'second half')):
        o=[]
        for a,b in zip(np.linspace(0,1,8)[:-1],np.linspace(0,1,8)[1:]):
            q=m&(ph>=a)&(ph<b)
            if q.sum()>=2: o.append((ph[q].mean(),cl[q].mean(),max(cl[q].std(ddof=1),12)/np.sqrt(q.sum())))
        o=np.array(o); A.errorbar(o[:,0],o[:,1],o[:,2],fmt='o',ms=7.5,color=col,mec='#fcfcfb',mew=1.2,lw=1.6,label=lb,zorder=4)
    A.set_ylim(-75,75); A.set_xlim(0,1); A.set_xlabel('part of the orbit'); A.set_title(lab,loc='left',fontweight='bold',fontsize=12); A.grid(axis='y',color='#e1e0d9',lw=.7)
    if k==1: A.set_ylabel('speed of the star (m/s)'); A.legend(frameon=False,loc='lower left',bbox_to_anchor=(-.02,1.09),ncol=2,handletextpad=.3)
A=F.add_subplot(gs[1,0]); rows=[('JS 142 b',None,[('blue',25.2,3.0),('green',23.2,2.2),('red',23.9,2.2),('first half',22.7,4.3),('second half',25.0,4.0)],24.6),('JS 196 b',None,[('blue',39.4,4.5),('green',32.8,6.8),('red',36.8,3.7),('first half',29.0,5.3),('second half',47.8,4.2)],38.7),('JS 196 c',None,[('blue',38.5,4.2),('green',35.7,6.9),('red',36.7,5.1),('first half',30.9,4.7),('second half',43.7,3.7)],37.6)]; cc={'blue':'#2a78d6','green':'#1baf7a','red':'#d64545','first half':'#898781','second half':'#3d3c39'}; y=0; done=set()
for nm,_,L,m in rows:
    A.text(-1.5,y+.1,nm,fontweight='bold',va='center'); y-=.9
    for lb,a,e in L: A.errorbar(a,y,xerr=e,fmt='o' if lb in('blue','green','red') else 's',ms=7,color=cc[lb],mec='#fcfcfb',mew=1,lw=1.8); A.text(-1.5,y,'  '+lb+(' light' if lb in('blue','green','red') else ''),va='center',fontsize=9,color='#52514e'); y-=.8
    A.plot([m,m],[y+.5,y+4.2],color='#898781',lw=1,zorder=0); y-=.25
A.set_xlim(-2,60); A.set_ylim(y+.3,.9); A.set_yticks([]); A.spines['left'].set_visible(False); A.set_xlabel('strength of the signal (m/s)'); A.set_title('Each planet, measured five ways',loc='left',fontweight='bold',fontsize=12)
for ax,fl,G,col,nm,mx in ((gs[1,1],'lgK_s129.167+20.610_*.txt',18.6,0,'JS 142: one orbit',24),(gs[1,2],'l2K_s129.443+19.599_*.txt',42.5,1,'JS 196: two orbits',48)):
    L=np.concatenate([np.loadtxt(f)[:,col] for f in glob.glob(fl)]); A=F.add_subplot(ax); w=mx/32; A.hist(L,np.arange(0,mx,w),color='#a9a79c',rwidth=.9); A.axvline(G,color=INK,lw=2); A.set_yscale('log'); A.set_ylim(.6,20000); A.set_xlim(0,mx); A.text(G-mx*.015,9500,'real star',ha='right',fontweight='bold'); A.text(G-mx*.02,2600,'%s made-up stars\n%s as good'%(format(len(L),','),{0:'none',1:'one'}.get((L>=G).sum(),str((L>=G).sum()))),color='#52514e',ha='right'); A.set_xlabel('how much orbits help (log-likelihood)'); A.set_title(nm+', or only spots?',loc='left',fontweight='bold',fontsize=12); A.set_ylabel('number of made-up stars') if col==0 else None
F.savefig('beehive.png',dpi=150)
