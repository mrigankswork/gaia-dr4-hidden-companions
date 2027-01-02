import sys,numpy as np; sys.path.insert(0,'.'); import ea; D=2*np.pi; J0=2457936.875; MJ=1/1047.5655
for s,nm,Ms,orb in (('664600804138934400','JS 142',.93,[(76.35,25.8,.16)]),('664283526315590656','JS 196',.86,[(42.03,45.,.2),(113.7,39.3,.2)])):
    o=ea.load(s); ta=np.array([x[0]*365.25+x[6] for x in o]); psi=np.radians([x[1] for x in o]); pf=np.array([x[2] for x in o]); y=np.array([np.average(x[3],weights=1/x[4]**2) for x in o]); e0=np.array([max(x[5],np.std(x[3])/np.sqrt(len(x[3]))) for x in o]); yr=ta/365.25; sp,cp=np.sin(psi),np.cos(psi); A=np.c_[sp,cp,sp*yr,cp*yr,pf]; f=lambda M,s: (lambda b:(b,y-M@b))(np.linalg.lstsq(M/s[:,None],y/s,rcond=None)[0]); sg=np.hypot(e0,.05)
    for _ in range(80): b,r=f(A,sg); c2=((r/sg)**2).sum()/(len(y)-5); j=max(sg[0]**2-e0[0]**2,1e-6)*c2**.8; sg=np.sqrt(e0**2+j)
    print(nm,'visits',len(y),'span %.1f yr parallax %.3f rms %.3f mas'%(np.ptp(yr),b[4],r.std())); c0=((f(A,sg)[1]/sg)**2).sum()
    Pg=1/np.arange(1/2500,1/10,1/np.ptp(ta)/4); G=[c0-((f(np.c_[A,sp*np.cos(D*ta/p),sp*np.sin(D*ta/p),cp*np.cos(D*ta/p),cp*np.sin(D*ta/p)],sg)[1]/sg)**2).sum() for p in Pg]; print('   strongest wobble at any period: %.0f d, chi2 gain %.1f for 4 numbers'%(Pg[np.argmax(G)],max(G)))
    rng=np.random.default_rng(0)
    for p,K,e in orb:
        as_=K*p*86400*np.sqrt(1-e*e)/D/1.495978707e11*b[4]; M=np.c_[A,sp*np.cos(D*ta/p),sp*np.sin(D*ta/p),cp*np.cos(D*ta/p),cp*np.sin(D*ta/p)]; W=M/sg[:,None]; C=np.linalg.inv(W.T@W); th=C@(W.T@(y/sg)); g=c0-((y-M@th)/sg@((y-M@th)/sg)); Ci=np.linalg.inv(C[5:,5:]); 
        # face-on circle of radius al: chi2 change, averaged over phase/direction; find al where excluded at 99.7%
        def prob(al):
            l=[]
            for d in (1,-1):
                for q in np.arange(0,D,.2): x=al*np.array([np.cos(q),-np.sin(q)*1.,d*np.sin(q),d*np.cos(q)])-th[5:]; l.append(-.5*x@Ci@x)
            return np.log(np.mean(np.exp(np.array(l))))
        g0=prob(0.); al=np.arange(.002,3,.002); L=np.array([prob(a)-g0 for a in al]); k=np.where(L>-5.9)[0][-1]; a_=al[k]; si=as_/a_; m=K/28.4329*(p/365.25)**(1/3)*Ms**(2/3)*np.sqrt(1-e*e)/si
        for _ in range(50): m=K/28.4329*(p/365.25)**(1/3)*(Ms+m*MJ)**(2/3)*np.sqrt(1-e*e)/si
        print('   orbit %.1f d: gain %.1f; smallest mass %.2f MJ; wobble edge-on %.5f mas; circle larger than %.3f mas excluded -> tilt above %.2f deg, mass below %.0f MJ; chance of such a tilt %.1e'%(p,g,m*si,as_,a_,np.degrees(np.arcsin(min(si,1))),m,1-np.cos(np.arcsin(min(si,1)))))
