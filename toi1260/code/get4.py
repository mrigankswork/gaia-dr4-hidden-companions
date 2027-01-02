import os,subprocess,sys; from concurrent.futures import ThreadPoolExecutor
ok=lambda f:os.path.exists(f) and os.path.getsize(f)>3.3e7 and os.path.getsize(f)%2880==0
def g(k):
    d=k.split('.')[1]; f=f'l1/{k}_L1.fits'; q=f+'.q'; u=f'https://koa.ipac.caltech.edu/cgi-bin/KoaAPI/nph-dnloadL1data?instrument=KPF&koaid={k}.fits&filehand=/KPF/{d[:4]}/{d}/lev2/{k}/{k}_L1.fits'
    for _ in range(3):
        if ok(f): return k,'have'
        subprocess.run(['curl','-s','-m','600','-A','generic-client',u,'-o',q]); s=os.path.getsize(q) if os.path.exists(q) else 0
        if ok(q): os.replace(q,f)
        elif s<5000: return k,'refused or missing',s
    return k,'FAILED'
with ThreadPoolExecutor(3) as ex:
    for x in ex.map(g,sys.argv[1:]): print(*x,flush=True)
