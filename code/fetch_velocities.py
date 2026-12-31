"""Fetch Gaia DR4 per-visit velocities for any list of stars straight from ESA's public bulk files, reading only the parts needed (fast: thousands of stars in minutes to an hour).
usage: python3 code/fetch_velocities.py ids.txt [threads]   ids.txt: one Gaia DR4 source_id per line; writes velocities/<id>.csv; can be resumed. Needs: pip install datafusion pyarrow"""
import sys,os,csv,time,collections as C,urllib.request,re; from concurrent.futures import ThreadPoolExecutor
import datafusion as d; from datafusion.object_store import Http
H='https://gaia-dr4.eu-1.cdn77-storage.com'; B='/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/'; K='source_id,rv_validity_flag,radial_velocity,radial_velocity_error,obs_time_rv,outlier_status,rv_assumed_sb2'
t0=time.time(); X=[]
for l in urllib.request.urlopen(H+B+'_data_file_sizes.txt',timeout=60).read().decode().splitlines():
    if 'parquet' not in l: continue
    p=l.split()[0][2:]; r=re.search(r'region=(\w+)/',p)[1]; n=int(r[0],16)
    for ch in r[1:]: n=n*4+int(ch)
    s=2**(59-2*(len(r)-1)); X.append((n*s,(n+1)*s,p))
Z=C.defaultdict(list)
for a,b,p in X: Z[a,b].append(p)
X=[(a,b,(a,b)) for a,b in Z]  # a region can be split over several sector files
X.sort(); import bisect; lo=[x[0] for x in X]
os.makedirs('velocities',exist_ok=True); ids=sorted({int(x) for x in open(sys.argv[1]).read().split()}); have={x[:-4] for x in os.listdir('velocities') if x.endswith('.csv')}; ids=[i for i in ids if str(i) not in have]
J=C.defaultdict(list)
for i in ids:
    k=bisect.bisect(lo,i)-1
    while k>=0 and lo[k]==lo[k-1]: k-=1
    while k<len(X) and X[k][0]<=i:
        if i<X[k][1]: J[X[k][2]].append(i)
        k+=1
print('stars',len(ids),'files',len(J),flush=True); n=[0,0,0]; os.makedirs('velocities_tmp',exist_ok=True)
def g(a):
    p,q=a
    for k in range(5):
        try:
            R=[]
            for u in Z[p]:
                c=d.SessionContext(d.SessionConfig().with_target_partitions(1)); c.register_object_store('https://',Http(H),H[8:]); c.sql("SET datafusion.execution.parquet.pushdown_filters=true"); c.register_parquet('t',H+B+u)
                R+=c.sql(f"select {K} from t where source_id in ({','.join(map(str,q))})").to_arrow_table().to_pylist()
            break
        except Exception as e: err=repr(e)[:160]; time.sleep(1+2*k)
    else: n[2]+=1; print('FAIL',p,err,flush=True); return
    D=C.defaultdict(list)
    for r in R: r['rv_validity_flag']=str(r['rv_validity_flag']).lower(); D[r['source_id']].append(r)
    for i in q:
        f=f'velocities_tmp/{i}'; h=open(f,'w'); w=csv.DictWriter(h,K.split(',')); w.writeheader(); w.writerows(sorted(D[i],key=lambda r:r['obs_time_rv'] or 0)); h.close(); os.rename(f,f'velocities/{i}.csv')
    n[0]+=1; n[1]+=len(q)
    if n[0]%100==0: print(n,round(time.time()-t0),'s',flush=True)
with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv)>2 else 20) as ex: list(ex.map(g,sorted(J.items(),key=lambda a:-len(a[1]))))
print('BULKDONE files,stars,failed',n,round(time.time()-t0),'s',flush=True)
