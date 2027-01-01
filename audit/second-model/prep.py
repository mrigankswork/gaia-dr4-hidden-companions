import numpy as np,pandas as pd
from scipy.spatial import cKDTree
p=pd.read_csv('../audit/ps.csv',low_memory=False);s=pd.read_csv('../audit/scope.csv');s=s[s.after>=10]
b=pd.read_csv('../rvbank/HARPS_RVBank_ver02.csv',usecols='target ra dec BJD RV_mlc_nzp e_RV_mlc_nzp RV_drs_nzp e_RV_drs_nzp Halpha CRX dLW FWHM_DRS BIS RHKp'.split())
def xyz(a,d):
 a,d=np.radians([a,d]);return np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]
g=b.groupby('target')[['ra','dec']].median();tree=cKDTree(xyz(g.ra,g.dec));D=p[p.default_flag==1].set_index('pl_name')
for h in s.host.unique():
 r=D[D.hostname==h].iloc[0];i=tree.query_ball_point(xyz([r.ra],[r.dec])[0],np.radians(1/60));print(h,'|',r.hd_name,r.hip_name,'|',','.join(g.index[i]))
