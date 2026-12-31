"""Load Gaia DR4 per-visit velocities (ESA columns, unchanged). Returns time (BJD), velocity and error (km/s). Gaia times are TCB; by default they are converted to TDB (about 20 s), the scale of TESS and of our ESO table."""
import csv,numpy as np
def load(p,tdb=True):
    R=[r for r in csv.DictReader(open(p)) if r['rv_validity_flag'].lower()=='true' and r['outlier_status']=='0' and r['radial_velocity'] not in('','nan','null') and r['radial_velocity_error'] not in('','nan','null')]
    t,v,s=np.array([(float(r['obs_time_rv'])+2455197.5,float(r['radial_velocity']),float(r['radial_velocity_error'])) for r in R]).reshape(-1,3).T
    return (t-1.550519768e-8*(t-2443144.5003725)-6.55e-5/86400 if tdb else t),v,s
