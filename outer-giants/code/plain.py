# nightly CORALIE speeds without removing any planet -> exo/out/<star>.csv (control with a single long-period planet)
import sys; star=sys.argv[1]; sys.argv=[sys.argv[0],star,'100']; exec(open('exo/hostrv.py').read().split("if __name__=='__main__'")[0]); o=load(); pd.DataFrame(dict(ins=o.g,t=o.t,v=o.v,s=o.e)).to_csv(f'exo/out/{star}.csv',index=False); print(star,o.g.value_counts().to_dict())
