"""is HD 103559 one star? Gaia double-peak flags, brightness for its colour, and what a hidden similar star would do"""
import pandas as pd,numpy as np; d=pd.read_csv('ea/5236196498362394112.raw'); print('CCD measurements',len(d),'multipeak',d.multipeak.astype(str).value_counts().to_dict(),'blended',d.blended.astype(str).value_counts().to_dict(),'visits',d.transit_id.nunique())
G,p=8.249419,22.688670; MG=G+5*np.log10(p/100); print('absolute G %.3f, BP-RP 0.856'%MG)
B=lambda l,T:1/np.expm1(1.43878e7/l/T)
for T in(5365,5455): r=(T/5584)**6.5; print('second star of %d K (coolest the colours allow): light ratio about %.2f, share %.2f, together %.2f mag brighter than one star'%(T,r,r/(1+r),2.5*np.log10(1+r)))
# Gaia stars of the same colour, same metallicity near 100 pc: what absolute magnitude do single ones have?
