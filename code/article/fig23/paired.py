"""Compute the paired whole-cell analysis for Table S2c and Fig. 2b.
Input is a donor-level CSV with counts for all and high-scoring malignant cells.
If an optional pipeline CSV is specified, the original Zaman summary is read instead.
Usage: python paired.py [../study/inputs/Zaman/zaman_donor_counts.csv]
"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
base=Path(__file__).resolve().parent
fields=['n','MAOB_positive','n_UMI','MAOB_UMI']
def extract(p):
 d=pd.read_csv(p)
 d=d[d.modality=='cell']
 index=['donor','idh']
 a=d[d.stratum=='all'].set_index(index)
 u=d[d.stratum=='high_ac10'].set_index(index)
 assert a.index.is_unique and u.index.is_unique and set(a.index)==set(u.index)
 return a[fields].add_prefix('all_').join(u[fields].add_prefix('upper_')).reset_index()
def paired(source=None):
 a=extract(source) if source else pd.read_csv(base/'data'/'Fig2b_counts.csv')
 assert a.donor.is_unique
 for var in fields:
  a['other_'+var]=a['all_'+var]-a['upper_'+var]
  assert (a['other_'+var]>=0).all()
 a['eligible']=(a.upper_n>=20)&(a.other_n>=20)
 for g in ['upper','other']:
  assert (a[g+'_MAOB_positive']<=a[g+'_n']).all()
  a[g+'_detection_pct']=100*a[g+'_MAOB_positive']/a[g+'_n'].replace(0,np.nan)
  a[g+'_MAOB_per_million_UMI']=1e6*a[g+'_MAOB_UMI']/a[g+'_n_UMI'].replace(0,np.nan)
 a['change_pp']=a.upper_detection_pct-a.other_detection_pct
 a['change_per_million']=a.upper_MAOB_per_million_UMI-a.other_MAOB_per_million_UMI
 a.to_csv(base/'paired_results.csv',index=False,float_format='%.12g')
 df=a.loc[a.eligible].copy()
 print(df.groupby('idh').agg(donors=('donor','size'),higher=('change_pp',lambda v: (v>0).sum()),higher_per_million=('change_per_million',lambda v:(v>0).sum()),med_other=('other_detection_pct','median'),med_upper=('upper_detection_pct','median')).to_string())
 return df
if __name__=='__main__': paired(sys.argv[1] if len(sys.argv)>1 else None)
