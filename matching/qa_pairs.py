"""Audit pair matching using the actual H5AD row indices. Run from the package root."""
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import product

R=Path('results')
a=pd.read_parquet('data/cells.parquet').set_index('atlas_row',verify_integrity=True)
summary=pd.read_csv(R/'pair_summary.csv').set_index('modality')
pairs=pd.read_csv(R/'pairs.csv')
cmp=pd.read_csv(R/'comparisons.csv')
don=pd.read_csv(R/'donors.csv')
for col in ['wt','mut']:
    assert (cmp[col+'_profiles_retained']<=cmp[col+'_profiles']).all()
assert (cmp.valid_boot==10000).all()
for (mod,tag,g),v in don.groupby(['modality','analysis','idh']):
    row=cmp[(cmp.modality==mod)&(cmp.analysis==tag)].iloc[0]
    np.testing.assert_allclose(v.matched_weight.sum(),1,atol=1.e-12)
    np.testing.assert_allclose((v.matched_weight*v.matched_rate_pct).sum(),row[('wt' if g=='IDHwt' else 'mut')+'_pct'])
print('Verified all donor-weighted detection rates, bootstrap counts and total weights.')
for m in ['cell','nucleus']:
    b=a.loc[a.modality==m]
    t=b.ac10.quantile(2/3)
    top=b[b.ac10>=t]
    top=top.loc[top.groupby('donor',observed=True).ac10.transform('size')>=20]
    data=pd.read_csv('data/matched_rows_'+m+'.csv.gz')
    assert data.wt_row.is_unique and data.mut_row.is_unique and not set(data.wt_row)&set(data.mut_row)
    w=top.loc[data.wt_row];u=top.loc[data.mut_row]
    assert set(w.idh)=={'IDHwt'} and set(u.idh)=={'IDHmut'}
    pv=pairs.loc[pairs.modality==m].set_index('pair')
    r=summary.loc[m]
    assert len(data)==r.profiles_per_group and len(pv)==r.pairs
    for i in ['wt','mut']:
        sub=top.loc[data[i+'_row']]
        assert pv[i+'_donor'].is_unique and (sub.donor.to_numpy()==pv.loc[data.pair,i+'_donor'].to_numpy()).all()
        h=pd.DataFrame(dict(pair=data.pair,positive=(sub.MAOB.to_numpy()>0))).groupby('pair').positive.agg(['size','sum','mean'])
        assert h['size'].min()>=20
        np.testing.assert_array_equal(h['size'],pv.profile_pairs)
        np.testing.assert_array_equal(h['sum'],pv[i+'_positive'])
        np.testing.assert_allclose(100*h['mean'],pv[i+'_pct'])
    for feature in ['ac10','UMIs']:
        var=(top.ac10 if feature=='ac10' else np.log1p(top.UMIs))
        z=(var-var.mean())/var.std(ddof=0)
        zz=z.loc[w.index].to_numpy(); yy=z.loc[u.index].to_numpy()
        assert (np.floor(zz/.2)==np.floor(yy/.2)).all()
        print(f'{m} {feature}: maximum absolute within-pair difference = {np.max(abs(zz-yy)):.7f} SD')
    differences=(pv.wt_pct-pv.mut_pct).to_numpy()
    np.testing.assert_allclose(differences,pv.diff_pp,atol=1e-10)
    np.testing.assert_allclose(differences.mean(),r.mean_diff_pp)
    vals=np.array([0.0])
    for x in differences: vals=np.r_[vals+x,vals-x]
    np.testing.assert_allclose((abs(vals)>=abs(differences.sum())-1e-9).mean(),r.signflip_p)
    print(f'{m}: verified {len(pv)} disjoint donor pairs and {len(data)} disjoint profile pairs, raw counts and exact test.')
print('PASS')
