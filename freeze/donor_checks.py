"""Reproduce the v22 donor-level sensitivity analyses from the v21 profile cache.

Run locally in the author package. This script also accepts --root REPRODUCTION
and --out DIR. The Public code copy uses the same inputs under the given root.
"""
from pathlib import Path
from math import comb
import argparse
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, t

def hl(x,y):
    """Rank-based CI for a location shift. Compute the null U law by rank enumeration.

    For sorted m*n differences, the lower rank is the first k (one-based)
    with CDF_U(k) > .025. This picks endpoints one rank beyond the usual
    central inversion in the conservative direction. No normal approximation.
    """
    x=np.asarray(x,dtype=float)
    y=np.asarray(y,dtype=float)
    m,n=len(x),len(y)
    mx=(m+n)*(m+n+1)//2
    counts=np.zeros((m+1,mx+1),dtype=np.int64)
    counts[0,0]=1
    for rank in range(1,m+n+1):
        for i in range(min(m,rank),0,-1):
            counts[i,rank:]+=counts[i-1,:-rank]
    z=m*(m+1)//2
    masses=counts[m,z:z+m*n+1]
    assert masses.sum()==comb(m+n,m)
    cdf=masses.cumsum()/masses.sum()
    k=max(1,int(np.searchsorted(cdf,0.025,side='right')))
    diff=np.sort(np.subtract.outer(x,y).ravel())
    return np.array([np.median(diff),diff[k-1],diff[-k]])

def hc3(d):
    # Positive coefficient means higher detection in IDH-wildtype tumours.
    x=np.column_stack([np.ones(len(d)),(d.idh=='IDHwt').to_numpy(int),d.age.to_numpy(float)])
    y=d.pct.to_numpy()
    a=np.linalg.solve(x.T@x,x.T)
    b=a@y
    leverage=(x*a.T).sum(axis=1)
    se=np.linalg.norm(a[1]*(y-x@b)/(1-leverage))
    df=len(d)-x.shape[1]
    r=t.ppf(.975,df)*se
    return b[1],b[1]-r,b[1]+r,2*t.sf(abs(b[1]/se),df)

def split(a):
    return a.loc[a.idh=='IDHwt'],a.loc[a.idh=='IDHmut']

def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    frame=pd.read_parquet(root/'matching/data/cells.parquet')
    ref=pd.read_csv(root/'inputs/Zaman/zaman_donor_counts.csv')
    assert len(frame)==318210 and frame.atlas_row.nunique()==len(frame)
    archive=pd.read_csv(root/'matching/results/main.csv').set_index('modality')
    rows=[]; ranges=[]; individual=[]
    for mod in ['cell','nucleus']:
        a=frame.loc[frame.modality==mod]
        top=a.ac10.quantile(2/3)
        def summarise(data,lab):
            v=(data.groupby(['donor','idh','age','specimen'],observed=True,sort=True)
               .agg(n=('MAOB','size'),n_UMI=('UMIs','sum'),MAOA_UMI=('MAOA','sum'),MAOB_UMI=('MAOB','sum'),
                    MAOB_positive=('MAOB',lambda z: (z>0).sum())).reset_index())
            v=v.loc[v.n>=(20 if lab=='high_ac10' else 50)].copy()
            v['pct']=100*v.MAOB_positive/v.n
            v['modality']=mod;v['stratum']=lab
            w=ref[(ref.modality==mod)&(ref.stratum==lab)&ref.eligible].copy()
            keys=['n','n_UMI','MAOA_UMI','MAOB_UMI','MAOB_positive','age']
            assert set(w.donor)==set(v.donor)
            np.testing.assert_allclose(v.set_index('donor').sort_index()[keys],w.set_index('donor').sort_index()[keys])
            return v
        up=summarise(a.loc[a.ac10>=top],'high_ac10')
        full=summarise(a,'all')
        full['ratio_log2']=np.log2((full.MAOB_UMI+.5)/(full.MAOA_UMI+.5))
        full['MAOA_CPM']=1e6*full.MAOA_UMI/full.n_UMI
        individual.extend([up,full])
        def emit(name,groups,wt=None,mut=None,estimate=None,lower=None,upper=None,p=None,unit='pp'):
            rows.append([mod,name,len(groups[0]),len(groups[1]),wt,mut,estimate,lower,upper,p,unit])
        w,m=split(up);row=archive.loc[mod]
        np.testing.assert_allclose([w.pct.mean(),m.pct.mean()],[row.raw_wt_mean_pct,row.raw_mut_mean_pct])
        emit('age_unadjusted',(w,m),w.pct.mean(),m.pct.mean(),w.pct.mean()-m.pct.mean(),row.raw_ci_low,row.raw_ci_high)
        beta,lo,hi,p=hc3(up)
        emit('age_adjusted',(w,m),None,None,beta,lo,hi,p)
        if mod=='cell':
            l=max(w.age.min(),m.age.min());h=min(w.age.max(),m.age.max())
            assert (l,h)==(41,71)
            x,y=split(up[up.age.between(l,h)])
            emit('age_overlap',(x,y),x.pct.median(),y.pct.median(),*hl(x.pct,y.pct))
            low=m[m.pct<.4];other=m[m.pct>=.4]
            assert (len(low),int(low.MAOB_positive.sum()),int(low.n.sum()))==(9,61,28565)
            assert w.pct.min()>low.pct.max() and other.pct.min()>=w.pct.min() and other.pct.max()<=w.pct.max()
            assert (other.specimen=='Recurrent').all()
            group_pairs=[('WT',w),('Mutant',m),('Mutant <0.4%',low),('Mutant ≥0.4%',other)]
        else:
            assert (m.age.min(),m.age.max(),w.age.between(30,38).sum())==(30,38,1)
            group_pairs=[('WT',w),('Mutant',m)]
        for label,g in group_pairs:
            ranges.append([mod,label,len(g),g.MAOB_positive.sum(),g.n.sum(),g.pct.min(),g.pct.max(),g.age.min(),g.age.max(),(g.specimen=='Recurrent').sum(),g.age.between(30,38).sum()])
        for label,g in [('wt',w),('mut',m)]:
            rho,pr=spearmanr(g.age,g.pct)
            emit('age_rho_'+label,(w,m),estimate=rho,p=pr,unit='rho')
        w,m=split(full)
        u,v=w.ratio_log2,m.ratio_log2
        emit('ratio',(w,m),2**u.median(),2**v.median(),*np.exp2(hl(u,v)),unit='fold')
        av,bv=w.MAOA_CPM,m.MAOA_CPM
        pr=mannwhitneyu(av,bv,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue
        emit('MAOA_CPM',(w,m),av.median(),bv.median(),*hl(av,bv),p=pr,unit='CPM')
    check=pd.DataFrame(rows,columns='modality analysis wt_n mut_n wt mut estimate lower upper p unit'.split())
    rg=pd.DataFrame(ranges,columns='modality group donors positive total min_pct max_pct min_age max_age recurrent age30_38'.split())
    for name,df in [('checks',check),('range',rg),('donor_values',pd.concat(individual,ignore_index=True))]:
        df.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
    print(check.round(5).to_string(index=False));print(rg.round(5).to_string(index=False))

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    base=Path(__file__).resolve().parent
    cli.add_argument('--root',type=Path,default=base.parent)
    cli.add_argument('--out',type=Path,default=base)
    args=cli.parse_args()
    main(args.root,args.out)
