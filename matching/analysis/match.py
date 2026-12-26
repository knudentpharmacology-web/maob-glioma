"""Balanced overlap estimates and disjoint 1:1 profile pairs. No model uses IDH as a causal exposure."""
import os
for env in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[env]='1'
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.stats import mannwhitneyu
from itertools import product
import json

R=Path('results');R.mkdir(exist_ok=True)
GROUPS=['IDHwt','IDHmut']
B=10000
SEED=20261224
STATS=['ac10','log_umi','log_genes','log_umi_no_maob','UMIs','genes','recurrent','age']
DEFAULT=['ac10','log_umi']
PLANS=[
 ('upper',.2,DEFAULT,False),
 ('narrow',.1,DEFAULT,False),
 ('wide',.3,DEFAULT,False),
 ('exclude_maob_from_depth',.2,['ac10','log_umi_no_maob'],False),
 ('genes_instead_of_umi',.2,['ac10','log_genes'],False),
 ('umi_and_genes',.2,['ac10','log_umi','log_genes'],False),
 ('same_recurrence',.2,DEFAULT,True),
 ('all_malignant',.2,DEFAULT,False),
]
def build_pop(frame,upper):
    threshold=frame.ac10.quantile(2/3)
    cut=frame.loc[frame.ac10>=threshold].copy() if upper else frame.copy()
    n=cut.groupby('donor',observed=True)['MAOB'].transform('size')
    d=cut.loc[n >= (20 if upper else 50)].copy().reset_index(drop=True)
    d['positive']=(d.MAOB>0).astype(int)
    d['log_umi']=np.log1p(d.UMIs)
    d['log_genes']=np.log1p(d.genes)
    d['log_umi_no_maob']=np.log1p(d.UMIs-d.MAOB)
    d['recurrent']=(d.specimen=='Recurrent').astype(int)
    d['group']=np.where(d.idh=='IDHwt',0,1)
    assert set(d.idh)==set(GROUPS) and not d.atlas_row.duplicated().any()
    return d,threshold

def grid(d,features,width,stage):
    v=d[features].to_numpy(float)
    center=v.mean(0); sd=v.std(0)
    j=np.floor(((v-center)/sd)/width).astype(int)
    if stage: j=np.column_stack([j,d.recurrent])
    cells,inverse=np.unique(j,axis=0,return_inverse=True)
    return inverse.ravel(),dict(variables='|'.join(features),width=width,exact_specimen=stage,
                     centers='|'.join(map(str,center)),sd='|'.join(map(str,sd)),n_bins=len(cells))

class Block:
    def __init__(self,d,ss,g):
        self.idx=np.where(d.group.to_numpy()==g)[0]
        z=d.iloc[self.idx]
        self.label=GROUPS[g]
        self.names,self.di=np.unique(z.donor.to_numpy(str),return_inverse=True)
        self.size=len(self.names)
        self.tot=np.bincount(self.di)
        self.h=ss[self.idx]
        self.hsize=int(ss.max()+1)
        self.v=z[STATS].to_numpy(dtype=float)
        self.positive=z.positive.to_numpy()
        self.ar=z.atlas_row.to_numpy()
        self.freq=np.bincount(self.di*self.hsize+self.h,minlength=self.size*self.hsize).reshape(self.size,-1)
        self.hit=np.bincount(self.di*self.hsize+self.h,weights=self.positive,minlength=self.size*self.hsize).reshape(self.size,-1)
        self.p=self.freq/self.tot[:,None]; self.q=self.hit/self.tot[:,None]
        self.base=1/(self.tot[self.di]*self.size)
        self.obsrate=self.hit.sum(1)/self.tot
        assert np.allclose(self.base.sum(),1)

def bootstrap_draws(a,b,rng):
    return [rng.multinomial(x.size,np.full(x.size,1/x.size),size=B)/x.size for x in (a,b)]

def overlap_runs(a,b,w1,w2,keep):
    results=[]
    # Common-support bins absent in the original data are absent in every bootstrap sample.
    pieces=[(x.p[:,keep].copy(),x.q[:,keep].copy()) for x in (a,b)]
    for start in range(0,len(w1),256):
        w=w1[start:start+256]; v=w2[start:start+256]
        u=w@pieces[0][0]; y=v@pieces[1][0]; common=np.minimum(u,y); s=common.sum(1)
        ra=np.divide(w@pieces[0][1],u,out=np.zeros_like(u),where=u>0)
        rb=np.divide(v@pieces[1][1],y,out=np.zeros_like(y),where=y>0)
        with np.errstate(divide='ignore',invalid='ignore'):
            at=100*(ra*common).sum(1)/s;bt=100*(rb*common).sum(1)/s
        results.append(np.array([s,at,bt,at-bt]).T)
    return np.concatenate(results,axis=0)

def balance(a,b,wa,wb,mod,tag):
    rows=[]
    for k,key in enumerate(STATS):
        x=a.v[:,k];y=b.v[:,k]
        m1=a.base@x; m2=b.base@y
        sd=np.sqrt((a.base@((x-m1)**2)+b.base@((y-m2)**2))/2)
        h1=wa@x; h2=wb@y
        rows.append(dict(modality=mod,analysis=tag,variable=key,wt_before=m1,mut_before=m2,wt_after=h1,mut_after=h2,
                 pooled_sd_before=sd,smd_before=(m1-m2)/sd if sd else np.nan,smd_after=(h1-h2)/sd if sd else np.nan))
    return rows

def jackknife(a,b,keep,mod,tag):
    rows=[]
    for idx,block in enumerate((a,b)):
        n=block.size
        w=[np.full((n,x.size),1/x.size) for x in [a,b]]
        w[idx]=(1-np.eye(n))/(n-1)
        values=overlap_runs(a,b,*w,keep)
        for donor,(mass,wt,mut,delta) in zip(block.names,values):
            rows.append(dict(modality=mod,analysis=tag,removed_group=block.label,removed_donor=donor,overlap=mass,
                     wt_pct=wt,mut_pct=mut,diff_pp=delta))
    return rows

def run_cem(d,mod,tag,width,features,stage,threshold,rng,rec):
    ss,grid_meta=grid(d,features,width,stage)
    a,b=blocks=[Block(d,ss,i) for i in range(2)]
    am,bm=(x.p.mean(0) for x in blocks)
    common=np.minimum(am,bm);keep=common>0;overlap=common.sum()
    weights=[]; counts={}; r=[]
    for x,marg,prefix in [(a,am,'wt'),(b,bm,'mut')]:
        factor=np.divide(common,marg,out=np.zeros_like(common),where=marg>0)/overlap
        wt=x.base*factor[x.h]
        assert np.isclose(wt.sum(),1) and np.allclose(np.bincount(x.h,weights=wt,minlength=x.hsize),common/overlap)
        weights.append(wt)
        rate=float(100*wt@x.positive); r.append(rate)
        mass=np.bincount(x.di,weights=wt,minlength=x.size)
        retained=np.bincount(x.di,weights=(wt>0).astype(int),minlength=x.size)
        hits=np.bincount(x.di,weights=wt*x.positive,minlength=x.size)
        stat=dict(donors=x.size,profiles=len(x.di),positive=int(x.positive.sum()),
                  donors_retained=int((mass>0).sum()),donors_at_least20=int((retained>=20).sum()),
                  profiles_retained=int((wt>0).sum()),donor_ess=1/np.sum(mass**2),max_donor_share=mass.max())
        counts.update({prefix+'_'+k:v for k,v in stat.items()})
        for j,name in enumerate(x.names):
            rec['donors'].append(dict(modality=mod,analysis=tag,donor=name,idh=x.label,n_input=int(x.tot[j]),
                n_retained=int(retained[j]),raw_rate_pct=x.obsrate[j]*100,matched_weight=mass[j],
                matched_rate_pct=100*hits[j]/mass[j] if mass[j]>0 else np.nan))
    bal=balance(a,b,*weights,mod,tag);rec['balance']+=bal
    loo=jackknife(a,b,keep,mod,tag);rec['leave_one_out']+=loo
    ld=np.array([v['diff_pp'] for v in loo])
    w1,w2=bootstrap_draws(a,b,rng)
    boots=overlap_runs(a,b,w1,w2,keep)
    raw=100*(w1@a.obsrate-w2@b.obsrate)
    ci=np.nanpercentile(boots[:,3],[2.5,97.5]);ci_raw=np.percentile(raw,[2.5,97.5])
    if tag=='upper':
        rec['bootstrap'].append(pd.DataFrame(dict(modality=mod,replicate=np.arange(1,B+1),
            raw_diff_pp=raw,wt_pct=boots[:,1],mut_pct=boots[:,2],diff_pp=boots[:,3],common_mass=boots[:,0])))
    row=dict(modality=mod,analysis=tag,wt_pct=r[0],mut_pct=r[1],diff_pp=r[0]-r[1],ci_low=ci[0],ci_high=ci[1],
       raw_wt_mean_pct=a.obsrate.mean()*100,raw_mut_mean_pct=b.obsrate.mean()*100,raw_mean_diff_pp=100*(a.obsrate.mean()-b.obsrate.mean()),
       raw_ci_low=ci_raw[0],raw_ci_high=ci_raw[1],raw_wt_median_pct=np.median(a.obsrate)*100,
       raw_mut_median_pct=np.median(b.obsrate)*100,raw_HL_pp=np.median(a.obsrate[:,None]-b.obsrate)*100,
       support_mass=overlap,occupied_both=int(keep.sum()),**counts,loo_min=ld.min(),loo_max=ld.max(),
       valid_boot=int(np.isfinite(boots[:,3]).sum()),upper_cut=threshold if tag!='all_malignant' else np.nan,**grid_meta)
    rec['comparisons'].append(row)
    print(f"{mod:8s} {tag:27s} {r[0]:7.3f} vs {r[1]:7.3f}  diff {r[0]-r[1]:+.3f} CI {ci.round(3)} overlap {overlap:.3f} LOO {ld.min():.3f}..{ld.max():.3f}",flush=True)
    return a,b

def exact_flip(x):
    signs=np.array(list(product([-1,1], repeat=len(x))),float)
    return np.mean(np.abs(signs@x)>=abs(x.sum())-1e-10)

def run_pairs(a,b,d,mod,seed,rec):
    # Maximum cardinality among feasible donor pairs, then maximum overlap.
    caps=np.minimum(a.freq[:,None,:],b.freq[None,:,:])
    possible=caps.sum(axis=2)
    similarity=np.minimum(a.p[:,None,:],b.p[None,:,:]).sum(axis=2)
    score=np.where(possible>=20,1+min(a.size,b.size)+similarity,0)
    I,J=linear_sum_assignment(-score)
    ids=[(i,j) for i,j in zip(I,J) if possible[i,j]>=20]
    rng=np.random.default_rng(seed)
    weights=[np.zeros(len(x.h)) for x in [a,b]]
    rows=[]; picks=[]
    for k,(i,j) in enumerate(ids):
        cap=caps[i,j]
        n=cap.sum()
        parts=[]
        for x,l,w in [(a,i,weights[0]),(b,j,weights[1])]:
            pool=np.flatnonzero(x.di==l)
            shuffled=rng.permutation(pool)
            ordered=shuffled[np.argsort(x.h[shuffled],kind='stable')]
            bins=x.h[ordered]
            start=np.cumsum(x.freq[l])-x.freq[l]
            sel=ordered[np.arange(len(ordered))-start[bins]<cap[bins]]
            assert len(sel)==n
            w[sel]=1/(n*len(ids))
            avg=np.divide(x.hit[l],x.freq[l],out=np.zeros(x.hsize),where=x.freq[l]>0)
            parts.append((sel,x.positive[sel].sum(),(cap@avg)*100/n))
        (aa,aw,ew),(bb,bm,em)=parts
        assert np.array_equal(a.h[aa],b.h[bb])
        picks.append(pd.DataFrame(dict(modality=mod,pair=k+1,wt_row=a.ar[aa],mut_row=b.ar[bb],bin_id=a.h[aa])))
        rows.append(dict(modality=mod,pair=k+1,wt_donor=a.names[i],mut_donor=b.names[j],
             profile_pairs=n,overlap=similarity[i,j],wt_positive=aw,mut_positive=bm,
             wt_pct=aw*100/n,mut_pct=bm*100/n,diff_pp=(aw-bm)*100/n,expected_diff_pp=ew-em))
    for x,w in zip([a,b],weights): assert np.isclose(w.sum(),1)
    rec['balance']+=balance(a,b,*weights,mod,'disjoint_1to1')
    ledger=pd.concat(picks,ignore_index=True)
    assert ledger.wt_row.is_unique and ledger.mut_row.is_unique
    ledger.to_csv(Path('data')/('matched_rows_'+mod+'.csv.gz'),index=False)
    rec['pairs']+=rows
    p=pd.DataFrame(rows)
    x=p.diff_pp.to_numpy()
    # Resampling here is conditional on the chosen profile pairs and donor assignment.
    rb=np.random.default_rng(seed+99)
    lo,hi=np.percentile(rb.choice(x,size=(B,len(x)),replace=True).mean(1),[2.5,97.5])
    rr=dict(modality=mod,pairs=len(x),profiles_per_group=len(ledger),wt_pct=p.wt_pct.mean(),
            mut_pct=p.mut_pct.mean(),mean_diff_pp=x.mean(),ci_low=lo,ci_high=hi,
            median_diff_pp=np.median(x),expected_diff_pp=p.expected_diff_pp.mean(),
            wt_higher=int((x>0).sum()),ties=int((x==0).sum()),wt_lower=int((x<0).sum()),
            signflip_p=exact_flip(x),seed=seed)
    print('Matched pairs',rr,flush=True)
    rec['pair_summary'].append(rr)

def main():
    a=pd.read_parquet('data/cells.parquet')
    rec={k:[] for k in ['comparisons','pairs','balance','donors','leave_one_out','bootstrap','pair_summary']}
    for j,mod in enumerate(['cell','nucleus']):
        z=a.loc[a.modality.eq(mod)].copy()
        d,th=build_pop(z,True)
        for k,(tag,width,features,stage) in enumerate(PLANS):
            if tag=='all_malignant': d,th=build_pop(z,False)
            # Keep identical within-modality resamples over the upper-tertile analyses.
            rng=np.random.default_rng(SEED+100*j)
            x,y=run_cem(d,mod,tag,width,features,stage,th,rng,rec)
            if tag=='upper':
                if len(a)==318210:
                    expected=(19,16,11.22) if mod=='cell' else (11,7,27.13)
                    assert (x.size,y.size)==expected[:2] and abs(rec['comparisons'][-1]['raw_HL_pp']-expected[2])<.005
                run_pairs(x,y,d,mod,SEED+10*j,rec)
    for name,lines in rec.items():
        t=pd.concat(lines,ignore_index=True) if name=='bootstrap' else pd.DataFrame(lines)
        if name=='comparisons':
            t.loc[t.analysis=='upper'].to_csv(R/'main.csv',index=False)
        if name=='pair_summary':
            v=t.signflip_p.to_numpy(); ix=np.argsort(v); adj=v.copy()
            adj[ix]=np.minimum(1,np.maximum.accumulate(v[ix]*np.array([2,1])))
            t['holm_p']=adj
        t.to_csv(R/(name+'.csv'),index=False)
if __name__=='__main__': main()
