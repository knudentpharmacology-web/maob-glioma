"""Recreate v14 profiles using the original immutable extractor. Run from package root."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import zaman_extract as zx

def digest(path):
    with open(path,'rb') as fh:
        return hashlib.file_digest(fh,'sha256').hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('atlas',type=Path)
    ap.add_argument('--ref',type=Path,default=Path('data/ref.csv'))
    args=ap.parse_args()
    root=Path('data'); root.mkdir(exist_ok=True)
    dest=Path('results'); dest.mkdir(exist_ok=True)
    if args.atlas.stat().st_size!=7253526062: raise ValueError("Incomplete or different H5AD")
    print('Checking H5AD',flush=True)
    hs=digest(args.atlas)
    if hs!=zx.SHA256: raise ValueError("H5AD checksum mismatch")
    print('H5AD verified',hs,flush=True)
    with h5py.File(args.atlas,'r',rdcc_nbytes=32*1024**2) as h:
        selected,cell=zx.design(h,root)
        print('Extracting',cell.shape[0],'malignant profiles',flush=True)
        cell=zx.extract(h,cell)
    zx.summarise(selected,cell,root)
    # Compare against the privately retained archive; no data from it enter the estimator.
    refcheck={'sha256_h5ad':hs,'original_extractor_sha256':digest(Path(zx.__file__)),
              'profiles':len(cell),'donors':int(len(selected))}
    if args.ref.exists():
        def sort(p):
            return pd.read_csv(p,float_precision='round_trip').sort_values(['donor','stratum']).reset_index(drop=True)
        a=sort(root/'zaman_donor_counts.csv'); b=sort(args.ref)
        pd.testing.assert_frame_equal(a,b,check_exact=False,check_dtype=False,rtol=1e-10,atol=1e-10)
        refcheck.update({'v14_input_sha256':digest(args.ref),'v14_fields':len(b.columns),
                         'v14_rows':len(b),'v14_all_rows_verified':True})
        print('Verified matching v14 rows and fields:',b.shape,flush=True)
    cols=['sample','donor','idh','diagnosis','specimen','modality','age','sex','grade']
    cell=cell.rename_axis('atlas_row').reset_index().rename(columns={'cell_het_paper_id':'sample'}).merge(
       selected[cols],on='sample',how='left',validate='m:1',sort=False)
    assert (cell.modality.astype(str)==cell.suspension_type.astype(str)).all()
    assert cell.atlas_row.is_unique and len(cell)==318210 and cell.donor.nunique()==56
    cell.sort_values('atlas_row').to_parquet(root/'cells.parquet',index=False)
    refcheck['parquet_sha256']=digest(root/'cells.parquet')
    (dest/'input_check.json').write_text(json.dumps(refcheck,indent=2)+'\n')
    print('Profiles ready',flush=True)
if __name__=='__main__': main()
