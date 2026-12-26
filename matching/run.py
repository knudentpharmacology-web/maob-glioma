"""Usage: python run.py atlas.h5ad --out ../private, or use --cached after extraction."""
import argparse,sys,subprocess,os
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('atlas',nargs='?',type=Path,default=Path('data/atlas.h5ad'))
p.add_argument('--cached',action='store_true')
p.add_argument('--out',required=True,type=Path,help='Private directory for data/ and results/')
args=p.parse_args()
atlas=args.atlas.resolve()
code=Path(__file__).resolve().parent
private=args.out.resolve()
if private.is_relative_to(code.parent):
    p.error('Choose a private output outside the repository.')
if args.cached and not (private/'data'/'cells.parquet').exists():
    p.error('No derived profiles in the specified output directory.')
private.mkdir(parents=True,exist_ok=True)
os.chdir(private)
Path('results').mkdir(exist_ok=True)
def run(script,*a,checkfile=None):
    result=subprocess.run([sys.executable,"-B",str(code/script),*a],check=True,stdout=None if not checkfile else subprocess.PIPE,text=True)
    if checkfile:
        print(result.stdout)
        Path('results',checkfile).write_text(result.stdout,encoding='utf8')
if not args.cached: run('analysis/extract.py',str(atlas))
run('analysis/match.py')
run('qa_independent.py',checkfile='method_check.txt')
run('qa_pairs.py',checkfile='pair_check.txt')
run('fig_s8.py','--results','results','--output','results/FigS8.pdf')

