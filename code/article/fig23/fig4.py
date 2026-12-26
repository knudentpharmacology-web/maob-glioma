"""Draw Fig. 4 from the source summaries in data/ and verify the six adjusted correlations."""
from pathlib import Path
from io import BytesIO
from PIL import Image
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
D=Path(__file__).resolve().parent
src = sp = D / "data"
pur=pd.read_csv(src/'Fig3c_purity.csv')
prot=pd.read_csv(src/'Fig3d_protein.csv')
me=pd.read_csv(sp/'Figure4E.csv').set_index(['subtype','sex'])
grade=pd.read_csv(sp/'Figure5E.csv')
cc=(pd.read_csv(sp/'FigureS6A.csv').merge(grade[['patient','grade']],on='patient',validate='one_to_one')
    .merge(pur[['patient','purity']],on='patient',validate='one_to_one'))
assert len(cc)==582 and len(pur)==768 and len(prot)==98
G=['IDHwt','IDHmut-non-codel','IDHmut-codel']
L=['IDH-wildtype','IDH-mutant, non-codel','IDH-mutant, codel']
C=['#BE412C','#1865A5','#DB881D']; M=['o','s','^']
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8.4,'axes.labelsize':8.5,
'xtick.labelsize':8,'ytick.labelsize':8,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,
'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.width':.6,'ytick.major.width':.6,
'axes.labelcolor':'black','text.color':'black','xtick.color':'black','ytick.color':'black',
'mathtext.fontset':'custom','mathtext.it':'Liberation Sans:italic','mathtext.rm':'Liberation Sans',
'mathtext.cal':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','pdf.fonttype':42,'ps.fonttype':42,'pdf.compression':9})
W,H=174,145
f=plt.figure(figsize=(W/25.4,H/25.4))
def ax(x,y,w,h):
    return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def label(x,y,t,sz=8.5,b=False,ha='center'):
    return f.text(x/W,1-y/H,t,va='center',ha=ha,size=sz,weight='bold' if b else 'normal')
def panel(x,y,c,t):
    label(x,y,c,12.3,True,'left')
    label(x+6,y+.2,t,9.3,True,'left')
def fmt(v):
    return f'{v:.2f}'.replace('-','−')
panel(.6,3,'a','Tumour purity and RNA expression in TCGA')
for j,g in enumerate(G):
    x=13.5+j*54.1
    a=ax(x,15,50,43.7)
    t=pur[pur.idh_1p19q==g]
    assert len(t)==[330,269,169][j]
    u,v=t.purity.to_numpy(),t.MAOB.to_numpy()
    label(x+25,10,L[j]+f'  (n = {len(t)})',8.3,True)
    a.set_axisbelow(True)
    a.grid(axis='y',color='#E3E5E8',lw=.45)
    a.set(xlim=(-.012,1.035),ylim=(4,17),yticks=[4,7,10,13,16],xticks=np.arange(5)/4,
          xticklabels=['0','0.25','0.5','0.75','1'])
    if not j:
        a.set_ylabel(r'$\it{MAOB}$ expression (VST)',labelpad=3.5)
    else:
        a.tick_params(axis='y',labelleft=False,length=0)
        a.spines['left'].set_visible(False)
    coef=np.poly1d(np.polyfit(u,v,1))
    a.scatter(u,v,color=C[j],alpha=.56,marker=M[j],s=[9,8,14][j],linewidths=0)
    uu=np.array([u.min(),u.max()])
    a.plot(uu,coef(uu),lw=2.5,color='white',alpha=.65)
    a.plot(uu,coef(uu),lw=1.4,color=C[j])
    rho=spearmanr(u,v).statistic
    print('Tumour purity',g,len(t),rho)
    a.text(.055,.112,'ρ = '+fmt(rho),transform=a.transAxes,va='center',size=9,weight='bold',
           bbox=dict(fc='white',ec='none',pad=.6))
label(92.5,68.6,'Consensus tumour purity',8.7)
panel(.6,78.5,'b','Promoter methylation and RNA expression in TCGA')
panel(111,78.5,'c','CPTAC protein abundance')
label(6.6,85.1,'Partial Spearman ρ (95% CI), adjusted for purity and grade',8.2,False,'left')
# Signed correlations share the blue and red hues of panels a and c.
# Use a white midpoint and light tints behind the black interval labels.
cm=LinearSegmentedColormap.from_list('corr',[
    (0., C[1]), (.125, '#75A6D0'), (.25, '#AECCE6'), (.50, '#FFFFFF'),
    (.75, '#EABCB4'), (.875, '#D68374'), (1., C[0])],257)
x0=14.1; ww=30.85; hh=17.6
for j,g in enumerate(G):
    mid=x0+(j+.5)*ww
    hdr=['IDH-wildtype','IDH-mutant\nnon-codel','IDH-mutant\ncodel'][j]
    label(mid,93.8,hdr,8.35,True)
    for i,sex in enumerate(['male','female']):
        s=me.loc[(g,sex)]
        m=cc[(cc.sex==sex.title())&(cc.idh_1p19q==g)]
        X=np.column_stack((np.ones(len(m)),rankdata(m.purity),pd.get_dummies(m.grade,drop_first=True).to_numpy(float)))
        Y=np.column_stack((rankdata(m.MAOB),rankdata(m.MAOB_promoter_methylation_beta)))
        z=Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
        r=float(s.partial_rho_purity_grade)
        assert len(m)==int(s.n) and abs(np.corrcoef(z.T)[0,1]-r)<1.e-12
        print('Adjusted methylation',g,sex,len(m),r,s.ci_low,s.ci_high)
        top=99.4+i*hh
        if not j: label(12.4,top+hh/2,sex.title(),8.2,True,'right')
        f.add_artist(Rectangle(((x0+j*ww+.18)/W,1-(top+hh-.18)/H),(ww-.36)/W,(hh-.36)/H,transform=f.transFigure,
                               fc=cm((r+1)/2),ec='none',zorder=-1))
        label(mid,top+4.4,fmt(r),11.1,True)
        label(mid,top+9.4,f'({fmt(s.ci_low)}, {fmt(s.ci_high)})',8.0)
        label(mid,top+13.9,f'n = {int(s.n)}',8.0)
grad=ax(40,137.1,40,2.2)
# Vector colour scale with tiny overlaps to avoid tile seams in PDF viewers.
grad.set(xlim=(-1,1), ylim=(0,1))
for i in range(257):
    grad.add_patch(Rectangle((-1+i*2/257,0),4.2/257,1,
                             facecolor=cm(i/256),edgecolor='none',lw=0))
grad.set(yticks=[],xticks=[-1,0,1],xticklabels=['−1','0','1'])
grad.tick_params(length=0,pad=1.3)
for spine in grad.spines.values():spine.set_visible(False)
label(37.7,138.1,'ρ',8.5)
a=ax(126,86,47,46.4)
a.set_xlim(-.53,1.47)
a.set_ylim(-2.18,2.82)
a.set_yticks([-2,-1,0,1,2])
a.set_ylabel('MAO-B protein (log₂ ratio)',labelpad=3.2)
a.set_xticks([0,1],['IDH-wildtype\n(n = 92)','$IDH1$ R132H\n(n = 6)'])
a.tick_params(axis='x',length=0,pad=4)
a.set_axisbelow(True)
a.grid(axis='y',color='#E3E5E8',lw=.45)
a.axhline(0,color='#BEC4CA',lw=.7,zorder=0)
for j,g in enumerate(G[:2]):
    y=np.sort(prot.loc[prot.idh==g,'MAOB_protein'].to_numpy())
    assert len(y)==[92,6][j]
    # Symmetrical compact beeswarm with no vertical jitter.
    diameter=1.25 if j==0 else 1.95
    dy=5*diameter/46.4; dx=2*diameter/47
    xs=[]
    for k,b in enumerate(y):
        near=(b-y[:k])/dy
        ok=near<1.
        sep=np.sqrt(1.-near[ok]**2)
        xx=np.asarray(xs)[ok]
        options=[0.]+list(xx-sep)+list(xx+sep)
        xs.append(min((t for t in options if np.all((t-xx)**2+near[ok]**2>=1.-1e-9)),key=abs))
    off=np.array(xs)*dx
    a.scatter(j-.088+off,y,s=12.5 if not j else 16,color=C[j],marker=M[j],alpha=.86,linewidth=.26,edgecolor='white',zorder=3)
    xpos=j+.252
    l,m,h=np.quantile(y,[.25,.5,.75])
    print(g,'CPTAC',len(y),l,m,h,off.min(),off.max())
    a.vlines(xpos,l,h,color='black',lw=.9,zorder=4)
    a.hlines([l,h],xpos-.06,xpos+.06,color='black',lw=.9,zorder=4)
    a.hlines(m,xpos-.111,xpos+.111,color='black',lw=1.55,zorder=4)
meta = {'Title':'Tumour purity, promoter methylation and protein abundance',
        'CreationDate':None, 'ModDate':None}
f.savefig(D/'Fig4.pdf',metadata=meta,facecolor='white')
with BytesIO() as stream:
    f.savefig(stream,format='png',dpi=600,facecolor='white')
    stream.seek(0)
    with Image.open(stream) as im:
        rgb=im.convert('RGB')
        rgb.save(D/'Fig4.png',dpi=(600,600))
        rgb.save(D/'Fig4.tif',dpi=(600,600),compression='tiff_lzw')
plt.close(f)
