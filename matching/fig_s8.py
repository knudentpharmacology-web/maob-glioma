"""Render Fig. S8 with diagnostics, leave-one-out estimates and donor-pair contrasts."""
from pathlib import Path
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
import argparse, math
import numpy as np
import pandas as pd

W,H=595.304,841.88977
L,R=51.1,W-51.1
red,blue,orange='#BE412C','#1865A5','#DB881D'
ink,gray,light,soft='#000000','#687987','#D8DFE3','#F0F4F6'

def setup(opt):
    global c
    c=Canvas(str(opt.output),pagesize=(W,H),invariant=1,pageCompression=1)
    for family,base in [('LiberationSerif','T'),('LiberationSans','A')]:
        names={}
        for i,weight in enumerate(('Regular','Bold','Italic','BoldItalic')):
            key=base+('','B','I','BI')[i]
            pdfmetrics.registerFont(TTFont(key,str(opt.fonts/f'{family}-{weight}.ttf')))
            names[('normal','bold','italic','boldItalic')[i]]=key
        pdfmetrics.registerFontFamily(base,**names)

def color(k):return HexColor(k)
def shape(x,y,w,h,fc):
    c.setFillColor(color(fc));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def text(x,y,label,sz=8.25,font='A',align='left',maxw=999):
    label=str(label)
    width=c.stringWidth(label,font,sz)
    assert width<=maxw,(width,maxw,label)
    c.setFillColor(color(ink));c.setFont(font,sz)
    fn={'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align]
    fn(x,H-y,label)
def line(x,y,x2,y2,col=light,width=.5,dash=False):
    c.setStrokeColor(color(col));c.setLineWidth(width)
    if dash:c.setDash(2.6,2.2)
    c.line(x,H-y,x2,H-y2)
    if dash:c.setDash()
def dot(x,y,col=ink,typ='o',r=2.35,filled=True,border=.35):
    c.setStrokeColor(color('#FFFFFF' if filled else col))
    c.setFillColor(color(col if filled else '#FFFFFF'));c.setLineWidth(border)
    if typ=='o':c.circle(x,H-y,r,fill=1,stroke=1)
    elif typ=='s':c.rect(x-r,H-y-r,r*2,r*2,fill=1,stroke=1)
    elif typ in ('d','^'):
        xy=[(-r,0),(0,-r),(r,0),(0,r)] if typ=='d' else [(-r,r*.88),(0,-r),(r,r*.88)]
        p=c.beginPath()
        for i,(a,b) in enumerate(xy):(p.moveTo if i==0 else p.lineTo)(x+a,H-y-b)
        p.close();c.drawPath(p,stroke=1,fill=1)
    else: raise ValueError(typ)
def panel(x,y,tag,label):
    text(x,y,tag,12,'AB');text(x+16,y,label,9.4,'AB')
def legend(y,html,page):
    px=Paragraph(html,ParagraphStyle('caption',fontName='T',fontSize=10.25,leading=12.45))
    _,h=px.wrap(R-L,300);assert y+h<789,(y,h)
    px.drawOn(c,L,H-y-h)
    text(W/2,813.25,page,10.5,'T','center')
    c.showPage();c.save()
def cli():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fonts',type=Path,default=Path('/usr/share/fonts/truetype/liberation'))
    ap.add_argument('--output',type=Path,required=True)
    return ap
def build(opt):
    setup(opt)
    def source(fname):
        x=pd.read_csv(opt.results/(fname+'.csv'))
        return x
    mods=['cell','nucleus']
    assays=['Whole cells','Nuclei']
    main=source('main').query('analysis=="upper"').set_index('modality')
    leave=source('leave_one_out').query('analysis=="upper"')
    balance=source('balance').query('analysis=="upper"').set_index(['modality','variable'])
    pairs=source('pairs')
    summary=source('pair_summary').set_index('modality')
    spec=source('comparisons').set_index(['modality','analysis'])
    panel(L,60,'a','Omitting one donor at a time')
    panel(310,60,'b','Balance of matching variables')
    for j,label in enumerate(('Wildtype omitted','Mutant omitted')):
        dot(76+89*j,77,[red,blue][j],['o','s'][j],2.7)
        text(82+89*j,79.8,label)
    for j,label in enumerate(('Before','Matched')):
        dot(399+58*j,77,[gray,ink][j],['o','s'][j],2.7)
        text(405+58*j,79.8,label)
    for j,mod in enumerate(mods):
        t=leave[leave.modality==mod].sort_values('diff_pp')
        r=main.loc[mod]
        assert len(t)==r.wt_donors+r.mut_donors==t.removed_donor.nunique()
        np.testing.assert_allclose([t.diff_pp.min(),t.diff_pp.max()],[r.loo_min,r.loo_max])
        x=73+j*114;w=103
        text(x+w/2,98,assays[j]+f'  (n = {len(t)})',8.5,'AB','center')
        yt=lambda v:188-2.5*v
        for tick in range(0,31,10):
            line(x,yt(tick),x+w,yt(tick),ink if tick==0 else light,.55)
            if not j:text(x-3,yt(tick)+2.8,tick,8,'A','right')
        line(x,yt(r.diff_pp),x+w,yt(r.diff_pp),gray,.86,True)
        for i,(_,item) in enumerate(t.iterrows()):
            k=0 if item.removed_group=='IDHwt' else 1
            dot(x+(i+.5)*w/len(t),yt(item.diff_pp),[red,blue][k],['o','s'][k],1.65 if j==0 else 2.2,True,.25)
        text(x+w/2,201,f'{r.loo_min:.2f}–{r.loo_max:.2f} pp',8.3,'AB','center')
    c.saveState();c.translate(53.5,H-150);c.rotate(90)
    text(0,H,'wt − mut (pp)',8.5,'A','center');c.restoreState()
    xx=lambda v:396+v*353
    for n in range(5):
        x=xx(n/10)
        line(x,93,x,187,gray if n==1 else light,.55,n==1)
        text(x,198,f'{n/10:.1f}',8.1,'A','center')
    line(xx(0),187,xx(.4),187,ink,.6)
    for j,mod in enumerate(mods):
        text(310,119+45*j,assays[j],8.0,'AB')
        for k,var in enumerate(('ac10','log_umi')):
            z=balance.loc[(mod,var)]
            y=106+j*45+20*k
            text(388,y+2.8,['Score','log UMI'][k],8.25,'A','right')
            a,b=xx(abs(z.smd_before)),xx(abs(z.smd_after))
            line(a,y,b,y,gray,1.05)
            dot(a,y,gray,'o',2.7);dot(b,y,ink,'s',2.5)
    text(181,216,'Donor omissions ranked by difference',8.3,'A','center')
    text(464,216,'Absolute standardised difference',8.3,'A','center')
    line(L,228,R,228)
    panel(L,245,'c','One-to-one matching of profiles within disjoint donor pairs')
    for j,mod in enumerate(mods):
        x=[73,350][j];w=[255,192][j]
        t=pairs[pairs.modality==mod].sort_values('diff_pp')
        r=summary.loc[mod]
        assert len(t)==r.pairs and t.profile_pairs.sum()==r.profiles_per_group
        np.testing.assert_allclose(t.wt_pct-t.mut_pct,t.diff_pp)
        np.testing.assert_allclose(t.diff_pp.mean(),r.mean_diff_pp)
        assert (t.diff_pp>0).sum()==r.wt_higher and (t.diff_pp==0).sum()==r.ties
        text(x+w/2,263,assays[j]+f'  ({len(t)} donor pairs)',8.75,'AB','center')
        yt=lambda v:363-1.22*v
        for tick in range(0,61,20):
            line(x,yt(tick),x+w,yt(tick),ink if tick==0 else light,.6)
            if not j:text(x-3,yt(tick)+2.8,tick,8,'A','right')
        for i,v in enumerate(t.diff_pp):
            xp=x+(i+.5)*w/len(t)
            k=0 if v>0 else 1 if v<0 else 2
            col=[red,blue,gray][k]
            line(xp,yt(0),xp,yt(v),col,2.0)
            dot(xp,yt(v),col,['o','s','d'][k],2.6)
        text(x+w/2,385,f'{int(r.profiles_per_group):,} profile pairs     •     wt higher in {int(r.wt_higher)} of {len(t)} pairs',8.35,'A','center')
    c.saveState();c.translate(53.5,H-321);c.rotate(90)
    text(0,H,'wt − mut (pp)',8.5,'A','center');c.restoreState()
    line(L,398,R,398)
    panel(L,417,'d','Sensitivity to bin width, depth measure and specimen status')
    text(L+1,438,'Matching specification',8.4,'AB')
    for j,name in enumerate(assays):
        text(250+167*j,438,name+' (pp)',8.35,'AB','center')
        text(330+167*j,438,'95% CI',8.35,'AB','center')
    line(L,445,R,445,gray)
    shape(L,446,R-L,19.2,soft)
    definitions=[('upper','Score and log UMI (0.2 SD)'),('narrow','Narrower bins (0.1 SD)'),('wide','Wider bins (0.3 SD)'),
                 ('exclude_maob_from_depth','UMI excluding MAOB'),('genes_instead_of_umi','Gene count in place of UMI'),
                 ('umi_and_genes','UMI and gene count'),('same_recurrence','Also matched for recurrence'),('all_malignant','All malignant profiles')]
    for j,mod in enumerate(mods):
        x=209+167*j;w=84
        cap=(20,50)[j]
        mapx=lambda v:x+w*v/cap
        for tick in range(0,cap+1,[5,10][j]):
            xt=mapx(tick)
            line(xt,447,xt,604,gray if tick==0 else light,.52,tick==0)
            text(xt,616,tick,8,'A','center')
        line(x,604,x+w,604,ink,.65)
        for i,(key,label) in enumerate(definitions):
            y=455+i*19.7
            if not j:
                if 'MAOB' in label:
                    text(L+1,y+2.8,'UMI excluding',8.55);text(L+57,y+2.8,'MAOB',8.55,'AI')
                else:text(L+1,y+2.8,label,8.55,'A' if i else 'AB')
            r=spec.loc[(mod,key)]
            assert 0<r.ci_low<r.diff_pp<r.ci_high<cap and r.valid_boot==10000
            line(mapx(r.ci_low),y,mapx(r.ci_high),y,ink,1.0)
            dot(mapx(r.diff_pp),y,ink,'o' if i else 's',2.5)
            text(x+121,y+2.8,f'[{r.ci_low:.2f}, {r.ci_high:.2f}]',8.3,'A' if i else 'AB','center')
    html=('<b>Fig. S8&#160;&#160;Sensitivity of matched <i>MAOB</i> detection to donor selection and matching criteria.</b> '
          'Differences are IDH-wildtype (wt) minus IDH-mutant (mut) in percentage points (pp). '
          '<b>(a)</b> Each point shows the estimate after omitting one donor and repeating the matching on astrocytic score and ln(1 + total UMIs). Horizontal dashed lines mark estimates with all eligible donors. Labels give the range across omissions. '
          '<b>(b)</b> Absolute standardised mean differences before and after matching. The dashed line marks 0.10. '
          '<b>(c)</b> Each symbol shows one wildtype–mutant donor pair after separate one-to-one matching. Red circles indicate higher detection in wildtype tumours, blue squares higher detection in mutant tumours and a grey diamond a tie. Pairs are ranked by difference. '
          '<b>(d)</b> Weighted differences with pointwise 95% confidence intervals from 10,000 donor bootstrap samples. The first row uses 0.2 standard deviations (SD) per variable, as in Fig. 3a. Gene count denotes the number of detected genes. Only the last row includes malignant profiles outside the upper tertile. Table S2d gives all estimates.')
    legend(639,html,16)
if __name__=='__main__':
    ap=cli()
    ap.add_argument('--results',type=Path,required=True)
    build(ap.parse_args())
