"""Draw the complete supplementary Figure S3 from the archived CSV exports."""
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
def pformat(p):
    if pd.isna(p):return '–'
    if p>=.001:return f'{p:.3g}'
    a,b=f'{p:.2e}'.split('e')
    return a+' × 10',str(int(b)).replace('-','−')

def shiftrow(t):
    return [int(t.n_a),int(t.n_b),t.value_a,t.value_b,t.estimate,t.ci_low,t.ci_high,t.p_holm]

def build(opt):
    setup(opt)
    ter=pd.read_csv(opt.tertiles)
    at=pd.read_csv(opt.atlas)
    df=pd.read_csv(opt.s3d)
    tt=pd.read_csv(opt.tests)
    sm=ter[ter.astrocytic_tertile=='High'].copy()
    sm['diagnosis']=sm.group.map({'IDHwt':'GBM','IDHmut-non-codel':'ASTR','IDHmut-codel':'ODG'})
    sm['MAOB_pct']=sm.pct_MAOB_positive
    q=at[(at.stratum=='high_ac10') & (at.n>=20)]
    np.testing.assert_allclose(q.MAOB_pct,100*q.MAOB_positive/q.n)
    sets=(sm,q[q.modality=='cell'],q[q.modality=='nucleus'])
    for j,(name,ds,count) in enumerate(zip(('Smart-seq2','Atlas whole cells','Atlas nuclei'),sets,((19,9,6),(19,9,7),(11,6,1)))):
        x=72+j*160
        panel(x-20 if j==0 else x-5,61,'abc'[j],name)
        top,bot=82,266
        y=lambda rate:bot-(bot-top)*rate/100
        for tick in [0,20,40,60,80,100]:
            line(x,y(tick),x+149,y(tick))
            if j==0:text(x-4,y(tick)+2.8,str(tick),8,'A','right')
        if j==0:line(x,top,x,bot+6,ink,.55)
        line(x,bot+6,x+149,bot+6,ink,.55)
        for k,(g,label,col,mk) in enumerate(zip(('GBM','ASTR','ODG'),('GBM','Astro','Oligo'),(red,blue,orange),('o','s','^'))):
            v=np.sort(ds.loc[ds.diagnosis==g,'MAOB_pct'].values)
            assert len(v)==count[k]
            centre=x+23+50*k
            used=[];xs=[]
            for val in v:
                kx=next(shift for shift in [0]+[s*r for r in range(1,10) for s in (-1,1)]
                        if all(abs(yy-y(val))>4.8 or shift!=sx for yy,sx in used))
                xs.append(kx*4.8);used.append((y(val),kx))
            xs=np.array(xs)-(min(xs)+max(xs))/2
            for a,b in zip(xs,v):dot(centre-3+a,y(b),col,mk,2.3)
            if len(v)>1:
                med=y(np.median(v))
                start=centre+max(xs)+1.3
                line(start,med,start+7.7,med,ink,1.8)
            text(centre,284,label,8.45,'A','center')
            text(centre,294.5,f'n = {len(v)}',8,'A','center')
    c.saveState();c.translate(53.4,H-174);c.rotate(90)
    text(-40,H,'MAOB',8.7,'AI');text(-13.5,H,'detection (%)',8.7)
    c.restoreState()
    line(L,309,R,309)
    panel(L,331,'d','Wildtype–mutant differences in donor detection rates')
    widths=[L+2,L+69,L+190,L+240,L+278,L+370,L+460]
    for i,lab in enumerate(('Assay','Subset or marker','wt / mut','wt (%)','mut (%)','HL shift (95% CI), pp','Holm P')):
        text(widths[i],351,lab,8.35,'AB','left' if i<2 else 'center')
    line(L,357,R,357,gray)
    rows=[]
    def z(typ,scope,gn='MAOB'):
        sub=df[(df.modality==typ)&(df.analysis==scope)&(df.gene==gn)]
        assert len(sub)==1
        r=sub.iloc[0]
        return [int(r.n_wt),int(r.n_mut),r.median_wt_pct,r.median_mut_pct,r.hl_pp,r.ci_low_pp,r.ci_high_pp,r.p_holm]
    smart=tt[tt.analysis=='top astrocytic-score tertile only']
    assert len(smart)==1
    rows.append(('Smart-seq2','Upper tertile',shiftrow(smart.iloc[0])))
    for g in ('MAOB','GFAP'):
        rows.append(('',g+' (nine-gene score)',z('Smart-seq2','high_ac9',g)))
    for title,m in [('Whole cells','cell'),('Nuclei','nucleus')]:
        rows.append((title,'All malignant profiles',z(m,'all')))
        rows.append(('', 'Upper tertile',z(m,'high_ac10')))
    for label,variable,subset in [('Upper tertile, shared','Upper tertile','Eligible for both'),('ALPCs, shared','ALPC','Eligible for both'),('Excluding ALPCs','Excluding ALPC','All donors')]:
        sub=tt[(tt.variable==variable)&(tt.subset==subset)]
        assert len(sub)==1
        rows.append(('Whole cells' if label.startswith('Upper') else '',label,shiftrow(sub.iloc[0])))
    for part,(idx,ds) in enumerate(zip((0,4,6),sets)):
        r=rows[idx][2]
        nodes=[ds.loc[ds.diagnosis.eq('GBM')==b,'MAOB_pct'] for b in (True,False)]
        np.testing.assert_allclose([len(v) for v in nodes]+[v.median() for v in nodes],r[:4])
    for i,(assay,label,v) in enumerate(rows):
        n1,n2,a,b,h,lo,hi,p=v
        y0=373+i*21.5
        if i in (3,5,7):line(L,y0-13.8,R,y0-13.8)
        if i in (7,8):shape(L,y0-13.7,R-L,21.5,soft)
        text(widths[0],y0,assay,8.5,'AB')
        if i in (1,2):
            gene,tail=label.split(' ',1)
            text(widths[1],y0,gene,8.5,'AI')
            text(widths[1]+27,y0,tail,8.4)
        else:text(widths[1],y0,label,8.55)
        def fm(v):return f'{v:.2f}'.replace('-','−')
        for j,vv in enumerate((f'{n1} / {n2}',fm(a),fm(b),f'{fm(h)} ({fm(lo)}, {fm(hi)})',pformat(p)),start=2):
            if isinstance(vv,tuple):
                start=widths[j]-(c.stringWidth(vv[0],'A',8.5)+c.stringWidth(vv[1],'A',6.8))/2
                text(start,y0,vv[0],8.5)
                text(start+c.stringWidth(vv[0],'A',8.5),y0-3.55,vv[1],6.8)
            else:text(widths[j],y0,vv,8.5,'A','center')
    line(L,y0+8,R,y0+8,gray)
    html=('<b>Fig. S3&#160;&#160;<i>MAOB</i> detection by diagnosis and cell selection.</b> '
          '<b>(a–c)</b> Each point shows detection in one tumour with ≥20 malignant profiles in the upper tertile of the ten-gene astrocytic score. Red circles indicate IDH-wildtype glioblastomas (GBM), blue squares IDH-mutant astrocytomas (Astro) and orange triangles oligodendrogliomas (Oligo). Black lines mark group medians. Only one oligodendroglioma contributed enough nuclei for this analysis. We show this tumour without a group estimate. Table S2b reports the diagnosis-specific comparisons. '
          '<b>(d)</b> The two mutant diagnoses are pooled. Counts and median detection rates are given for wildtype (wt) and mutant (mut) tumours. Hodges–Lehmann (HL) shifts are wt minus mut in percentage points (pp), with pointwise 95% confidence intervals. The nine-gene score excludes both <i>MAOB</i> and <i>GFAP</i>. Holm correction covered the two Smart-seq2 gene tests and, separately, the four atlas comparisons of all malignant profiles or the upper tertile. Dashes indicate no Holm adjustment in these families. Shaded rows use the same 27 donors for the upper tertile and astrocyte-like progenitor cells (ALPCs). The final row covers all malignant cells remaining after ALPC exclusion, irrespective of score. Tables S2 and S2b give the full results.')
    legend(597,html,10)

if __name__=='__main__':
    ap=cli()
    for field in ['atlas','tertiles','s3d','tests']:ap.add_argument('--'+field,required=True,type=Path)
    build(ap.parse_args())
