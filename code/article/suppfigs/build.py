"""Rebuild the supplementary graphs from their numerical exports."""
from pathlib import Path
import fitz
from style import ROOT
import molecular,outcomes,methylation
(ROOT/'figures').mkdir(exist_ok=True)
molecular.figure3()
outcomes.figure5()
methylation.build()
for fig,src in [('S5',['S5a-d','S5e-f']),('S6',['S6']),('S7',['S7'])]:
 out=fitz.open()
 for i,code in enumerate(src):
  d=fitz.open(ROOT/f'figures/Figure{code}.pdf')
  area=d[0].rect* (174/180)
  page=out.new_page(width=area.width,height=area.height);page.show_pdf_page(page.rect,d,0)
  d.close()
 out.save(ROOT/f'Fig{fig}.pdf',garbage=4,deflate=True)
 out.close()
