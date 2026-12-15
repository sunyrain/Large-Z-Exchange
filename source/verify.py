"""QA of the compiled documents. No checks of mathematical validity."""
from pathlib import Path
import fitz, re
if not __debug__:
    raise RuntimeError('Run the checks with assertions enabled.')
for name in ['Large_Z_Exchange']:
 pdf=fitz.open(name+'.pdf')
 assert pdf.metadata['title']=='中性大原子的球对称基态密度与交换修正'
 assert pdf.metadata['author']=='邱江杰 (Jiangjie Qiu)'
 assert 'CC BY 4.0' in pdf.metadata['subject']
 assert any(link.get('uri')=='https://creativecommons.org/licenses/by/4.0/' for link in pdf[0].get_links())
 links=sum(len(p.get_links()) for p in pdf)
 print(name,len(pdf),'pages',len(pdf.get_toc()),'bookmarks',links,'links')
 if Path(name+'.log').is_file():
    log=Path(name+'.log').read_text(encoding='utf-8', errors='replace')
    assert not re.search(r'Overfull|Missing character|Undefined control sequence|Emergency stop|There were undefined references',log)
 for pg in pdf:
    raw=pg.get_text()
    assert len(raw.strip())>50 and '�' not in raw and '$$' not in raw and '??' not in raw
    assert not re.search(r'\\(mathrm|mathcal|tag|operatorname|begin|sum|frac)',raw)
    body=[b for b in pg.get_text('blocks') if 46<b[1]<790]
    assert body and max(b[2] for b in body)<554 and min(b[0] for b in body)>41,pg.number+1
    assert all(0<=a['from'].x0<a['from'].x1<=pg.rect.width for a in pg.get_links())
    pix=pg.get_pixmap(matrix=fitz.Matrix(.75,.75))
    assert pix.width>400 and pix.height>600
 if 'Exchange' in name:
    toc=[t[2] for t in pdf.get_toc() if t[0]==1][2:]
    assert len(toc)==15 and toc==[a['page']+1 for a in pdf[1].get_links()],toc
    tex=Path(name+'.tex').read_text(encoding='utf-8')
    for t in ['I','S1','S2','M2','II','T','G','B','J1','P8b','G1','M6','O13b','11a','9c','K3','S3','V']:
        assert tex.count(r'\tag{'+t+'}')==1,t
    assert not re.search(r'\\textbackslash|\\\$\$|\\fint|\bF1\b|第 5.4 节|第[一二三四五六七八九十0-9]+版|附录 D',tex)
    print('All 15 page-index links match chapter bookmarks. Checked principal equation tags.')
print('All pages rendered. Checked margins, raw tex fragments, missing glyphs and page links.')
