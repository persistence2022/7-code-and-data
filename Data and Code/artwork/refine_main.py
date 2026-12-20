from pathlib import Path
import sys, re, shutil
import pymupdf as fitz
src, ppt, native, out = [Path(a) for a in sys.argv[1:]]
out.mkdir(exist_ok=True,parents=True)
font=Path('C:/Windows/Fonts/times.ttf')
face=fitz.Font(fontfile=str(font))
def replacement(text):
    return {'Uniform minimum':'Earliest uniform crossing','Upper bound':'Uniform bound',
            'Nominal fatigue target':'Nominal index J',
            'Change in member target':'Change in member index',
            'Plate all':'Plate–all','Plate leg':'Plate–leg'}.get(text,text.replace('target','index'))
for i in [1,2,3,4,5,6,7]:
    name='Figure_'+str(i)+'.pdf'
    if i in (1,3):
        shutil.copy2((ppt if i==1 else native)/name,out/name)
        continue
    doc=fitz.open(src/name); p=doc[0]
    runs=[]
    for block in p.get_text('dict',flags=0)['blocks']:
        for line in block.get('lines',[]):
            for sp in line['spans']:
                old=sp['text']; v=replacement(old)
                if i!=2 and old=='Upper bound':v=old
                if i==6 and old=='Equal stiffness':v='Equal ratios (height)' if sp['origin'][0]<300 else 'Equal ratios (E–W)'
                if i==7 and old=='128' and sp['origin'][0]<50:
                    v='127.5'
                if v!=old:
                    a,b=sp['origin']; dy=line['dir'][1]<-.9
                    if i==7 and old=='128' and v=='127.5':
                        a=sp['bbox'][2]-face.text_length(v,fontsize=sp['size'])
                    if old=='Nominal fatigue target':b-=10
                    if 'target ' in old:
                        gap=face.text_length(old,fontsize=sp['size'])-face.text_length(v,fontsize=sp['size'])
                        if dy:b-=gap
                        else:a+=gap
                    if i==6 and 'Change in' in old:a-=1
                    w=face.text_length(v,fontsize=sp['size'])
                    r=fitz.Rect(sp['bbox'])
                    r.x0+=.18;r.x1-=.18;r.y0+=.18;r.y1-=.18
                    p.add_redact_annot(r,fill=False,cross_out=False)
                    runs.append(((a,b),v,sp['size'],90 if dy else 0))
    if i==6:
        p.add_redact_annot(fitz.Rect(0,0,159,160),fill=(1,1,1),cross_out=False)
    if runs or i==6:p.apply_redactions(images=0,graphics=0,text=0)
    def put(pos,txt,sz=8.7,rot=0,col=(.126,.145,.17)):
        p.insert_text(pos,txt,fontname='Maintext',fontfile=str(font),fontsize=sz,rotate=rot,color=col)
    for r in runs:put(*r)
    if i==6:
        sub=fitz.open(native/'Figure_6a.pdf')
        p.show_pdf_page(fitz.Rect(0,0,158,159),sub,0)

    if i==7:
        p.draw_line((56,254),(78,240),width=.6,color=(.72,.28,.02))
        put((80,241),'8 crossbars',9,col=(.65,.24,.02))
    doc.set_metadata({})
    doc.subset_fonts()
    doc.save(out/name,garbage=4,deflate=True)
    print(i,runs,flush=True)
shutil.copy2(ppt/'Graphical_Abstract.pdf',out/'Graphical_Abstract.pdf')

