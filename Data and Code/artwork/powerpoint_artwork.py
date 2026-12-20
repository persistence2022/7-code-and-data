import argparse
import csv
import math
import json
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from win32com.client import dynamic
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pymupdf

FONT = "Times New Roman"
INK, MUTED, STEEL, PALE = "182839", "435C70", "698192", "BECFD9"
ORANGE, BLUE, HIGH, GRAY, WHITE = "B6440B", "00649B", "00649B", "A0B0BC", "FFFFFF"
COLS=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def rgb(code):
    return int.from_bytes(bytes.fromhex(code),"little")

class Drawing:
    def __init__(self,app,path,width,height,caption):
        self.path=path
        self.app=app
        self.pres=app.Presentations.Add(0)
        self.pres.PageSetup.SlideWidth=width
        self.pres.PageSetup.SlideHeight=height
        self.page=self.pres.Slides.Add(1,12)
        self.page.FollowMasterBackground=0
        self.page.Background.Fill.ForeColor.RGB=rgb(WHITE)
        self.shapes=self.page.Shapes
        self.count=0
        self.names=[]
        self.caption=caption
        self.labels=[]
        self.w=width
        self.h=height

    def close(self):
        if self.pres is not None:
            self.pres.Saved=-1
            self.pres.Close()
            self.pres=None

    def tag(self,obj,label):
        self.count+=1
        name=f"{self.count:03d} {label}"
        obj.Name=name
        self.names.append(name)

    def group(self,label):
        if len(self.names)>1:
            g=self.shapes.Range(self.names).Group()
            g.Name=label
        self.names.clear()

    def text(self,x,y,s,size=10,face="R",color=INK,align="start"):
        tw=pdfmetrics.stringWidth(s,face,size)
        left=x-{"start":0,"middle":.5,"end":1}[align]*tw
        if left<0 or left+tw>self.w:
            print("Check label width",s,left,left+tw)
        w=min(tw+4,self.w-left)
        if align=="middle":
            w=min(w,2*x,2*(self.w-x))
            left=x-w/2
        elif align=="end":
            left=max(0,x-w)
        h=size*1.14
        obj=self.shapes.AddTextbox(1,left,y-size*.93,w,h)
        self.tag(obj,s)
        t=obj.TextFrame
        t.AutoSize=0
        t.WordWrap=0
        t.MarginLeft=t.MarginRight=t.MarginTop=t.MarginBottom=0
        t.VerticalAnchor=3
        r=t.TextRange
        r.Text=s
        r.Font.Name=FONT
        r.Font.Size=size
        r.Font.Bold=-1 if face=="B" else 0
        r.Font.Italic=-1 if face=="I" else 0
        r.Font.Color.RGB=rgb(color)
        r.ParagraphFormat.Alignment={"start":1,"middle":2,"end":3}[align]
        self.labels.append(s)
   
    def line(self,x1,y1,x2,y2,color=STEEL,width=.8,dashed=False,arrow=False,label="Line"):
        obj=self.shapes.AddConnector(1,x1,y1,x2,y2)
        self.tag(obj,label)
        line=obj.Line
        line.ForeColor.RGB=rgb(color)
        line.Weight=width
        if dashed: line.DashStyle=4
        if arrow: line.EndArrowheadStyle=2

    def arrow(self,x1,y1,x2,y2,color=BLUE,width=1):
        self.line(x1,y1,x2,y2,color,width,False,True,"Direction")

    def disk(self,x,y,r,fill,edge=None,width=.6):
        obj=self.shapes.AddShape(9,x-r,y-r,2*r,2*r)
        self.tag(obj,"Marker")
        obj.Fill.Solid()
        obj.Fill.ForeColor.RGB=rgb(fill)
        obj.Line.Visible=-1 if edge else 0
        if edge:
            obj.Line.ForeColor.RGB=rgb(edge)
            obj.Line.Weight=width

    def panel(self,x,y,c,text):
        self.text(x,y,"("+c+")",12,"B")
        self.text(x+20,y,text,11.5,"B")

    def plan(self,x,y,r,high=None):
        pts=[(x+r,y),(x,y-r),(x-r,y),(x,y+r)]
        for a,b in zip(pts,pts[1:]+pts[:1]):
            self.line(*a,*b,STEEL,1.15)
        for i,(xx,yy) in enumerate(pts):
            fill=GRAY if high is None else HIGH if i in high else WHITE
            self.disk(xx,yy,r*.225,fill,HIGH if fill==HIGH else MUTED,.9)

    def matrix(self,x,y,code,dx,dy,r):
        for k in range(7):
            for i in range(4):
                high=code is not None and i in COLS[int(code[k])]
                fill=GRAY if code is None else HIGH if high else WHITE
                self.disk(x+(i-1.5)*dx,y+(3-k)*dy,r,fill,HIGH if high else MUTED,.4)

    def save(self):
        dest=self.path.with_suffix(".pptx")
        self.pres.RemoveDocumentInformation(4)
        self.pres.SaveAs(str(dest),24)
        self.close()
        saved=self.app.Presentations.Open(str(dest),-1,0,0)
        try:
            assert saved.Slides.Count==1
            saved.SaveAs(str(self.path.with_suffix(".pdf")),32)
        finally:
            saved.Close()
        self.check()

    def check(self):
        ns={"p":"http://schemas.openxmlformats.org/presentationml/2006/main",
            "a":"http://schemas.openxmlformats.org/drawingml/2006/main"}
        with ZipFile(self.path.with_suffix(".pptx")) as z:
            tree=ET.fromstring(z.read("ppt/slides/slide1.xml"))
            lookup=lambda query:tree.findall(".//"+query,ns)
            total_shapes=len(lookup("p:sp"))
            text_boxes=len([el for el in lookup("p:sp") if el.findall(".//a:t",ns)])
            report={"file":self.path.name,"slides":1,"groups":len(lookup("p:grpSp")),
                    "editable_text_boxes":text_boxes,"other_native_shapes":total_shapes-text_boxes,
                    "native_connectors":len(lookup("p:cxnSp")),"pictures":len(lookup("p:pic")),
                    "native_objects_excluding_groups":total_shapes+len(lookup("p:cxnSp"))}
            assert report["pictures"]==0 and report["native_objects_excluding_groups"]==self.count
            assert text_boxes==len(self.labels)
        with pymupdf.open(self.path.with_suffix(".pdf")) as doc:
            assert len(doc)==1
            page=doc[0]
            fonts=[f[3] for f in page.get_fonts()]
            assert all(doc.extract_font(f[0])[-1] for f in page.get_fonts())
            assert not page.get_images()
            spans=[s for block in page.get_text("dict")["blocks"] for line in block.get("lines",[]) for s in line["spans"] if s["text"].strip()]
            report.update({"pdf_fonts_embedded":fonts,"smallest_font_pt":round(min(s["size"] for s in spans),2),
                           "width_mm":round(page.rect.width*25.4/72,2),"height_mm":round(page.rect.height*25.4/72,2)})
            assert report["smallest_font_pt"]>=8
            for j,a in enumerate(spans):
                rect=pymupdf.Rect(a["bbox"])
                if not page.rect.contains(rect):
                    print("Check text edges",a["text"])
                for b in spans[j+1:]:
                    overlap=rect & pymupdf.Rect(b["bbox"])
                    if overlap.width>1.7 and overlap.height>2:
                        print("Check text spacing",a["text"],b["text"])
            raster=page.get_pixmap(dpi=600)
            raster.save(self.path.with_suffix(".png"))
            report["width_px"]=raster.width
            report["height_px"]=raster.height
            preview=self.path.with_name(self.path.name+"_preview.png")
            scale=1400/page.rect.width
            page.get_pixmap(matrix=pymupdf.Matrix(scale,scale)).save(preview)
        self.path.with_name(self.path.name+"_audit.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
        self.path.with_name(self.path.name+"_caption.txt").write_text(self.caption+"\n",encoding="utf-8")
        print(report,flush=True)

def abstract(d,root):
    import json
    rows=read(root/"spatial_study/results/critical_load_effects.csv")
    select={r["Class"]:r for r in rows if r["Scale"]=="Design"}
    levels=json.loads((root/"level_search/results/summary.json").read_text(encoding="utf-8-sig"))
    best=next(r for r in levels if r["pair"]=="Design")
    def crossing(name):
        if name=="By level":
            ends=[best["critical_lower"],best["critical_upper"]]
        else:
            base="Uniform" if name=="Uniform" else "Mixed"
            row=select["Adjacent" if name=="Uniform" else name]
            ends=[float(row[base+k]) for k in ("Lower","Upper")]
        assert round(ends[0],6)==round(ends[1],6)
        return sum(ends)/2
    test=best["load"]
    assert test==1.0754 and best["total"]==6**7
    assert best["level_counts"][:2]==[0,0]
    d.text(184.5,13,"Uniform stiffness can miss a fatigue threshold crossing",13,"B",INK,"middle")
    d.text(184.5,26,"Linear elastic lattice tower, 17 m span, fixed marginal spectra and range-only fatigue",9.5,"R",MUTED,"middle")
    d.line(5,32,364,32,PALE,.65)
    d.text(25,44,"Levels",10,"B",INK,"middle")
    d.text(52,44,"Layout",10,"B")
    d.text(234,44,"First load multiplier λ at a nominal index of 0.8",10,"B",INK,"middle")
    def X(t): return 122+(t-1.0752)*187000
    d.line(X(test),49,X(test),125,INK,.7,True)
    d.group("Threshold and load scale")
    for j,(code,label) in enumerate([(best["witness"],"By level"),("0000000","Adjacent"),("1111111","Opposite"),(None,"Uniform")]):
        yy=58+j*19
        val=crossing(label)
        hue=("00836A","D55E00","0072B2","20252B")[j]
        d.arrow(7,yy+7.6,7,yy-7.6,MUTED,.55)
        d.matrix(26,yy,code,7,2.25,.82)
        d.text(52,yy+3.5,label,10.5,"B")
        xx=X(val)
        if j==0:
            d.line(xx,yy,X(1.0764),yy,PALE,.6)
        elif j==3:
            d.line(X(1.0752),yy,xx-47,yy,PALE,.6)
            d.line(xx,yy,X(1.0764),yy,PALE,.6)
        else:
            d.line(X(1.0752),yy,xx,yy,PALE,.6)
            d.line(xx+47,yy,X(1.0764),yy,PALE,.6)
        if j in (0,2):
            d.disk(xx,yy,2.95,hue)
        else:
            obj=(d.shapes.AddShape(1,xx-2.68,yy-2.68,5.36,5.36) if j==1
                 else d.shapes.AddShape(7,xx-3.8,yy-4.4,7.6,6.6))
            d.tag(obj,label+" load marker")
            obj.Fill.Solid()
            obj.Fill.ForeColor.RGB=rgb(hue)
            obj.Line.Visible=0
        d.text(xx-7 if j in (0,3) else xx+7,yy+3.4,f"{val:.6f}",10,"B",hue,"end" if j in (0,3) else "start")
        d.group(label+" layout")
    d.line(X(1.0752),125,X(1.0764),125,MUTED,.7)
    for i in range(7):
        t=1.0752+i*.0002
        d.line(X(t),125,X(t),127.4,MUTED,.65)
        d.text(X(t),136,f"{t:.4f}",9.5,"B" if abs(t-test)<1e-7 else "R",INK,"middle")
    for x,fill,edge,s in [(8,HIGH,HIGH,"10"),(32,WHITE,MUTED,"0.1"),(57,GRAY,MUTED,"Uniform")]:
        d.disk(x,132.8,2.2,fill,edge,.62)
        d.text(x+5,136,s,9,"R")
    d.line(5,141,364,141,PALE,.65)
    d.text(184.5,154,f'At λ = {test:.4f}, only layouts that change with height exceed 0.8 ({best["exceed"]:,} of {best["total"]:,}).',10,"B",INK,"middle")
    d.group("Scale, legend and screening outcome")
    d.save()

def model(d,root):
    nodes={int(r["NodeID"]):tuple(float(r[k]) for k in ("X_mm","Y_mm","Z_mm"))
           for r in read(root/"mechanical_study/inputs/nodes.csv")}
    members=read(root/"mechanical_study/inputs/members.csv")
    assert len(nodes)==89 and len(members)==228
    def projected(node):
        x,y,z=nodes[node]
        ca,sa=math.cos(.408),math.sin(.408)
        return 62+.002185*(ca*x-sa*y),214-.002185*(z+.20*(sa*x+ca*y))
    def depth(node):
        x,y,_=nodes[node]
        return math.sin(.408)*x+math.cos(.408)*y
    ports=[]
    for row in sorted(members,key=lambda r:-depth(int(r["NodeI"]))-depth(int(r["NodeJ"]))):
        i,j=int(row["NodeI"]),int(row["NodeJ"])
        kind=int(row["MemberClass"])
        far=depth(i)+depth(j)>0
        if kind==3 and max(nodes[i][2],nodes[j][2])<81900:
            ports.append(max((i,j),key=lambda n:math.hypot(*nodes[n][:2])))
        d.line(*projected(i),*projected(j),GRAY if far else INK,
               {1:1.1,2:.5,3:.68}[kind],label="Member "+row["ElementID"])
    assert len(ports)==56 and len(set(ports))==28
    for n in sorted(set(ports)):
        d.disk(*projected(n),1.9,ORANGE,WHITE,.35)
    for n in range(85,89):
        d.line(*projected(n),*projected(89),BLUE,.65)
    x,y=projected(89)
    d.disk(x,y,2.2,BLUE)
    d.line(x+4,y,76,y,STEEL,.6)
    d.text(79,y+3,"87.5 m",9,"R",BLUE)
    for n in range(1,5):
        x,y=projected(n)
        d.line(x-3.6,y,x+3.6,y,INK,.9)
        for dx in [-2,0,2]:
            d.line(x+dx+1,y,x+dx-1,y+2.6,INK,.5)
    for j in range(7):
        y=214-.002185*(5850+11700*j)
        d.text(20,y+3.0,str(j+1),9,"B",ORANGE,"middle")
        d.line(27,y,39,y,PALE,.65)
    d.text(20,37,"Level",9,"R",MUTED,"middle")
    d.text(62,233,"17 m span",10,"B",INK,"middle")
    d.text(62,246,"89 nodes, 228 members",10,"R",INK,"middle")
    d.text(62,259,"56 rotational springs",10,"B",ORANGE,"middle")
    d.text(62,272,"Two per marked site",9.5,"R",MUTED,"middle")

def figure(d,root):
    d.panel(5,13,"a","Tower model")
    model(d,root)
    d.group("a. Tower model with 228 members and 28 spring sites")
    d.line(123,4,123,274,PALE,.8)
    d.arrow(113,44,133,44)
    d.panel(135,13,"b","Stiffness assignments at the 56 rotational ports")
    d.text(135,28,"Design (0.1, 10)",10,"B",MUTED)
    d.text(226,28,"A24 (0.04801, 0.28192)",10,"B",MUTED)
    d.text(461,28,"A20 (0.04962, 0.28447)",10,"B",MUTED,"end")
    d.arrow(141,74,155,74,MUTED,.7)
    d.arrow(141,74,141,60,MUTED,.7)
    d.text(157,77,"X",9,"I",MUTED)
    d.text(138,57,"Y",9,"I",MUTED)
    for x,assign,head,sub in [
        (185,None,"Uniform","Common ratio"),
        (259,{0,1},"Adjacent","Four layouts"),
        (332,{0,2},"Opposite","Two layouts"),
        (417,{1,2},"By level","Six choices per level")]:
        if head=="By level":
            d.matrix(x,58,"2333033",9.5,5.8,2.05)
            d.arrow(x-22,76,x-22,40,MUTED,.65)
        else:
            d.plan(x,58,16.5,assign)
        d.text(x,91,head,10.5,"B",INK,"middle")
        d.text(x,103,sub,9.5,"R",MUTED,"middle")
    for x,fill,edge,s in [(141,GRAY,MUTED,"Common"),(200,HIGH,HIGH,"High"),(242,WHITE,MUTED,"Low")]:
        d.disk(x,117,2.8,fill,edge,.7)
        d.text(x+6,120,s,9.5)
    d.text(461,120,"Mixed layouts preserve total stiffness per level",9.5,"R",INK,"end")
    d.group("b. Uniform and mixed stiffness assignments")
    d.line(135,131,288,131,PALE,.7)
    d.line(308,131,461,131,PALE,.7)
    d.arrow(298,125,298,138)
    d.panel(135,149,"c","Stress transfer and bounds on the fatigue index")
    d.text(205,166,"Fixed marginal spectra",10.5,"B",MUTED,"middle")
    for yy,sub,col in [(190,"y",BLUE),(211,"z",ORANGE)]:
        for x,glyph in [(142,"M"),(182,"a"),(200,"M"),(249,"D")]:
            d.text(x,yy,glyph,12,"I",col)
            d.text(x+{"M":10,"D":9,"a":6}[glyph],yy+2.5,sub,9,"I",col)
        d.arrow(161,yy-4,175,yy-4,col)
        d.arrow(222,yy-4,239,yy-4,col)
    d.text(205,230,"One coefficient per channel",10,"R",INK,"middle")
    d.text(205,243,"across all occupied bins",10,"R",INK,"middle")
    d.text(205,263,"Sum at the same point",10.5,"B",INK,"middle")
    d.arrow(276,200,294,200)
    d.text(378,166,"Uniform stiffness envelope",10.5,"B",MUTED,"middle")
    rows=read(root/"figure_sources/mechanical_figure_sources/data/near_threshold_load_grid_results.csv")
    def X(j):return 344+(j-.76)/.08*104
    d.text(312,183,"λ",10,"I",INK,"middle")
    d.line(X(.8),175,X(.8),226,INK,.8,True)
    for load,y,color in [(1.075,192,BLUE),(1.08,214,ORANGE)]:
        r=next(r for r in rows if abs(float(r["LoadMultiplier"])-load)<1e-9)
        d.text(312,y+3,f"{load:.3f}",9.5,"B",color,"middle")
        for prefix,hue,w in [("OneBox",GRAY,1.7),("SixtyFourBox",color,4.0)]:
            a,b=[X(float(r[prefix+key])) for key in ("Lower","Upper")]
            d.line(a,y,b,y,hue,w)
            if prefix=="OneBox":
                for z in (a,b):d.line(z,y-3,z,y+3,hue,1.05)
    d.line(344,227,448,227,MUTED,.75)
    for j in (.76,.8,.84):
        d.line(X(j),227,X(j),230,MUTED,.75)
        d.text(X(j),240,f"{j:.2f}",9,"R",INK,"middle")
    d.text(312,240,"J",10,"I",INK,"middle")
    d.line(299,259,310,259,GRAY,1.7)
    d.text(314,262,"One interval",9.5)
    d.line(375,259,382,259,BLUE,3.8)
    d.line(384,259,391,259,ORANGE,3.8)
    d.text(396,262,"64 intervals",9.5)
    d.group("c. Shared transfers and bounds for uniform stiffness")
    d.line(114,284,349,284,BLUE,.8)
    d.line(232,273,232,284,BLUE,.8)
    for x in (114,349):d.arrow(x,284,x,294,BLUE,.8)
    d.group("Parallel comparisons")
    d.panel(5,307,"d","Index J for all positive multipliers")
    d.text(5,324,"Six full-height layouts and the uniform sweep",10,"B",MUTED)
    d.text(5,340,"Divide the index by λ³ and use λ² as the variable.",10)
    d.text(5,354,"Compare the bounds at each upper curve’s knees.",10)
    d.text(5,371,"Adjacent > opposite > uniform for all three pairs.",10.5,"B",BLUE)
    d.group("d. Full-height comparison")
    d.line(232,298,232,375,PALE,.75)
    d.panel(243,307,"e","Seven-level search")
    d.text(243,324,"279,936 layouts per ratio pair",10,"B",MUTED)
    d.text(243,340,"Refine angular bounds near the threshold of 0.8.",10)
    d.text(243,354,"Check all decisions using 35,072 symmetry classes.",10)
    d.text(243,371,"Varying the pair lowers the first crossing.",10.5,"B",ORANGE)
    d.group("e. Layout enumeration and symmetry check")
    d.line(5,382,222,382,PALE,.7)
    d.line(242,382,461,382,PALE,.7)
    d.arrow(232,378,232,389)
    d.panel(5,399,"f","Sensitivity and screening")
    d.text(157,399,"Vary the span, wall thickness and horizontal loading.",10,"R",MUTED)
    d.text(5,418,"At λ = 1.0754 for the design pair, 4,736 layouts exceed 0.8. All six full-height layouts pass.",10.5,"B")
    d.group("f. Sensitivity and screening")
    d.save()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--fonts",default=Path("C:/Windows/Fonts"),type=Path)
    parser.add_argument("--only",choices=("Figure_1","Graphical_Abstract"))
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    for name,filename in [("R","times.ttf"),("B","timesbd.ttf"),("I","timesi.ttf")]:
        pdfmetrics.registerFont(TTFont(name,str(args.fonts/filename)))
    app=dynamic.Dispatch("PowerPoint.Application")
    for name,w,h,fn,caption in [
        ("Graphical_Abstract",369,159,abstract,
        "The first multiplier at J = 0.8 depends on how the two stiffer column lines vary with height. Rows in each marker array run from level 1 at the bottom to level 7 at the top. The columns represent +X, +Y, −X and −Y. The dashed line marks the test load. The uniform sweep covers all common stiffness ratios from 0.1 to 10."),
        ("Figure_1",466,425,figure,
        "Fatigue screening for the linear elastic lattice tower. (a) Each marked site has two rotational springs. (b) The two stiffer lines may vary by level at fixed total stiffness. The array reads upwards, with columns +X, +Y, −X and −Y. (c) Each channel shares a transfer coefficient across bins at a material point. The bars bound the uniform index before and after subdivision. (d) The knee test orders the full-height and uniform indices under the range-only law. (e) The seven-level search checks threshold decisions against symmetry classes. (f) Sensitivity tests and the screening result for the original 17 m span.")
    ]:
        if args.only and name!=args.only:continue
        drawing=Drawing(app,out/name,w,h,caption)
        try:
            fn(drawing,args.data_root)
        finally:
            drawing.close()




