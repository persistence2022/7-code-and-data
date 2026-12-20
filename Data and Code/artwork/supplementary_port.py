from pathlib import Path
import argparse
import json
import math
from powerpoint_artwork import (
    Drawing, read, rgb, pdfmetrics, TTFont, dynamic,
    INK, MUTED, STEEL, PALE, ORANGE, BLUE, GRAY, WHITE
)

def polyline(d,points,colour,stroke,arrow=False):
    builder=d.shapes.BuildFreeform(1,*points[0])
    for p in points[1:]:
        builder.AddNodes(0,0,*p)
    obj=builder.ConvertToShape()
    d.tag(obj,"Positive relative rotation" if arrow else "Rotational spring")
    obj.Fill.Visible=0
    obj.Line.ForeColor.RGB=rgb(colour)
    obj.Line.Weight=stroke
    if arrow:
        obj.Line.EndArrowheadStyle=2
        obj.Line.EndArrowheadWidth=1
        obj.Line.EndArrowheadLength=1

def formula(d,x,y,expression,color=INK):
    tokens=[]
    for token in expression.split("|"):
        size=9 if token[0] in "_^" else 12
        offset=2.9 if token[0]=="_" else -5.0 if token[0]=="^" else 0
        face="R" if token[0] in "+^" or token[1:] in ("beam","node") else "I"
        s=token[1:]
        w=pdfmetrics.stringWidth(s,face,size)
        tokens.append((s,w,size,offset,face))
    left=x-sum(t[1] for t in tokens)/2
    for s,w,size,offset,face in tokens:
        d.text(left,y+offset,s,size,face,color)
        left+=w

def draw(d,root):
    base=root/"mechanical_study/inputs"
    nodes={int(r["NodeID"]):tuple(float(r[k])/1000 for k in ("X_mm","Y_mm","Z_mm"))
           for r in read(base/"nodes.csv")}
    mem={int(r["ElementID"]):r for r in read(base/"members.csv")}
    parameters=json.loads((base/"model_parameters.json").read_text(encoding="utf-8-sig"))
    ports=[]
    for e,row in mem.items():
        i,j=int(row["NodeI"]),int(row["NodeJ"])
        if int(row["MemberClass"])!=3:continue
        if min(nodes[i][2],nodes[j][2])>=parameters["Hlattice_mm"]/1000-1e-9:continue
        site=max([i,j],key=lambda n:math.hypot(*nodes[n][:2]))
        ports.append((e,i,j,site))
    assert len(ports)==56
    site5=[(n,*port[:3]) for n,port in enumerate(ports,1) if port[3]==5]
    assert site5==[(1,5,9,5),(8,24,12,5)]
    assert nodes[5]==(8.5,0.0,5.85)
    for n,e,i,j in site5:
        a,b=nodes[i],nodes[j]
        length=math.dist(a,b)*1000
        assert abs(length-float(mem[e]["Length_mm"]))<1e-8 and a[2]==b[2]
        ux,uy=[1000*(b[k]-a[k])/length for k in (0,1)]
        vx,vy=-uy,ux
        assert abs(ux*vy-uy*vx-1)<1e-12
        diameter,thickness=(float(mem[e][k]) for k in ("D_mm","T_mm"))
        inertia=math.pi/64*(diameter**4-(diameter-2*thickness)**4)
        D=4*parameters["E"]*inertia/length
        assert (diameter,thickness)==(203,6) and round(D/1e6,2)==2471.93
    for x,c in [(5,"a"),(163,"b"),(320,"c")]:
        d.text(x,14,"("+c+")",12,"B")
    for x in (155,312):d.line(x,4,x,173,PALE,.7)
    d.group("Panel labels")
    def xy(n):
        x,y,_=nodes[n]
        return 75+x*6.1,79-y*6.1
    members=[e for e,i,j,n in ports if nodes[n][2]==5.85]
    assert members==[5,6,11,12,17,18,23,24]
    for e in members:
        a,b=[int(mem[e][key]) for key in ("NodeI","NodeJ")]
        selected=e in (5,24)
        d.line(*xy(a),*xy(b),BLUE if selected else STEEL,2.5 if selected else 1.4,
               label="Element "+str(e))
    for n in range(5,13):
        d.disk(*xy(n),4.1 if n==5 else 3.1 if n<9 else 2.1,
               ORANGE if n==5 else INK if n<9 else WHITE,
               WHITE if n==5 else INK if n<9 else MUTED,.8)
    for n,dx,dy in [(5,10,3.5),(6,0,-6.5),(7,-9,3.5),(8,0,13),
                    (9,8,-4),(10,-9,-10),(11,-10,11),(12,10,11)]:
        x,y=xy(n)
        d.text(x+dx,y+dy,str(n),10.5,"B" if n==5 else "R",ORANGE if n==5 else INK,"middle")
    d.arrow(12,52,26,52,MUTED,.75)
    d.arrow(12,52,12,36,MUTED,.75)
    d.text(28,55,"X",9.5,"I",MUTED)
    d.text(9,33,"Y",9.5,"I",MUTED)
    d.text(75,82.5,"Z = 5.85 m",10.5,"I",MUTED,"middle")
    a,b=xy(7)[0],xy(5)[0]
    for x in (a,b):d.line(x,89,x,160,GRAY,.58)
    d.arrow(57,155,a,155,MUTED,.72)
    d.arrow(93,155,b,155,MUTED,.72)
    d.text(75,158,"17 m",10.5,"R",INK,"middle")
    d.group("a. Level 1 plan at the recorded elevation")
    nx,ny=259,80
    for s,(j,e,a,b) in zip([-1,1],site5):
        h=lambda q:(nx-q,ny+s*q)
        d.line(*h(29),*h(0),INK,1.6)
        d.line(*h(70),*h(36),BLUE,3)
        coil=[]
        for k in range(121):
            r=10-8.6*k/120
            t=math.pi*4.5*k/120
            q=(r*math.cos(t))/math.sqrt(2)
            v=(r*math.sin(t))/math.sqrt(2)
            coil.append((nx-29-q+v,ny+s*(29+q+v)))
        polyline(d,coil,ORANGE,1.1)
        d.disk(*h(29),1.6,ORANGE)
        d.text(167,59 if s<0 else 108,f"Element {e}",10.5,"B",BLUE)
        d.text(233,33 if s<0 else 134,f"j = {j}",10.5,"I",ORANGE)
        d.line(239,36 if s<0 else 125,235,42 if s<0 else 118,ORANGE,.7)
    d.disk(nx,ny,4.3,ORANGE,WHITE,.6)
    d.text(268,83.5,"Node 5",10.5,"B",ORANGE)
    d.text(237.5,162,"D = 203 mm, t = 6 mm",10.5,"R",INK,"middle")

    d.group("b. Two independent ports sharing one node")
    ox,oy=341,86
    def point(r,t):return ox+r*math.cos(t),oy-r*math.sin(t)
    theta=math.radians(34)
    d.line(ox,oy,*point(107,0),MUTED,1.25,True)
    d.line(ox,oy,*point(104,theta),BLUE,2.25)
    d.text(397,20,"Beam end",10.5,"B",BLUE,"middle")
    d.line(397,23,406,39,BLUE,.7)
    d.text(420,99,"Node frame",10.5,"R",MUTED,"middle")
    polyline(d,[point(54,theta*k/40) for k in range(41)],ORANGE,1.1,True)
    formula(d,411,70,"iδ|_j",ORANGE)
    d.disk(ox,oy,5.3,WHITE,INK,1)
    d.disk(ox,oy,1.8,INK)
    d.text(324,80,"+z",10.5,"I",INK)
    formula(d,389,119,"iδ|_j|+ = |iθ|_beam|+ − |iθ|_node")
    formula(d,389,140,"ik|_j|+ = |iχ|_j|+ (4|iEI|_j|+ / |iL|_j|+)")
    formula(d,389,161,"iU|_j|+ = ½ |ik|_j|i δ|_j")
    d.text(414,155.4,"2",9,"R")
    d.group("c. Positive beam rotation relative to the node")
    d.save()

CAPTION=("Rotational spring idealisation at Node 5. (a) The level 1 plan shows node numbers. "
         "The blue crossbars run from Nodes 9 and 12 to Node 5. (b) The column-side ends "
         "of Elements 5 and 24 define ports 1 and 8. D and t denote the outside diameter and wall thickness. The diagram separates the springs "
         "for clarity. Both ends share the nodal translations and have independent relative "
         "rotations. (c) Positive rotation is counterclockwise when viewed from the positive "
         "beam-local z axis, which coincides with global +Z and CTJ +y. The angle is "
         "exaggerated. U is the elastic energy in the spring alone.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--fonts",default=Path("C:/Windows/Fonts"),type=Path)
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    for name,filename in [("R","times.ttf"),("B","timesbd.ttf"),("I","timesi.ttf")]:
        pdfmetrics.registerFont(TTFont(name,str(args.fonts/filename)))
    app=dynamic.Dispatch("PowerPoint.Application")
    drawing=Drawing(app,out/"Figure_S15",466,177,CAPTION)
    try:
        draw(drawing,args.data_root)
    finally:
        drawing.close()



