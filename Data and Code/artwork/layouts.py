from powerpoint_artwork import *
GREEN="00836A"
class Native(Drawing):
    def rect(self,x,y,w,h,color,kind=1):
        obj=self.shapes.AddShape(kind,x,y,w,h)
        self.tag(obj,"Positioned data mark")
        obj.Fill.Solid()
        obj.Fill.ForeColor.RGB=rgb(color)
        obj.Line.Visible=0

    def polygon(self,pts,color):
        xs,ys=zip(*pts)
        self.rect(min(xs),min(ys),max(xs)-min(xs),max(ys)-min(ys),color,7 if len(pts)==3 else 1)
PAIRS=("Design","A24","A20MATCH")
LABELS=("Design","A24","A20")
CODE=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
def marker(d,i,x,y):
    if i==0:
        d.disk(x,y,2.6,BLUE,BLUE,.5)
    elif i==1:
        d.polygon([(x-2.5,y-2.5),(x+2.5,y-2.5),(x+2.5,y+2.5),(x-2.5,y+2.5)],ORANGE)
    else:
        d.polygon([(x,y-3.3),(x-3.2,y+2.5),(x+3.2,y+2.5)],GREEN)

def crossings(d,root,levels):
    data=read(root/"spatial_study/results/critical_load_effects.csv")
    grid=read(root/"extension/results/grid_summary.csv")
    fields=("Adjacent","Opposite")
    vals={}
    for pair in PAIRS:
        row=levels[pair]
        vals[pair]=[(row["critical_lower"]+row["critical_upper"])/2]
        for name in fields:
            entry=next(r for r in data if r["Scale"]==pair and r["Class"]==name)
            vals[pair].append((float(entry["MixedLower"])+float(entry["MixedUpper"]))/2)
        vals[pair].append((float(entry["UniformLower"])+float(entry["UniformUpper"]))/2)
        assert vals[pair]==sorted(vals[pair])
        control=next(r for r in grid if r["Scenario"]=="Reference" and r["Scale"]==pair)
        checks=("SwitchFirst","AdjacentFirst","OppositeFirst","Uniform3First")
        for crit,field in zip(vals[pair],checks):
            assert crit<=float(control[field])+1e-9
        assert row["total"]==6**7
    d.text(4,13,"(a)",12,"B")
    for i,x in enumerate([74,161,242]):
        marker(d,i,x,10)
        d.text(x+8,13,LABELS[i],10,"R")
    X=lambda p:79+(p-7.52)*1810
    x0,x1=X(7.52),X(7.64)
    for p in [7.52,7.55,7.58,7.61,7.64]:
        d.line(X(p),23,X(p),126,PALE,.52)
        d.line(X(p),126,X(p),129,INK,.65)
        d.text(X(p),139,f"{p:.2f}",9,"R",INK,"middle")
    for j,label in enumerate(("By level","Adjacent","Opposite","Uniform")):
        yy=34+26.3*j
        d.text(68,yy+3.2,label,10,"R",INK,"end")
        d.line(x0,yy,x1,yy,PALE,.55)
        for i,pair in enumerate(PAIRS):
            marker(d,i,X(100*(vals[pair][j]-1)),yy+6.3*(i-1))
    d.line(x0,126,x1,126,INK,.65)
    d.line(x0,23,x0,126,INK,.65)
    d.text((x0+x1)/2,153,"Critical load increase (%)",10.5,"R",INK,"middle")

def counts(d,row):
    assert row["load"]==1.0754
    counts=row["level_counts"]
    totals=[6*math.comb(6,k)*5**k for k in range(7)]
    assert sum(counts)==row["exceed"] and sum(totals)==row["total"]
    d.text(4,177,"(b)",12,"B")
    d.rect(27,170,8,7,BLUE)
    d.text(40,177,"J > 0.8 at λ = 1.0754",10,"R",INK)
    d.text(303,177,f'{sum(counts):,} of {sum(totals):,} layouts',10,"B",ORANGE,"end")
    x0=33
    x1=304
    y0=264
    for n in [0,1000,2000]:
        y=y0-n*.0315
        d.line(x0,y,x1,y,PALE if n else INK,.6)
        d.text(x0-6,y+3,f"{n:,}",9,"R",MUTED,"end")
    for k,(n,total) in enumerate(zip(counts,totals)):
        x=x0+(k+.5)*(x1-x0)/7
        y=y0-n*.0315
        if n>0:
            d.rect(x-9,y,18,y0-y-.25,BLUE)
        label=f"{n:,}"
        pad=pdfmetrics.stringWidth(label,"B",9.1)/2+1.4
        d.polygon([(x-pad,y-12),(x+pad,y-12),(x+pad,y-2.75),(x-pad,y-2.75)],WHITE)
        d.text(x,y-4.2,label,9,"B",INK,"middle")
        d.text(x,277,str(k),10,"B",INK,"middle")
        d.text(x,291,f"{total:,}",9,"R",MUTED,"middle")
    d.text(x0-6,277,"k",10,"I",INK,"end")
    d.text(x0-6,291,"N",10,"I",MUTED,"end")
    d.text((x0+x1)/2,308,"Changes of stiff pair between consecutive levels",10,"R",INK,"middle")

def layout(d,root,row):
    nodes={int(r["NodeID"]):tuple(float(r[k]) for k in ("X_mm","Y_mm","Z_mm"))
           for r in read(root/"mechanical_study/inputs/nodes.csv")}
    members=read(root/"mechanical_study/inputs/members.csv")
    code=row["witness"]
    assert len(code)==7 and row["member"]==147 and row["end"]==2
    assert code=="2333033"
    assert sum(a!=b for a,b in zip(code[1:],code))==3
    d.text(325,13,"(c)",12,"B")
    d.disk(358,10,2.5,HIGH,HIGH,.7)
    d.text(364,13,"Stiff",9)
    d.disk(405,10,2.5,WHITE,MUTED,.7)
    d.text(411,13,"Flexible",9)
    d.text(333,31,"Level",9.5,"R",MUTED,"middle")
    d.text(374,31,"Tower",9.5,"R",MUTED,"middle")
    d.text(434,31,"Plan",9.5,"R",MUTED,"middle")
    d.arrow(426,54,440,54,MUTED,.8)
    d.arrow(426,54,426,41,MUTED,.8)
    d.text(443,57,"X",9.5,"I",MUTED)
    d.text(416,46,"Y",9.5,"I",MUTED)
    fac=.00248
    center=373
    bottom=263
    ca,sa=math.cos(.408),math.sin(.408)
    def projected(node):
        x,y,z=nodes[node]
        return center+fac*(ca*x-sa*y),bottom-fac*(z+.20*(sa*x+ca*y))
    def depth(node):
        x,y,_=nodes[node]
        return sa*x+ca*y
    for level,ch in enumerate(code):
        y=bottom-fac*(5850+11700*level)
        d.text(333,y+3,str(level+1),9.5,"R",INK,"middle")
        d.line(342,y,349,y,PALE,.7)
        d.line(397,y,416,y,PALE,.7)
        d.plan(434,y,9.5,set(CODE[int(ch)]))
    sites=set()
    for r in sorted(members,key=lambda r:-depth(int(r["NodeI"]))-depth(int(r["NodeJ"]))):
        i,j=int(r["NodeI"]),int(r["NodeJ"])
        kind=int(r["MemberClass"])
        far=depth(i)+depth(j)>0
        if kind==3 and max(nodes[i][2],nodes[j][2])<81900:
            sites.add(max((i,j),key=lambda n:math.hypot(*nodes[n][:2])))
        d.line(*projected(i),*projected(j),GRAY if far else INK,
               {1:1.1,2:.52,3:.7}[kind])
    assert len(sites)==28
    for n in range(85,89):
        d.line(*projected(n),*projected(89),STEEL,.65)
    for n in range(1,5):
        x,y=projected(n)
        d.line(x-3.6,y,x+3.6,y,INK,.9)
        for dx in [-2,0,2]:
            d.line(x+dx+1,y,x+dx-1,y+2.6,INK,.5)
    for n in sorted(sites):
        x,y,z=nodes[n]
        p=(x,y,-x,-y)
        line=p.index(max(p))
        level=round((z-5850)/11700)
        hi=line in CODE[int(code[level])]
        d.disk(*projected(n),2.05,HIGH if hi else WHITE, HIGH if hi else MUTED, .75)
    highlight=next(r for r in members if int(r["ElementID"])==row["member"])
    i,j=int(highlight["NodeI"]),int(highlight["NodeJ"])
    d.line(*projected(i),*projected(j),WHITE,3)
    d.line(*projected(i),*projected(j),ORANGE,2.1)
    d.disk(*projected(j),2.4,ORANGE,WHITE,.4)
    d.line(333,284,345,284,ORANGE,2.1)
    d.disk(345,284,2.35,ORANGE)
    d.text(352,287,"Member 147, end 2",10,"B",ORANGE)
    d.text(390,306,f'J = {row["attained"]:.6f} at λ = {row["load"]:.4f}',10,"R",INK,"middle")


def partitions(d,root):
    f=json.loads((root/"spatial_study/results/port_groups.json").read_text(encoding="utf-8-sig"))
    d.text(9,16,"(a)",12,"B")
    def mark(x,y,g):
        if g==1:d.disk(x,y,2.35,BLUE)
        else:d.rect(x-2.1,y-2.1,4.2,4.2,ORANGE)
    for g in [1,2]:
        xx=40+(g-1)*55
        mark(xx,13,g)
        d.text(xx+7,16,"Zone "+str(g),9)
    d.group("a. Zone key")
    for j,field in enumerate(("height_group","east_west_group")):
        x0=26+71*j
        sites={}
        for (x,y,z),g in zip(f["xyz_mm"],f[field]):
            k=round((z-5850)/11700)
            arr=[x,y,-x,-y]
            i=arr.index(max(arr))
            sites.setdefault((k,i),[]).append(g)
        assert len(sites)==28 and all(len(a)==2 and a[0]==a[1] for a in sites.values())
        assert f[field].count(1)==[32,28][j]
        for i,txt in enumerate(("+X","+Y","−X","−Y")):
            xx=x0+15*i
            d.text(xx,32,txt,8,"R",MUTED,"middle")
            d.line(xx,40,xx,124,PALE,.5)
        for k in range(7):
            yy=124-14*k
            d.line(x0,yy,x0+45,yy,PALE,.5)
            if j==0:d.text(12,yy+3,str(k+1),9,"R",MUTED,"middle")
            for i in range(4):
                mark(x0+15*i,yy,sites[(k,i)][0])
        d.text(x0+22,141,["Height","East–west"][j],9,"R",INK,"middle")
        d.text(x0+22,153,["32 / 24","28 / 28"][j],9,"R",MUTED,"middle")
        d.group(field.replace("_"," "))
    d.save()

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--data-root",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--fonts",default=Path("C:/Windows/Fonts"),type=Path)
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    for name,filename in [("R","times.ttf"),("B","timesbd.ttf"),("I","timesi.ttf")]:
        pdfmetrics.registerFont(TTFont(name,str(args.fonts/filename)))
    app=dynamic.Dispatch("PowerPoint.Application")
    levels=json.loads((args.data_root/"level_search/results/summary.json").read_text(encoding="utf-8-sig"))
    rows={r["pair"]:r for r in levels}
    d=Native(app,out/"Figure_3",465,315,"Stiffness assignments over all seven levels")
    try:
        crossings(d,args.data_root,rows)
        d.group("a. Continuous-angle load multipliers")
        counts(d,rows["Design"])
        d.group("b. Layout counts")
        layout(d,args.data_root,rows["Design"])
        d.group("c. Tower members and level-wise plan")
        d.save()
    finally:d.close()
    d=Native(app,out/"Figure_6a",158,159,"Assignment of the 56 rotational springs to two zones")
    try:partitions(d,args.data_root)
    finally:d.close()
