from copy import copy
from reportlab.graphics.shapes import Group, String, Line, Circle, Rect, Polygon
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from legend_layout import labels, bounds, text, multiply, IDENTITY
from axis_label_spacing import ink_bounds, leaves, union

BLUE, RED, GREEN, PURPLE = '#0072B2', '#D55E00', '#009E73', '#CC79A7'
INK, GREY, PALE = '#20252B', '#8A949E', '#D9DEE3'
ORDERS = ['#00224E','#35456C','#666970','#948E77','#C8B866']
SCALE = 180 / 163
FS, AX, LETTER = 8*SCALE, 9*SCALE, 11*SCALE
W, REF = 1.1*SCALE, .85*SCALE
DASH = {'-':None, '--':[4*SCALE,2*SCALE], ':':[SCALE,1.8*SCALE],
        '-.':[4*SCALE,1.5*SCALE,SCALE,1.5*SCALE]}
def rich(parts, size=FS, colour=INK):
    obj = Group()
    cursor = 0
    for run in ([parts] if isinstance(parts,str) else parts):
        style, word = ('',run) if isinstance(run,str) else run
        sub = '_' in style
        sup = '^' in style
        fs = size * (.79 if sub or sup else 1)
        name = 'TNR-Italic' if 'i' in style else 'TNR-Bold' if 'b' in style else 'TNR'
        y = (-.21 if sub else .4 if sup else 0)*size
        obj.add(String(cursor,y,word,fontName=name,fontSize=fs,fillColor=HexColor(colour)))
        cursor += stringWidth(word,name,fs)
    return obj

def ink(o,m=IDENTITY):
    boxes=[]
    for elem,mat in leaves(o,m):
        if isinstance(elem,String):
            boxes.append(ink_bounds(elem,mat))
        else:
            b=bounds(elem,mat)
            if b:
                r=.5*getattr(elem,'strokeWidth',0) if getattr(elem,'strokeColor',None) else 0.
                boxes.append((b[0]-r,b[1]-r,b[2]+r,b[3]+r))
    return union(boxes)

def symbol(color, line='', marker='', hollow=False):
    obj = Group()
    c = HexColor(color)
    fill = HexColor('#ffffff') if hollow else c
    if line:
        obj.add(Line(-7.7,0,7.7,0,strokeColor=c,
                     strokeWidth=REF if color==INK else W,strokeDashArray=DASH[line]))
    style = dict(strokeColor=c,fillColor=fill,strokeWidth=.6*SCALE)
    r = 1.82*SCALE
    if marker=='o': obj.add(Circle(0,0,r,**style))
    if marker=='s': obj.add(Rect(-r,-r,2*r,2*r,**style))
    if marker=='d': obj.add(Polygon([-r*1.15,0,0,r*1.15,r*1.15,0,0,-r*1.15],**style))
    if marker=='^': obj.add(Polygon([-r,-r,0,1.18*r,r,-r],**style))
    if marker=='x':
        for s in [-1,1]:obj.add(Line(-r,s*r,r,-s*r,strokeWidth=W,strokeColor=c))
    if marker=='bar': obj.add(Rect(-5.25,-2.45,10.5,4.9,fillColor=c,strokeColor=None))
    if marker=='box': obj.add(Rect(-5,-2.75,10,5.5,strokeWidth=1,strokeColor=c,fillColor=None))
    if marker=='cap':
        for s in [-1,1]:obj.add(Line(-2.8,s*3,2.8,s*3,strokeColor=c,strokeWidth=.8*SCALE))
        obj.add(Line(0,-3,0,3,strokeColor=c,strokeWidth=.8*SCALE))
    if marker=='span': obj.add(Line(0,-3.5,0,3.5,strokeColor=c,strokeWidth=1.55*SCALE))
    return obj

def key(items,columns=1,gap=8.5,pitch=13.0):
    pieces=[]
    for label,*spec in items:
        sw=symbol(*spec)
        t=rich(label)
        a=ink(sw);b=ink(t)
        pieces.append((sw,t,a,b))
    n=columns
    sym=[max(a[2]-a[0] for j,(_,_,a,_) in enumerate(pieces) if j%n==i) for i in range(n)]
    col=[sym[i]+3.7+max(b[2]-b[0] for j,(_,_,_,b) in enumerate(pieces)if j%n==i) for i in range(n)]
    g=Group()
    for j,(sw,t,a,b) in enumerate(pieces):
        idx=j%n
        x=sum(col[:idx])+idx*gap
        y=-(j//n)*pitch
        sw.translate(x+.5*sym[idx],y+.303*FS)
        t.translate(x+sym[idx]+3.7-b[0],y)
        g.add(sw);g.add(t)
    return g

def vm(c,idx):return [('i',c),('i_',idx)]
def anchored(o,x,y,anchor='cc'):
    a,b,c,d=ink(o)
    return shifted(o,x-{'w':a,'c':(a+c)/2,'e':c}[anchor[1]],y-{'n':d,'c':(b+d)/2,'s':b}[anchor[0]])

def shifted(o,x,y):
    out=Group(o);out.translate(x,y);return out

def release(mark=True,line=True):
    rows=[]
    for lab,c,s,m in zip(['Legacy','Plate all','Plate leg','Rigid'],[BLUE,RED,GREEN,PURPLE],
                         ['-','--','-.',':'],['o','s','^','d']):
        rows.append((lab,c,s if line else '',m if mark else ''))
    return key(rows,2,gap=9)

def diagnostic(include_mesh=True,connect=True):
    a=[('B0',BLUE,'','bar'),('B1',RED,'','bar')]
    if include_mesh:a += [('A24',INK,'','o'),('A20',INK,'','s')]
    a += [('+',INK,'-' if connect else '','o'),('−',INK,'--' if connect else '','o',True)]
    return key(a[::2]+a[1::2],len(a)//2,gap=8,pitch=12.4)

def apply(d,fig):
    root=d.contents[0]
    layers=d.contents[1:]
    d.contents=[root]
    panels=dict(labels(root))
    rows=list(root.contents)
    row_of={k:n for n,row in enumerate(rows) for k,_ in labels(row,root.transform)}
    rects={k:(px+35,py-106,193,98) for k,(px,py) in panels.items()}
    if fig=='6':rects['e']=(115,panels['e'][1]-121,365,111)
    if fig=='9':rects['c']=(97,panels['c'][1]-64,394,51)
    additions=[[] for _ in rows]
    def place(k,o,loc='nw',pad=5.4,dx=0,dy=0):
        x,y,w,h=rects[k]
        if isinstance(loc,tuple):
            g=anchored(o,x+w*loc[0],y+h*loc[1])
        elif loc=='above':
            g=anchored(o,x+w/2,panels[k][1]+4.6)
        else:
            xx={'w':x+pad,'c':x+w/2,'e':x+w-pad}[loc[1]]
            yy={'s':y+pad,'c':y+h/2,'n':y+h-pad}[loc[0]]
            g=anchored(o,xx,yy,loc)
        g=shifted(g,dx,dy)
        additions[row_of[k]].append((k,g,loc))
    def retain(k,idx):
        additions[row_of[k]].append((k,layers[idx-1],'positioned'))
    def rowobjects(k):
        row=rows[row_of[k]]
        mat=multiply(root.transform,row.transform)
        x,y,w,h=rects[k]
        for obj in list(row.contents):
            if not text(obj):continue
            b=ink(obj,mat)
            if not b:continue
            cx=(b[0]+b[2])/2
            if x-50<=cx<=x+w+10:
                yield obj,b,mat,row
    def substitute(k,old,new,vertical=False,dx=0,dy=0):
        for obj,b,m,row in rowobjects(k):
            if text(obj)!=old:continue
            if new is None:row.contents.remove(obj);return
            if vertical:
                wrapper=Group(new);wrapper.rotate(90);new=wrapper
            g=anchored(new,(b[0]+b[2])/2+dx-m[4],(b[1]+b[3])/2+dy-m[5])
            row.contents[row.contents.index(obj)]=g
            return
        raise ValueError((fig,k,old))
    def sizekey(k,src,where):
        place(k,layers[src-1],where)
    if fig=='2':
        for k,idx,ch in [('a',2,'y'),('b',3,'z')]:

            sw=layers[idx-1];a,b,c,e=ink(sw)
            obj=Group(anchored(sw,0,0,'cw'),anchored(rich(vm('M',ch),AX),-10,0,'ce'))
            place(k,obj,'above')
        place('c',key([('Diagonals',BLUE,'','o'),('Crossbars',RED,'','s')]),'se')
        place('d',release(False),'se')
    elif fig=='3':
        place('a',key([(vm('M','y'),BLUE,'-'),(vm('M','z'),RED,'--')],2,gap=13),'nc',pad=8)
        sizekey('c',2,'nw')
        sizekey('d',3,'se')
        retain('d',4)
    elif fig=='4':
        items=[]
        for var,style in [([('i','E'),('i_','a')],'-'),([('i','E'),('_','SN')],'--')]:
            for idx,col in [('y',BLUE),('z',RED)]:
                items.append((var+[' (']+vm('M',idx)+[')'],col,style))
        place('a',key(items,2,gap=10),'sw')
        substitute('b','Mean-correction elasticity',rich(['Mean contribution ',('i','E'),('_','mean')],AX),True)
        place('b',key([(vm('M','y'),BLUE,'-'),(vm('M','z'),RED,'--')]),'nw')
        sizekey('c',2,'nw')
        sizekey('d',3,'nw')
    elif fig=='5':
        place('a',release(False),'nw')
        substitute('a','Nominal threshold',rich([('i','τ'),' = 0.8']),dy=.3)
        for tag,val in [('0.04','4'),('0.08','8'),('0.12','12')]:
            for obj,b,m,row in rowobjects('b'):
                if text(obj)==tag and b[2]<300:
                    st=next(s for s,_ in leaves(obj) if isinstance(s,String))
                    st.text=val
        substitute('b','Conditional ε limit',rich(['Pass limit for ',('i','ε'),' (%)'],AX),True,dx=6.5)
        place('c',key([('Signed',BLUE,'-','o'),('Positive',RED,'--','s'),('Relabelled',PURPLE,':','d')],3,gap=7),'above')
        place('d',release(),'se')
    elif fig=='6':
        place('a',key([('Single CTJ',BLUE,'-','o'),('All 56 CTJs',RED,'--','s')]),'ne')
        for k in ['a','c']:
            substitute(k,'Range-only index, loadmultiplier 1',rich(['Range-only target ',('i','J')],AX),True,dx=5)
        for idx,power,vertical in [('y','−10',False),('z','−9',True)]:
            lab=rich(vm('a',idx)+[' (10',('^',power),' MPa/(N mm))'],AX)
            substitute('b','M'+idx+' coefficient (scaled)',lab,vertical,dx=-.8 if vertical else 0,dy=-.35 if not vertical else 0)
        place('b',key([('1 box',GREY,'','box'),('16 boxes',BLUE,'','box'),('Path',RED,'--','o',True)],3,gap=8),'sc',pad=13)
        place('c',key([('Lower bound',BLUE,'-','o'),('Upper bound',RED,'-','s'),('Attained',INK,'--')],3,gap=10),'above')

        for obj,mat in leaves(rows[1],root.transform):
            if isinstance(obj,Rect) and obj.strokeColor==HexColor(RED) and obj.fillColor==HexColor('#ffffff') and obj.x>300:
                delta=1.01
                obj.x-=delta;obj.y-=delta;obj.width+=2*delta;obj.height+=2*delta
                obj.fillColor=None
        sizekey('d',4,'sw')
        retain('e',5)
        place('e',key([('1 box',PALE,'','bar'),('64 boxes, range only',BLUE,'-'),('64 boxes, mean sensitive',RED,'-'),('Attained extrema',INK,'','o',True)],4,gap=11),'above')
    elif fig=='7':
        substitute('a','First-order predicted index',rich('First-order prediction',AX),True)
        substitute('b','Scenario, grouped by generated family',rich('Scenario by operator family',AX))
        place('a',key([('Correct',BLUE,'','o'),('False pass',RED,'','d'),('Equality',INK,'--')]),'nw')
        place('b',key([('Family '+str(j+8),c,'','span') for j,c in enumerate([BLUE,RED,GREEN,PURPLE])],4,gap=9),'nc',pad=5)
        for k in ['c','d']:
            entries=[]
            for n,col in enumerate(ORDERS):
                marker='bar' if k=='c' else ['o','s','^','d','x'][n]
                entries.append(([('i','k'),' = '+str(n)],col,'',marker))
            place(k,key(entries,5,gap=7),'above')
    elif fig=='8':
        for k,n in [('a','144'),('b','72')]:
            substitute(k,'Online time per fullcohort (s)',rich(['Batch time (s)'],AX),True,dx=5)
            place(k,rich(n+' scenarios'),'nw',pad=6)
        substitute('c','Method, second cohort',rich('Method (72 scenarios)',AX))
        place('c',key([('Fatigue',BLUE,'','bar'),('Linear',RED,'','bar'),('Bounds',GREEN,'','bar'),('Other',GREY,'','bar')],4,gap=6),'above')
        place('d',key([('Equal cost',INK,'--')]),'ne',pad=6)
    elif fig=='9':
        for k in 'ab':sizekey(k,1 if k=='a' else 2,'nw')
        place('c',key([('P   Pass',BLUE,'','bar'),('?   Unresolved',PALE,'','bar'),('F   Fail',RED,'','bar')],3,gap=14),'above')
    elif fig=='S1':
        for k,side,var,idx in zip('abcdef',['sw','nw','ne','ne','ne','nw'],'FFFMMM','xyzxyz'):
            place(k,diagnostic(),side)
            place(k,rich(vm(var,idx),AX),'ne' if k=='a' else ('se' if side=='nw' else 'sw'))
    elif fig=='S2':
        place('a',diagnostic(),(.30,.51))
        place('b',key([('B0',BLUE,'','bar'),('B1',RED,'','bar'),('A24',INK,'','o'),('A20',INK,'','s'),('+',INK,'-','o'),('−',INK,'--','o',True)],6,gap=7),'above')
        substitute('c','Ratio to value at L = 200mm',rich('Ratio to 200 mm value',AX),True,dx=5)
        sizekey('c',2,'nw')
        place('d',key([('A24',INK,'','o'),('A20',INK,'','s'),('+',INK,'','o'),('−',INK,'','o',True)],2,gap=7),'sw')
    elif fig=='S3':
        substitute('d','A20MATCH',rich('A20'))
        place('a',diagnostic(True,False),'nw')
        place('b',diagnostic(False),'nw')
        sizekey('c',2,'ne')
        place('d',key([('Clamped',PURPLE,'','bar'),('Schur',GREEN,'','bar')],2,gap=11),'above')
    elif fig=='S4':
        place('a',key([([('i','M'),('_','1')],BLUE,'-'),([('i','M'),('_','2'),', 0°'],RED,'--'),
                       ([('i','M'),('_','2'),', 180°'],RED,'-.')],3,gap=11),'above')
        for k,j in [('b',2),('c',3),('d',4)]:sizekey(k,j,'ne')
        retain('d',5)
    elif fig=='S5':
        substitute('a','Index /inherited-parameter index',rich('Index / 345 MPa index',AX),True,dx=5)
        place('a',release(),'sw')
        place('b',release(),'se')
        place('d',release(),(.37,.50))
    elif fig=='S6':
        retain('a',1)
        sizekey('b',2,'se')
        sizekey('c',3,'ne')
        retain('d',4)
    elif fig=='S7':
        for k,j,loc in [('a',1,'ne'),('b',2,'nc'),('c',3,'nc'),('d',4,'ne'),('e',5,'nw')]:
            sizekey(k,j,loc)
        retain('f',6)
        place('b',rich('+100 μrad'),'ne',pad=7)
        place('c',rich('−100 μrad'),'ne',pad=7)
        substitute('e','B1 / B0 absolute ratio',rich('|Defect| (B1 / B0)',AX),True)
        substitute('f','B1 / B0 absolute ratio',rich('|Projection| (B1 / B0)',AX),True)

    else:
        raise ValueError(fig)


    result=[]
    prev_top=4.8
    for j in reversed(range(len(rows))):

        row=rows[j];matrix=multiply(root.transform,row.transform)
        blocks=[ink(o) for k,o,loc in additions[j] if loc!='above']

        if (fig,j) in [('5',0),('S5',1)]:
            edge=rects['b' if fig=='5' else 'c']
            for item in row.contents:
                if isinstance(item,String):
                    bb=ink(item,matrix)
                    if edge[0] < bb[0] < edge[0]+edge[2] and edge[1] < bb[1] < edge[1]+edge[3]+3:
                        blocks.append(bb)
        if fig=='7' and j==0:
            row.contents.sort(key=lambda obj: 0 if isinstance(obj,Line) and obj.strokeColor==HexColor(PALE) else 1)
        for obj in list(row.contents):
            if isinstance(obj,String) and obj.text in ('(a)','(b)','(c)','(d)','(e)','(f)'):
                obj.y+=2.4
            if not isinstance(obj,Line) or obj.strokeColor!=HexColor(PALE):continue
            a,b,c,e=bounds(obj,matrix)
            horizontal=abs(e-b)<.01
            if not horizontal and abs(c-a)>.01:continue
            spans=[(a,c)] if horizontal else [(b,e)]
            for l,s,r,n in blocks:
                if horizontal:
                    if not s-1.3<b<n+1.3:continue
                    lo,hi=l-2.3,r+2.3
                else:
                    if not l-1.3<a<r+1.3:continue
                    lo,hi=s-2.3,n+2.3
                spans=[w for p,q in spans for w in [(p,min(lo,q)),(max(p,hi),q)] if w[1]-w[0]>.5]
            if spans==([(a,c)] if horizontal else [(b,e)]):continue
            place_at=row.contents.index(obj)
            row.contents.remove(obj)
            for p,q in reversed(spans):
                piece=copy(obj)
                if horizontal:piece.x1=p-matrix[4];piece.x2=q-matrix[4]
                else:piece.y1=p-matrix[5];piece.y2=q-matrix[5]
                row.contents.insert(place_at,piece)
        layer=Group(row);layer.transform=root.transform
        g=Group(layer)
        items=additions[j]
        for k,o,loc in items:g.add(o)
        box=ink(g)
        offset=prev_top-box[1]
        group=shifted(g,0,offset)
        result.append((j,group))
        prev_top=box[3]+offset+8.2
    d.contents=[g for j,g in sorted(result)]
    d.height=prev_top-8.2+4.8
    records=[]
    for j,g in enumerate(d.contents):
        mat=g.transform
        for k,o,loc in additions[j]:
            r=ink(o,mat)
            x,y,w,h=rects[k];y+=mat[5]
            records.append(dict(action='vector_key',panel=k,label=text(o),position=loc,
                                extent=list(r),frame=[x,y,x+w,y+h]))
        for k,(x,y) in labels(g):
            records.append(dict(action='panel',panel=k,letter=[x,y],canvas=[d.width,d.height]))
    return records
