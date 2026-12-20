from pathlib import Path
import os, csv, sys, json, math
from itertools import combinations
for name in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
base=Path(sys.argv[1])
folder=Path(sys.argv[2])
source=base/"mechanical_study"/"inputs"
def readrows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
nodes=np.loadtxt(source/"nodes.csv",skiprows=1,delimiter=",")[:,1:]
members=readrows(source/"members.csv")
spectra=readrows(source/"spectra_bins.csv")
archive=readrows(base/"spatial_study"/"results"/"layouts.csv")
assert len(members)==228 and nodes.shape==(89,3) and len(spectra)==4007
pairs=list(combinations(range(4),2))
def bins(channel):
    raw=np.array([(float(r["Range_Nmm"]),float(r["Count"])) for r in spectra if r["Channel"]==channel])
    x,g=np.unique(raw[:,0],return_inverse=True)
    n=np.bincount(g,weights=raw[:,1])
    return raw,x,np.r_[0,np.cumsum(n*x**5)],np.r_[np.cumsum((n*x**3)[::-1])[::-1],0]
by,bz=bins("My"),bins("Mz")
def damage(v,group,knee,A1,A2):
    raw,x,l,h=group
    split=np.searchsorted(x,knee/np.maximum(v,1e-50))
    return l[split]*v**5/A2+h[split]*v**3/A1

def dof_map(i):
    g=np.zeros((6,486))
    if 4<=i<84:
        g[:,6*(i-4):6*(i-3)]=np.eye(6)
    elif i>=84:
        g[:,-6:]=np.eye(6)
        x,y,z=nodes[i]-nodes[88]
        g[:3,-3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    return g
maps=[dof_map(i) for i in range(89)]
def assemble():
    K=np.zeros((542,542))
    port,rows=[],[]
    for row in members:
        i,j=int(row["NodeI"])-1,int(row["NodeJ"])-1
        D,t=float(row["D_mm"]),float(row["T_mm"])
        area=np.pi/4*(D**2-(D-2*t)**2)
        I=np.pi/64*(D**4-(D-2*t)**4)
        v=nodes[j]-nodes[i]
        L=np.linalg.norm(v)
        ex=v/L
        ey=np.cross([0.,0.,1.] if abs(ex[2])<.95 else [1.,0.,0.],ex)
        ey/=np.linalg.norm(ey)
        rot=np.vstack((ex,ey,np.cross(ex,ey)))
        T=np.zeros((12,542))
        T[:,:486]=np.kron(np.eye(4),rot)@np.vstack((maps[i],maps[j]))
        k=np.zeros((12,12))
        for axis,stiff in [(0,206000*area/L),(3,79000*2*I/L)]:
            ind=[axis,axis+6]
            k[np.ix_(ind,ind)]=stiff*np.array([[1.,-1.],[-1.,1.]])
        for disp,ang,sg in [(1,5,1),(2,4,-1)]:
            Q=np.zeros((2,12))
            Q[:,disp]=sg/L
            Q[:,disp+6]=-sg/L
            Q[0,ang]=Q[1,ang+6]=1.
            k+=(206000*I/L)*Q.T@np.array([[4.,2.],[2.,4.]])@Q
        if int(row["MemberClass"])==3 and min(nodes[i,2],nodes[j,2])<81899:
            e=int(np.linalg.norm(nodes[j,:2])>np.linalg.norm(nodes[i,:2]))
            a,b,z=nodes[[i,j][e]]
            T[5+6*e,486+len(port)]=1.
            port.append((np.argmax([a,b,-a,-b]),round((z+5850)/11700),4*206000*I/L))
        ids=np.flatnonzero(np.any(T,axis=0))
        B=T[:,ids]
        K[np.ix_(ids,ids)]+=B.T@k@B
        for end in range(2):
            rows.append((ids,(2*end-1)*(k@B)[[0+end*6,4+end*6,5+end*6]]/np.array([area,2*I/D,2*I/D])[:,None],
                         int(row["MemberClass"])==1,1.265*max(1.,(t/25)**.25)))
    assert len(port)==56
    return K,port,rows

def prepare():
    K,ports,rows=assemble()
    m=K[:486,:486]
    scale=np.sqrt(np.array([c[2] for c in ports]))
    assert np.max(abs(K[486:,486:]-np.diag(scale**2)))<1e-5
    p=K[:486,486:]/scale
    d=1/np.sqrt(np.diag(m))
    lo=np.linalg.cholesky(m*d[:,None]*d[None,:])
    f=np.eye(486)[:,483:486]
    sol=d[:,None]*np.linalg.solve(lo.T,np.linalg.solve(lo,d[:,None]*np.column_stack((f,p))))
    z=sol[:,3:]
    c=p.T@z
    g=z.T@f
    vec=np.vstack((sol,np.column_stack((np.zeros((56,3)),-np.diag(1./scale)))))
    harmonic=np.stack([r[3]*r[1]@vec[r[0]] for r in rows])
    classes=np.array([r[2] for r in rows])
    A1=10.**np.where(classes,11.855,11.261)
    A2=10.**np.where(classes,15.091,14.101)
    return ports,c,g,harmonic[:,:,:3],harmonic[:,:,3:],np.sqrt(A2/A1),A1,A2

def score(y2,z2,i,lam):
    return damage(lam*np.sqrt(y2),by,knee[i],A1[i],A2[i])+damage(lam*np.sqrt(z2),bz,knee[i],A1[i],A2[i])

def discard(lo,hi,lam):
    u=1/(1+lo); l=1/(1+hi)
    w=(l+u)/2
    cen=np.linalg.solve(np.eye(56)-w*C,w*g)
    norm=np.linalg.norm(u*np.abs(C),np.inf)
    assert norm<1.
    spread=np.linalg.solve(np.eye(56)-u*np.abs(C),.5*(u-l)*abs(g+C@cen))
    assert np.all(spread>=0)
    v=abs(base_h+H@cen)+abs(H)@spread
    cap=(v[:,0]+np.hypot(v[:,1],v[:,2]))*(1+1e-10)+1e-21
    val=score(cap[:,0]**2+cap[:,1]**2,cap[:,2]**2,slice(None),lam)
    keep=val>.79999
    print('weight norm',norm,'retained ends',keep.sum(),'largest discard',val[~keep].max(),flush=True)
    return np.flatnonzero(keep),float(norm),float(np.max(val[~keep]))

def groups():
    allids=np.arange(6**7)
    digits=(allids[:,None]//(6**np.arange(6,-1,-1)))%6
    canon=allids.copy()
    for flip in (-1,1):
        for rotate in range(4):
            new=[pairs.index(tuple(sorted((flip*np.array(pair)+rotate)%4))) for pair in pairs]
            state=np.array(new)[digits]@(6**np.arange(6,-1,-1))
            canon=np.minimum(canon,state)
    reps,inv,count=np.unique(canon,return_inverse=True,return_counts=True)
    assert np.array_equal(canon[canon],canon)
    print('orbits',len(reps),'size distribution',np.bincount(count),flush=True)
    return digits[reps],inv,count

def recover(word,lo,hi,ends):
    level=np.array([h-1 for l,h,s in ports])
    line=np.array([l for l,h,s in ports])
    map_line=np.array([np.isin(np.arange(4),p) for p in pairs])
    flags=map_line[word[:,level],line[None,:]]
    assert (flags.sum(axis=1)==28).all()
    frac=1/(1+np.where(flags,hi,lo))
    v=np.linalg.solve(np.eye(56)[None]-frac[:,:,None]*C,frac[:,:,None]*g)
    return base_h[ends]+(H[ends].reshape(-1,56)@v).reshape(-1,len(ends),3,3)

def classify(q,ends,lam,cut=.8):
    ans=np.zeros(len(q),dtype=bool)
    n=23
    width=2*np.pi/n
    h=q.reshape(-1,3,3)
    amp=np.hypot(h[:,1],h[:,2])
    curve=.25*amp*(abs(h[:,0])+2*amp)
    hh=np.repeat(np.arange(len(h)),n)
    starts=np.tile(np.arange(n)*width,len(h))
    def sq(t):
        vals=h[hh,0]+np.sin(t)[:,None]*h[hh,1]-np.cos(t)[:,None]*h[hh,2]
        return vals[:,0]**2+vals[:,1]**2,vals[:,2]**2
    min_gap=1.
    for depth in range(29):
        i=hh//len(ends)
        j=ends[hh%len(ends)]
        y,z=sq(starts)
        yy,zz=sq(starts+width)
        low=score(y,z,j,lam)
        witness=low>cut+1e-11
        if witness.any():
            ans[i[witness]]=True
            min_gap=min(min_gap,float(np.min(low[witness])-cut))
        err=(width**2)*curve[hh]
        yhi=np.maximum(y,yy)+err[:,0]+err[:,1]
        zhi=np.maximum(z,zz)+err[:,2]
        cap=score(yhi,zhi,j,lam)
        good=cap<cut-1e-11
        if good.any():
            min_gap=min(min_gap,float(cut-np.max(cap[good])))
        unresolved=(~good)&(~ans[i])
        if not unresolved.any():
            return ans,min_gap,depth
        hh=np.tile(hh[unresolved],2)
        width*=.5
        starts=np.r_[starts[unresolved],starts[unresolved]+width]
    raise RuntimeError("Unresolved orbit")

ports,C,g,base_h,H,knee,A1,A2=prepare()
representatives,mapping,orbit_size=groups()
cases=json.loads((folder/'summary.json').read_text(encoding='utf-8-sig'))
result=[]
for row in cases:
    ratio=next(x for x in archive if x['Scale']==row['pair'])
    lo,hi=float(ratio['LowRatio']),float(ratio['HighRatio'])
    shape=representatives
    ends,norm,excluded=discard(lo,hi,row['load'])
    decisions=[]
    sep=1.
    low_sep=1.
    cap_sep=1.
    assert excluded<.79999 and row["critical_lower"]<row["critical_upper"]<row["load"] and row["upper"]>.8
    last=0
    for first in range(0,len(shape),384):
        word=shape[first:first+384]
        q=recover(word,lo,hi,ends)
        v,gap,depth=classify(q,ends,row['load'])
        decisions.append(v)
        lw,g1,d1=classify(q,ends,row["critical_lower"])
        cap,g2,d2=classify(q,ends,row["load"],row["upper"])
        assert not lw.any() and not cap.any()
        low_sep=min(low_sep,g1);cap_sep=min(cap_sep,g2)
        last=max(last,d1,d2)
        sep=min(sep,gap);last=max(last,depth)
    table=np.concatenate(decisions)
    prediction=table[mapping]
    wit=np.array([list(map(int,row["witness"]))])
    qw=recover(wit,lo,hi,ends)
    over,_,_=classify(qw,ends,row["critical_upper"])
    reached,_,_=classify(qw,ends,row["load"],row["attained"]-1e-10)
    assert over.item() and reached.item()
    original=np.load(folder/(row['pair']+'.npy'),allow_pickle=False)
    mismatch=(prediction!=original).sum()
    result.append(dict(pair=row['pair'],load=row['load'],orbits=len(shape),exceeding_orbits=int(table.sum()),
                       individual=int(prediction.sum()),disagreements=int(mismatch),comparison_norm=norm,
                       retained_ends=len(ends),omitted_bound=excluded,comparison_clearance=sep,max_depth=last,
                       lower_bracket_clearance=low_sep,cap_clearance=cap_sep,
                       upper_bracket_exceeded=True,attained_within_1e_10=True))
    print(result[-1],flush=True)
    assert mismatch==0
assert len(result)==3 and {row["pair"] for row in result}=={"Design","A24","A20MATCH"}
with Path(sys.argv[3]).open('x',encoding='utf8') as file:
    file.write(json.dumps(result,indent=2)+'\n')
