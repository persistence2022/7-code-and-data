from pathlib import Path
import os, sys, csv, json, time
for key in ['MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS']: os.environ[key]='1'
sys.dont_write_bytecode=True
import numpy as np
from itertools import combinations
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'mechanical_study'))
from tower_family import FamilyTower,to_coefficients
from tower_core import Kernels
data=base/'mechanical_study'/'inputs'
t=FamilyTower(data); k=Kernels(data)
def harmonics(a):
    v=a.reshape(456,288,-1)
    return np.stack(((v[:,0]+v[:,144])/2,(v[:,0]-v[:,144])/2,(v[:,72]-v[:,216])/2),axis=1)
B=harmonics(t.a0); H=harmonics(t.h)
cls=t.cls[::288]; beta=t.beta[::288]
loc=t.nodes[[x[-1] for x in t.ports]]
line=np.argmax(np.c_[loc[:,:2],-loc[:,:2]],axis=1)
level=np.rint((loc[:,2]-5850)/11700).astype(int)
pairs=np.array(list(combinations(range(4),2)))
assert np.all(np.bincount(4*level+line)==2)
def evaluate(y,z,ii,lam):
    return k.damage(lam*y,cls[ii],beta[ii],'My',False)+k.damage(lam*z,cls[ii],beta[ii],'Mz',False)
def component_upper(x):
    return np.abs(x[...,0,:])+np.hypot(x[...,1,:],x[...,2,:])
def upper(x,ii,lam):
    return evaluate(np.hypot(x[...,0],x[...,1]),x[...,2],ii,lam)
def eligible(lo,hi,lam):
    I=np.eye(56)
    p,q=[np.linalg.inv((1+r)*I-t.Cp) for r in (lo,hi)]
    u=H.reshape(-1,56)
    mid=B+H@((p+q)*.5@t.B3)
    prod=np.outer(np.sum((u@(p-q))*u,axis=1),np.sum(t.B3*((p-q)@t.B3),axis=0))
    rad=.5*np.sqrt(np.maximum(prod,0)).reshape(mid.shape)
    amp=component_upper(abs(mid)+rad)
    val=upper(amp*(1+1e-11)+1e-22,slice(None),lam)
    return np.where(val>.799999)[0],val[val<=.799999].max()
def codes(ids):
    return (np.asarray(ids)[...,None]//(6**np.arange(6,-1,-1)))%6
def ratios(ids,lo,hi):
    a=pairs[codes(ids)[...,level]]
    return np.where((a==line[:,None]).any(axis=-1),hi,lo)
def harmonic_batch(ids,idx,lo,hi):
    x=ratios(ids,lo,hi)
    a=np.broadcast_to(np.eye(56)-t.Cp,(len(ids),56,56)).copy()
    a[:,np.arange(56),np.arange(56)]+=x
    u=np.linalg.solve(a,np.broadcast_to(t.B3,(len(ids),56,3)))
    return B[idx]+(H[idx].reshape(-1,56)@u).reshape(-1,len(idx),3,3)
def score(h,angle,which,lam):
    m=h[...,0,:]+np.cos(angle)[...,None]*h[...,1,:]+np.sin(angle)[...,None]*h[...,2,:]
    return upper(abs(m),which,lam)
def scan(lo,hi,lam):
    idx,excluded=eligible(lo,hi,lam)
    print('surviving ends',len(idx),'excluded max',excluded,flush=True)
    low=[];high=[]
    for start in range(0,6**7,768):
        ids=np.arange(start,min(6**7,start+768))
        h=harmonic_batch(ids,idx,lo,hi)
        ub=upper(component_upper(h)*(1+1e-11)+1e-22,idx,lam)
        ang=np.arctan2(h[:,:,2,2],h[:,:,1,2])+np.pi*(h[:,:,0,2]<0)
        lb=score(h,ang,idx,lam)
        assert (lb<=ub+1e-13).all()
        low.append(lb.max(1));high.append(ub.max(1))
    return idx,excluded,np.concatenate(low),np.concatenate(high)

def peaks(h,ii,lam,n=16,tol=1.5e-10):
    ids=np.repeat(np.arange(len(ii)),n)
    start=np.tile(np.arange(n),len(ii))*(2*np.pi/n)
    widths=2*np.pi/n
    best=np.zeros(len(ii)); at=np.zeros(len(ii))
    for depth in range(30):
        hh=h[ids]
        def f(a):
            return hh[:,0]+np.cos(a)[:,None]*hh[:,1]+np.sin(a)[:,None]*hh[:,2]
        a=f(start); b=f(start+widths)
        e=widths**2/8*np.hypot(hh[:,1],hh[:,2])
        ua=np.hypot(a[:,0],a[:,1]); ub=np.hypot(b[:,0],b[:,1])
        low=evaluate(ua,abs(a[:,2]),ii[ids],lam)
        np.maximum.at(best,ids,low)
        w=low==best[ids]; at[ids[w]]=start[w]
        y=np.maximum(ua,ub)+np.hypot(e[:,0],e[:,1])
        z=np.maximum(abs(a[:,2]),abs(b[:,2]))+e[:,2]
        bound=evaluate(y*(1+1e-13)+1e-24,z*(1+1e-13)+1e-24,ii[ids],lam)
        mask=bound>best[ids]+tol
        if not mask.any():return best,at
        ids=np.tile(ids[mask],2); widths/=2
        start=np.r_[start[mask],start[mask]+widths]
    raise RuntimeError('unresolved arcs')

def refine(ids,idx,lo,hi,lam,cut,n=16):
    ends=[]; hs=[]; layouts=[]
    for batch in range(0,len(ids),512):
        group=ids[batch:batch+512]
        h=harmonic_batch(group,idx,lo,hi)
        ub=upper(component_upper(h)*(1+1e-11)+1e-22,idx,lam)
        i,j=np.where(ub>=cut)
        ends.extend(idx[j]); hs.extend(h[i,j]); layouts.extend(group[i])
    hx=np.array(hs); ii=np.array(ends)
    results=[peaks(hx[i:i+800],ii[i:i+800],lam,n) for i in range(0,len(ends),800)]
    l,a=(np.concatenate(v) for v in zip(*results))
    return np.array(layouts),ii,hx,l,a

def direct(ratio,ix,ang,lam):
    size=len(t.K)
    A=np.block([[t.K,t.P],[t.P.T,np.diag(t.ds*(1+ratio))]])
    rhs=np.vstack((t.F,np.zeros((56,3))))
    s=1/np.sqrt(np.diag(A))
    q=s[:,None]*np.linalg.solve(s[:,None]*A*s[None,:],s[:,None]*rhs)
    forces=t.recover_many(q[:size],q[size:])
    el=t.elements[ix//2]; e=ix%2
    N,M2,M3=forces[ix//2,6*e+np.array([0,4,5])]
    x=lam*(2*e-1)*(N/el['A']+(np.sin(ang)*M2-np.cos(ang)*M3)/el['W'])
    return float(sum(k.dense(np.array([v]),cls[ix:ix+1],beta[ix:ix+1],ch,False)[0] for v,ch in [(np.hypot(*x[:2]),'My'),(x[2],'Mz')]))

def search(tag,lo,hi,lam):
    idx,exc,l,u=scan(lo,hi,lam)
    assert l.max()>.800001 and exc<.799999
    mask=(l<.800000001)&(u>.799999999)
    ir,ie,h,v,a=refine(np.where(mask)[0],idx,lo,hi,lam,.799999999)
    exact=np.full(len(l),.799999999)
    np.maximum.at(exact,ir,v)
    assert np.all(abs(exact[mask]-.8)>2.e-10)
    verdict=np.where(mask,exact,l)>.8
    assert verdict.sum()%4==0
    rot=[3,4,0,5,1,2]
    rotated=np.array(rot)[codes(np.arange(6**7))]@(6**np.arange(6,-1,-1))
    assert np.array_equal(verdict,verdict[rotated])
    ids,ends,hh,values,angles=refine(np.where(u>=l.max()-1.e-10)[0],idx,lo,hi,lam,l.max()-1.e-10)
    i=values.argmax(); vmax=values[i]
    check=direct(ratios(ids[i],lo,hi),ends[i],angles[i],lam)
    assert abs(check-vmax)<1.e-10
    a0=1.;a1=lam
    for _ in range(45):
        m=(a0+a1)/2
        if score(hh[i],angles[i],ends[i],m)[0]>.8+5e-10:a1=m
        else:a0=m
    hload=a1
    assert direct(ratios(ids[i],lo,hi),ends[i],angles[i],hload)>.8
    lload=hload-1.e-8
    keep=np.where(u*(lload/lam)**3>.799999998)[0]
    il,el,hl,vl,al=refine(keep,idx,lo,hi,lload,.799999998,n=32)
    assert vl.max()+2e-10<.8
    result=dict(pair=tag,load=lam,total=len(l),exceed=int(verdict.sum()),passed=int((~verdict).sum()),
                level_counts=[int(verdict[np.count_nonzero(np.diff(codes(np.arange(len(l))),axis=1),axis=1)==j].sum()) for j in range(7)],
                retained_end_count=len(idx),omitted_upper=float(exc),refined_states=int(mask.sum()),
                decision_clearance_bound=float(min(1e-9,np.min(abs(exact[mask]-.8)))-1.5e-10),
                witness=''.join(str(v) for v in codes(ids[i])),member=int(ends[i]//2+1),end=int(ends[i]%2+1),
                phi_deg=float(np.degrees(angles[i])),attained=float(vmax),upper=float(vmax+1.5e-10),
                direct=float(check),critical_lower=float(lload),critical_upper=float(hload),
                lower_check_max=float(max(.799999998,vl.max()+1.5e-10,exc*(lload/lam)**3)),crossing_candidates=len(keep))
    print(json.dumps(result),flush=True)
    return result,verdict

if __name__=='__main__':
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=False)
    with (base/'spatial_study'/'results'/'layouts.csv').open(encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
    results=[]
    for tag,lam in [('Design',1.0754),('A24',1.07595),('A20MATCH',1.07595)]:
        row=next(r for r in rows if r['Scale']==tag)
        result,decisions=search(tag,float(row['LowRatio']),float(row['HighRatio']),lam)
        results.append(result)
        np.save(out/(tag+'.npy'),decisions)
        (out/'summary.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')

