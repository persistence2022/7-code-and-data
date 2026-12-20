import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import sys
from pathlib import Path
import numpy as np
from check_layouts import FamilyTower, Kernels, solve, csvrows, output, independent_states, base, to_coefficients

def components(x):
    return .5*(x[:,0]+x[:,2]),.5*(x[:,0]-x[:,2]),.5*(x[:,1]-x[:,3])

def verify_one(t,k,entry,ratios):
    family=entry['Class']=='Uniform'
    low,high=float(entry['LowRatio']),float(entry['HighRatio'])
    assert abs(ratios.min()-low)<1e-11
    if not family:
        assert abs(ratios.max()-high)<1e-11
    lower=float(entry['LoadLower'])
    upper=float(entry['LoadUpper'])
    tau=.8
    assert 0<upper-lower<1e-8
    a=to_coefficients(t,solve(t,ratios),90.).reshape(456,4,3)
    a0,a1,a2=components(a)
    row=int(entry['EndIndex'])-1
    phi=np.deg2rad(float(entry['PhiDegrees']))
    val=upper*(a0[row]+np.cos(phi)*a1[row]+np.sin(phi)*a2[row])
    cls=t.cls[::288];beta=t.beta[::288]
    def damage(y,z,ids):
        return k.damage(y,cls[ids],beta[ids],'My',False)+k.damage(z,cls[ids],beta[ids],'Mz',False)
    att=float(damage(np.array([np.linalg.norm(val[:2])]),np.array([abs(val[2])]),[row])[0])
    diff=abs(att-float(entry['AttainedAtUpperLoad']))
    assert att>tau+1e-10 and diff<1e-10
    def objective(y,z,ids):
        return damage(lower*y,lower*z,ids)
    bound,count,coverage=arc_cover(t,a,family,low,high,objective,tau-1e-10)
    return dict(Scale=entry['Scale'],Class=entry['Class'],StiffLines=entry['StiffLines'],
                Lower=lower,Upper=upper,IndexUpper=bound,Witness=att,Difference=diff,Cells=count,Coverage=float(coverage))

def arc_cover(t,a,family,low,high,objective,limit):
    a0,a1,a2=components(a)
    if family:
        def four(u):
            axes=u.reshape(456,288,-1)[:,::72,:]
            return components(axes)
        x0,x1,x2=four(t.a0);h0,h1,h2=four(t.h)
        b=t.B3;mat=np.eye(56)-t.Cp
        mu=np.linalg.eigvalsh(mat)[0]+low
        assert mu>0
        bn=np.linalg.norm(b,axis=0)/mu
        levels=[abs(x)+np.outer(np.linalg.norm(h,axis=1),bn) for x,h in ((x0,h0),(x1,h1),(x2,h2))]
    else:
        levels=[abs(a0),abs(a1),abs(a2)]
        low,high=0.,1.
    amp=np.hypot(levels[1],levels[2])
    second=2*amp*(levels[0]+2*amp)*(1+1e-12)+1e-34
    n=64
    ids=np.repeat(np.arange(456),n)
    x=np.tile(np.arange(n),456)*(2*np.pi/n)
    work=[(low,high,ids,x,x+2*np.pi/n)]
    covered=0.;bound=0.;count=0
    for level in range(28):
        new=[]
        for l,u,idx,ph1,ph2 in work:
            if family:
                i=np.eye(56)
                rl=np.linalg.solve(mat+l*i,i);ru=np.linalg.solve(mat+u*i,i)
                delta=rl-ru;central=(rl+ru)@b/2
                radius=np.sqrt(np.maximum((b*(delta@b)).sum(axis=0),0))/2
            def endpoint(phi):
                sn=np.sin(phi)[:,None];co=np.cos(phi)[:,None]
                if family:
                    h=h0[idx]+co*h1[idx]+sn*h2[idx]
                    v=x0[idx]+co*x1[idx]+sn*x2[idx]+h@central
                    r=np.outer(np.sqrt(np.maximum((h*(h@delta)).sum(axis=1),0)),radius)
                    v=abs(v)+r
                else:
                    v=abs(a0[idx]+co*a1[idx]+sn*a2[idx])
                return (v+1.e-12*v.max(axis=1)[:,None]+1e-24)**2
            v,w=endpoint(ph1),endpoint(ph2)
            rem=second[idx]*((ph2-ph1)**2/8)[:,None]
            y=np.sqrt(np.maximum(v[:,:2].sum(axis=1),w[:,:2].sum(axis=1))+rem[:,:2].sum(axis=1))
            z=np.sqrt(np.maximum(v[:,2],w[:,2])+rem[:,2])
            value=objective(y,z,idx)
            assert np.isfinite(value).all()
            count+=len(value);ok=value<=limit
            if ok.any():
                bound=max(bound,float(value[ok].max()))
                covered+=np.sum((ph2-ph1)[ok])*(u-l)
            if not ok.all():
                ia=idx[~ok];a=ph1[~ok];c=ph2[~ok];mid=(a+c)/2
                v1=(np.tile(ia,2),np.r_[a,mid],np.r_[mid,c])
                points=np.linspace(l,u,5 if family else 2)
                for left,right in zip(points[:-1],points[1:]):
                    new.append((left,right,*v1))
        if not new:break
        assert sum(len(w[2]) for w in new)<500000
        work=new
    coverage=covered/(456*2*np.pi*(high-low))
    assert not new and abs(coverage-1)<1e-9 and bound<=limit
    return bound,count,float(coverage)

def check_critical(t,k,out,folder,smoke=False):
    states={(tag,'Uniform' if kind=='Low' else kind,label):theta
            for tag,kind,label,theta in independent_states(t) if kind not in ('Mean','High')}
    rows=csvrows(folder/'critical_load_intervals.csv')
    if not smoke:assert len(rows)==len(states)==21
    checks=[]
    for r in rows:
        key=tuple(r[c]for c in ['Scale','Class','StiffLines'])
        v=verify_one(t,k,r,states.pop(key))
        checks.append(v)
        print(*key,v['Cells'],v['IndexUpper'],v['Witness'],flush=True)
    assert smoke or not states
    output(out/'independent_critical.csv',checks)
    for v in csvrows(folder/'critical_load_effects.csv'):
        sel=lambda kind:[w for w in checks if w['Class']==kind and w['Scale']==v['Scale']]
        u=sel('Uniform')[0];s=sel(v['Class'])
        percentages=[100*(u['Lower']-w['Upper'])/w['Upper'] for w in s]+[100*(u['Upper']-w['Lower'])/w['Lower'] for w in s]
        assert abs(min(percentages)-float(v['ExcessPercentLower']))<1e-10
        assert abs(max(percentages)-float(v['ExcessPercentUpper']))<1e-10
    return dict(continuous_crossings=len(checks),max_witness_difference=max(r['Difference']for r in checks),
                max_coverage_difference=max(abs(r['Coverage']-1)for r in checks),
                max_endpoint_index=max(r['IndexUpper']for r in checks),min_witness_index=min(r['Witness']for r in checks))

if __name__=='__main__':
    p=base/'mechanical_study/inputs'
    dest=Path(sys.argv[1]);dest.mkdir(exist_ok=False)
    folder=Path(sys.argv[2]) if len(sys.argv)>2 else base/'spatial_study/results'
    print(check_critical(FamilyTower(p),Kernels(p),dest,folder,'--smoke' in sys.argv))
