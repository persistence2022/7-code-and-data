import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import sys
from pathlib import Path
import numpy as np
from check_layouts import FamilyTower, Kernels, solve, csvrows, output, independent_states, base, to_coefficients
from check_critical import components, arc_cover

def intercepts(kind):
    return np.where(kind==1,10**11.855,10**11.261),np.where(kind==1,10**15.091,10**14.101)

def coefficients(k):
    arrays=[]
    for ch in ('My','Mz'):
        moment=k.spec[ch][:,1];counts=k.spec[ch][:,2]
        r,p=np.unique(moment,return_inverse=True)
        arrays.append((r,np.bincount(p,weights=counts)))
    return arrays

def witness_curve(k,ay,az,kind):
    x=np.concatenate([k.spec['My'][:,1]*ay,k.spec['Mz'][:,1]*az])
    n=np.concatenate([k.spec['My'][:,2],k.spec['Mz'][:,2]])
    assert np.min(x)>0 and np.min(n)>0
    a1,a2=intercepts(kind)
    s=np.r_[0.,np.unique(a2/(a1*x*x))]
    y=np.minimum(s[:,None]*(n*x**5/a2),n*x**3/a1).sum(axis=1)
    assert np.all(np.diff(y)>-1.e-12) and y[-1]>0
    return s,y

def ratios(spectra,curve,y,z,cls):
    assert np.min(y)>0 and np.min(z)>0
    r1,r2=spectra
    weight=np.r_[r1[1],r2[1]]
    ratios=np.zeros(len(y))
    for lo in range(0,len(y),1024):
        idx=slice(lo,lo+1024)
        a1,a2=intercepts(cls[idx,None])
        x=np.column_stack((np.outer(y[idx],r1[0]),np.outer(z[idx],r2[0])))
        order=np.argsort(-x,axis=1)
        xx=np.take_along_axis(x,order,axis=1)
        nn=weight[order]
        breaks=a2/(a1*xx**2)
        first=np.cumsum(nn*xx**3/a1,axis=1)
        tails=np.cumsum((nn*xx**5/a2)[:,::-1],axis=1)[:,::-1]
        first[:,:-1]+=breaks[:,:-1]*tails[:,1:]
        ref=np.interp(breaks,*curve)
        ratios[idx]=np.max(first/ref,axis=1)
    return ratios

def generated_witness(t,layout,row):
    a=to_coefficients(t,solve(t,layout),90.).reshape(456,4,3)
    a0,a1,a2=components(a)
    j=int(row['EndIndex'])-1
    phi=np.deg2rad(float(row['PhiDegrees']))
    v=a0[j]+np.cos(phi)*a1[j]+np.sin(phi)*a2[j]
    return t.beta[j*288]*np.hypot(*v[:2]),t.beta[j*288]*abs(v[2]),t.cls[j*288]

def check_order(t,k,out,folder,smoke=False):
    spectra=coefficients(k)
    states={(tag,'Uniform' if kind=='Low'else kind,label):theta
            for tag,kind,label,theta in independent_states(t) if kind not in ('Mean','High')}
    rows=csvrows(folder/'critical_load_intervals.csv');checks=[]
    for tag in ('Design','A24','A20MATCH'):
        if smoke and tag!='Design':break
        for smaller,larger in (('Uniform','Opposite'),('Opposite','Adjacent')):
            def cases(cls):
                return [r for r in rows if r['Scale']==tag and r['Class']==cls]
            ref=np.array([generated_witness(t,states[tag,larger,r['StiffLines']],r)for r in cases(larger)])
            assert np.all(ref[:,2]==2)
            y0,z0=ref[:,:2].min(axis=0)*(1-1e-11)
            curve=witness_curve(k,y0,z0,2)
            target=.0002 if smaller=='Uniform' else .00002
            def test(y,z,ids):
                beta=t.beta[ids*288]
                return ratios(spectra,curve,y*beta,z*beta,t.cls[ids*288])
            for row in cases(smaller):
                label=row['StiffLines']
                a=to_coefficients(t,solve(t,states[tag,smaller,label]),90.).reshape(456,4,3)
                worst,count,coverage=arc_cover(t,a,smaller=='Uniform',float(row['LowRatio']),float(row['HighRatio']),test,1/(1+target)-1e-10)
                gap=1/worst-1
                assert gap>target and abs(coverage-1)<1e-9
                checks.append(dict(Scale=tag,UpperClass=smaller,StiffLines=label,LowerClass=larger,Target=target,
                                   LowerRatioExcess=gap,ScaledY=y0,ScaledZ=z0,Cells=count,Coverage=coverage))
                print(tag,label,smaller,larger,count,gap,coverage,flush=True)
    output(out/'independent_order.csv',checks)
    return dict(domains=len(checks),kinks=len(curve[0])-1,min_ratio_excess=min(d['LowerRatioExcess']for d in checks))

if __name__=='__main__':
    p=base/'mechanical_study/inputs'
    dest=Path(sys.argv[1]);dest.mkdir(exist_ok=False)
    print(check_order(FamilyTower(p),Kernels(p),dest,base/'spatial_study/results','--smoke' in sys.argv))
