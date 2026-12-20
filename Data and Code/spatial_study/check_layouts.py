from pathlib import Path
import argparse,csv,json,os,sys
from itertools import combinations
sys.dont_write_bytecode=True
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'mechanical_study'))
from tower_family import FamilyTower,to_coefficients
from tower_core import Kernels,scaled_solve
def csvrows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def output(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def independent_states(t):
    xy=t.nodes[[x[-1] for x in t.ports],:2]
    line=np.argmax(abs(xy),axis=1)+2*(xy.sum(axis=1)<0).astype(int)
    assert (np.bincount(line)==14).all()
    original=json.loads((base/'spatial_study/results/port_groups.json').read_text(encoding='utf8'))
    assert np.array_equal((line//2)+1,original['east_west_group'])
    sets={'Design':(.1,10.)}
    src=csvrows(base/'connection_mapping/inputs/port_matrices.csv')
    for family in ['A24','A20MATCH']:
        K=np.zeros((6,6));seen=set()
        for r in src:
            if r['Family']==family and r['Matrix']=='central_half':
                i,j=int(r['OutputComponent'])-1,int(r['InputComponent'])-1
                seen.add((i,j));K[i,j]=float(r['K_Nmm'])
        assert len(seen)==36
        sets[family]=(1/np.linalg.inv(K)[4,4]/t.ds.mean(),K[4,4]/t.ds.mean())
    for tag,(lo,hi) in sets.items():
        yield tag,'Low','uniform',np.full(56,lo)
        yield tag,'High','uniform',np.full(56,hi)
        yield tag,'Mean','uniform',np.full(56,(lo+hi)/2)
        for a,b in combinations(range(4),2):
            names=('Xplus','Yplus','Xminus','Yminus')
            yield tag,'Opposite' if b-a==2 else 'Adjacent',names[a]+'+'+names[b],np.where((line==a)|(line==b),hi,lo)
def solve(t,ratio):
    matrix=np.block([[t.K,t.P],[t.P.T,np.diag(t.ds*(1+ratio))]])
    rhs=np.vstack([t.F,np.zeros((56,3))])
    sol=scaled_solve(matrix,rhs)
    assert np.max(abs(matrix@sol-rhs))<1e-7
    return t.recover_many(sol[:len(t.K)],sol[len(t.K):])
def evaluate(t,k,f,phi,dt):
    a=to_coefficients(t,f,phi);nr=round(360/phi)*2
    if dt:
        angle=np.deg2rad(np.arange(0,180.,dt));v=np.column_stack((-np.sin(angle),np.cos(angle)))
        y=np.empty(len(a))
        for j in range(0,len(a),4096):
            part=slice(j,j+4096);y[part]=np.max(abs(a[part,:2]@v.T),axis=1)
    else:
        y=np.linalg.norm(a[:,:2],axis=1)
    z=a[:,2];cls=np.repeat(t.mem['MemberClass'],nr);beta=np.repeat(1.265*np.maximum(1,(t.mem['T_mm']/25)**.25),nr)
    def raw(lambda_value,ix=slice(None)):
        return k.damage(y[ix]*lambda_value,cls[ix],beta[ix],'My',False)+k.damage(z[ix]*lambda_value,cls[ix],beta[ix],'Mz',False)
    def verify_peak(v,load):
        im=np.argmax(v);ix=np.array([im]);dense=0.
        for coeff,ch in [(y,'My'),(z,'Mz')]:dense+=k.dense(coeff[ix]*load,cls[ix],beta[ix],ch,False)[0]
        assert abs(dense-v[im])<1e-10
    orig=raw(1.);verify_peak(orig,1.)
    ties=np.unique(np.flatnonzero(orig>=orig.max()*(1-1e-10))//nr+1)
    lo,hi=1.075,1.08
    keep=raw(hi)>=.8-1e-12
    assert keep.any() and raw(lo).max()<.8
    for _ in range(40):
        mid=(lo+hi)/2
        if np.max(raw(mid,keep))>.8:hi=mid
        else:lo=mid
    cross=(lo+hi)/2;d=raw(cross);verify_peak(d,cross);assert abs(d.max()-.8)<1e-10
    return dict(PhiStep=phi,DirectionStep=dt,JUnit=orig.max(),J10760=raw(1.076).max(),CriticalLoad=cross,TiedMembers=','.join(map(str,ties)))
def continuous(t,k,load=1.0762,lower=.1):
    b=t.B3
    m0=t.a0.reshape(456,288,3);mh=t.h.reshape(456,288,56)
    def quant(x):return .5*(x[:,0]+x[:,144]),.5*(x[:,0]-x[:,144]),.5*(x[:,72]-x[:,216])
    a0,a1,a2=quant(m0);h0,h1,h2=quant(mh)
    bn=np.linalg.norm(b,axis=0);amin=1+lower-np.linalg.eigvalsh(t.Cp)[-1]
    sec=np.hypot(abs(a1)+np.outer(np.linalg.norm(h1,axis=1),bn)/amin,abs(a2)+np.outer(np.linalg.norm(h2,axis=1),bn)/amin)
    sec=sec*(1+1e-12)+1e-24
    cls=t.cls[::288];beta=t.beta[::288];hist=[];upper=0.;cov=0.;visits=0
    limit=.79978 if lower==.1 else .79962
    angles=64;idx=np.repeat(np.arange(456),angles);n=len(idx)
    x=np.tile(np.arange(angles),456)*(2*np.pi/angles)
    work=[(lower,10.,idx,x,x+2*np.pi/angles)]
    for level in range(24):
        new=[];opened=0;remaining=0
        for l,u,ids,ph1,ph2 in work:
            mat=np.eye(56)-t.Cp
            rl=np.linalg.inv(mat+l*np.eye(56));ru=np.linalg.inv(mat+u*np.eye(56))
            delta=rl-ru;dc=(rl+ru)@b/2
            side=np.sqrt(np.maximum((b*(delta@b)).sum(axis=0),0))/2
            def box(phi):
                s=np.sin(phi)[:,None];c=np.cos(phi)[:,None]
                h=h0[ids]+c*h1[ids]+s*h2[ids]
                ac=a0[ids]+c*a1[ids]+s*a2[ids]+h@dc
                rad=np.outer(np.sqrt(np.maximum((h*(h@delta)).sum(axis=1),0)),side)
                return abs(ac)+rad+1e-12*np.max(abs(ac)+rad,axis=1)[:,None]+1e-24
            m=box(ph1);v=box(ph2);rem=sec[ids]*((ph2-ph1)**2/8)[:,None]
            y=np.maximum(np.linalg.norm(m[:,:2],axis=1),np.linalg.norm(v[:,:2],axis=1))+np.linalg.norm(rem[:,:2],axis=1)
            z=np.maximum(m[:,2],v[:,2])+rem[:,2]
            r=k.damage(load*y,cls[ids],beta[ids],'My',False)+k.damage(load*z,cls[ids],beta[ids],'Mz',False)
            assert np.isfinite(r).all()
            bad=r>limit;opened+=len(r);remaining+=int(bad.sum());visits+=len(r)
            if not np.all(bad):
                cov+=np.sum((ph2-ph1)[~bad])*(u-l)
                upper=max(upper,float(np.max(r[~bad])))
            if np.any(bad):
                mid=(l+u)/2
                ab,cd=ph1[bad],ph2[bad];half=(ab+cd)/2
                for q,w in ((l,mid),(mid,u)):new.append((q,w,np.tile(ids[bad],2),np.r_[ab,half],np.r_[half,cd]))
        hist.append(dict(Level=level,Evaluated=opened,Remaining=remaining,GlobalAcceptedBound=upper))
        if not new:break
        work=new
    coverage=cov/(2*np.pi*456*(10-lower))
    assert remaining==0 and abs(coverage-1)<1e-10 and .7995<upper<=limit
    return hist,visits,upper,coverage
def exchange(t,k,f):
    a=to_coefficients(t,f,90.).reshape(456,4,3)*1.0756
    A=.5*(a[:,0]+a[:,2]);B=.5*(a[:,0]-a[:,2]);C=.5*(a[:,1]-a[:,3])
    mag=np.hypot(B,C);arg=np.arctan2(C,B)
    n=96;idx=np.repeat(np.arange(456),n);l=np.tile(np.arange(n),456)*(2*np.pi/n);u=l+2*np.pi/n
    lower=upper=0.;visited=0;cls=t.cls[::288];beta=t.beta[::288]
    for _ in range(30):
        visited+=len(idx);q=arg[idx];v=mag[idx]
        left=A[idx]+v*np.cos(l[:,None]-q);right=A[idx]+v*np.cos(u[:,None]-q)
        def D(m):return k.damage(np.linalg.norm(m[:,:2],axis=1),cls[idx],beta[idx],'My',False)+k.damage(m[:,2],cls[idx],beta[idx],'Mz',False)
        lower=max(lower,D(left).max(),D(right).max())
        peak=np.maximum(abs(left),abs(right))
        for offset,sign in ((0,1.),(np.pi,-1.)):
            pos=(q+offset-l[:,None])%(2*np.pi)
            inside=pos<=(u-l)[:,None]+1e-14
            peak=np.maximum(peak,np.where(inside,abs(A[idx]+sign*v),0.))
        val=D(peak+1.e-22)
        refine=val>lower+1e-6
        if not refine.all():upper=max(upper,val[~refine].max())
        if not refine.any():break
        idx=np.tile(idx[refine],2);l,u=l[refine],u[refine];mid=(l+u)*.5;l,u=np.r_[l,mid],np.r_[mid,u]
    assert lower<=upper+1e-12 and upper<=lower+1.0001e-6 and not refine.any()
    return dict(Lower=lower,Upper=upper,Evaluations=visited)
def run(out,mode):
    out.mkdir(parents=True,exist_ok=False)
    p=base/'mechanical_study/inputs'
    t=FamilyTower(p);k=Kernels(p);rows=[];control=[];checks=[]
    for j,(name,kind,label,theta) in enumerate(independent_states(t)):
        if mode=='smoke' and j not in [0,3,4]:continue
        f=solve(t,theta)
        record=dict(Scale=name,Class=kind,StiffLines=label)
        data=evaluate(t,k,f,1.25,5.)
        rows.append({**record,**data})
        if j in range(3,9):checks.append({**record,**exchange(t,k,f)})
        print(name,kind,label,data['CriticalLoad'],flush=True)
        if j in [0,1,2,3,4] and mode=='formal':
            control.append({**record,**data})
            for phi,dt in [(.625,2.5),(.3125,1.25),(.3125,0.)]:
                control.append({**record,**evaluate(t,k,f,phi,dt)})
    output(out/'independent_layouts.csv',rows)
    output(out/'independent_exchange.csv',checks)
    report=dict(mode=mode,layouts=len(rows),comparison_grids=len(control))
    from check_order import check_order
    report.update(check_order(t,k,out,base/'spatial_study/results',mode=='smoke'))
    if mode=='formal':
        output(out/'independent_grid.csv',control)
        from check_critical import check_critical
        report.update(check_critical(t,k,out,base/'spatial_study/results'))
        from decision_bands import export
        computed = export(base/'spatial_study/results/critical_load_intervals.csv', out/'decision_bands.csv')
        assert computed == csvrows(base/'spatial_study/results/decision_bands.csv')
        report['decision_intervals'] = 2 * len(computed)
        from check_channels import check_channels
        report.update(check_channels(t,k,out,base/'spatial_study/results'))
        from check_paths import check_paths
        report.update(check_paths(t,k,out))
        hist,visits,upper,coverage=continuous(t,k)
        output(out/'independent_angles.csv',hist)
        report.update(visited=visits,continuous_upper=upper,coverage=float(coverage))
        hist,visits,upper,coverage=continuous(t,k,1.0760,.048)
        output(out/'independent_extended.csv',hist)
        report.update(extended_visited=visits,extended_upper=upper,extended_coverage=float(coverage))
        folder=base/'spatial_study/results'
        for q in csvrows(folder/'exchange.csv'):
            actual=next(v for v in checks if v['StiffLines']==q['StiffLines'])
            assert actual['Lower']<=float(q['Upper'])+1e-10 and actual['Upper']>=float(q['Attained'])-1e-10
            assert (actual['Upper']<.8)==(float(q['Upper'])<.8)
            assert (actual['Lower']>.8)==(float(q['Attained'])>.8)
        for case,actual,refkey in [('layouts.csv',rows,['Scale','Class','StiffLines']),('angle_check.csv',control,['Class','StiffLines','PhiStep','DirectionStep'])]:
            def key(r):return tuple(float(r[v]) if v.endswith('Step')else r[v] for v in refkey)
            mat={key(row):row for row in csvrows(folder/case)}
            assert len(mat)==len(actual)
            errors=[]
            for r in actual:
                ref=mat[key(r)]
                assert r['TiedMembers']==ref['TiedMembers']
                for col in ('JUnit','J10760','CriticalLoad'):errors.append(abs(float(ref[col])-r[col]))
            report[case+'_max_absolute_difference']=float(max(errors));assert max(errors)<1e-9
    report['status']='PASS'
    (out/'independent_summary.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(json.dumps(report))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['smoke','formal'],default='smoke')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();run(args.output,args.mode)
