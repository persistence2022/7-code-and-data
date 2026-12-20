from pathlib import Path
import os,sys
sys.dont_write_bytecode=True
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from check_layouts import base,FamilyTower,Kernels,solve,csvrows,output,to_coefficients,independent_states
import numpy as np

def check_paths(t,k,out):
    res=base/'spatial_study/results'
    point_rows=csvrows(res/'contrast_paths.csv')
    levels=csvrows(res/'threshold_paths.csv')
    xy=t.nodes[[v[-1] for v in t.ports],:2]
    lines=np.argmax(abs(xy),axis=1)+2*(xy.sum(axis=1)<0).astype(int)
    angles=np.arange(72)*np.pi/36
    basis=np.stack([-np.sin(angles),np.cos(angles)],axis=0)
    members=[129,130,135,136,141,142,147,148]
    cls=t.cls
    def axial(ratios):
        r=to_coefficients(t,solve(t,ratios),1.25)
        b=np.empty(len(r))
        for first in range(0,len(r),2048):
            ix=slice(first,first+2048)
            b[ix]=np.max(abs(r[ix,:2]@basis),axis=1)
        return b,r[:,2]
    def target(data,scale):
        y,z=data
        d=k.damage(y*scale,cls,t.beta,'My',False)+k.damage(z*scale,cls,t.beta,'Mz',False)
        return d.reshape((228,576)).max(axis=1)
    def sign(kind):
        return np.where(np.isin(lines,[0,1 if kind=='Adjacent' else 2]),1.,-1.)
    curves=[];states=[];errors=[]
    for j,v in enumerate(point_rows):
        perm=sign(v['Class']);zeta=float(v['Contrast'])
        r=5.05+zeta*perm
        d=target(axial(r),1.)
        maxj=float(d.max());ties=np.flatnonzero(d>=maxj*(1-1e-10))+1
        assert len(ties)==int(v['Ties'])
        cur=dict(Class=v['Class'],Contrast=zeta,Maximum=maxj,Ties=len(ties))
        cur.update({'Member'+str(i):float(d[i-1]) for i in members})
        for key in list(cur)[2:]:errors.append(abs(float(v[key])-cur[key]))
        curves.append(cur)
        if (j+1)%100==0:print('Checked',j+1,'signed contrasts',flush=True)
    for name in ('Adjacent','Opposite','Uniform'):
        ratio=np.full(56,.1) if name=='Uniform' else np.where(sign(name)==1,10.,.1)
        data=axial(ratio)
        for v in levels:
            if v['Class']!=name:continue
            load=float(v['Load'])
            peak=float(target(data,load).max())
            assert (peak>.8)==(float(v['Margin'])>0)
            errors.extend((abs(peak-float(v['Maximum'])),abs(peak-.8-float(v['Margin']))))
            states.append(dict(Class=name,Load=load,Maximum=peak,Margin=peak-.8))
    assert len(curves)==438 and len(states)==318 and max(errors)<1e-9
    output(out/'independent_contrast_paths.csv',curves)
    output(out/'independent_threshold_paths.csv',states)
    return dict(contrasts=len(curves),loads=len(states),max_path_difference=max(errors))
if __name__=='__main__':
    p=base/'mechanical_study/inputs'
    folder=Path(sys.argv[1]);folder.mkdir(exist_ok=False)
    print(check_paths(FamilyTower(p),Kernels(p),folder))
