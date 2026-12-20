function engine=tower_fatigue_engine()
engine.make_target=@make_target;
engine.select_target=@select_target;
engine.spatial_point=@spatial_point;
engine.target_damage=@target_damage;
engine.spatial_coefficients=@spatial_coefficients;
engine.spatial_bounds=@spatial_bounds;
engine.spatial_checks=@spatial_checks;
engine.build_tower=@build_tower;
engine.scaled_solve=@scaled_solve;
engine.recover=@recover;
engine.coefficients=@coefficients;
engine.build_kernels=@build_kernels;
engine.damage=@damage;
engine.dense_damage=@dense_damage;
engine.relative=@relative;
engine.write_json=@write_json;
engine.sha256_file=@sha256_file;
end
function g=make_target(t,group,load,mn)
g=struct('a0',t.a0*load,'h',t.h,'B',t.B3*load,'C',t.Cp,'group',group,'dirs',t.dirs,'cls',t.cls,'beta',t.beta,'meta',t.meta,'mn',mn);
end
function g=select_target(g,keep)
for name={'a0','h','cls','beta','meta'},g.(name{1})=g.(name{1})(keep,:);end
end
function [value,meta,D]=spatial_point(g,k,eta)
theta=eta(g.group)';R=(eye(56)+diag(theta)-g.C)\g.B;a=g.a0+g.h*R;
D=target_damage(k,a,g.cls,g.beta,g.mn);[value,ix]=max(D);meta=g.meta(ix,:);
end
function D=target_damage(k,a,cls,beta,mn)
angle=atan2(-a(:,1),a(:,2));v=hypot(a(:,1),a(:,2)).*cos(angle-round(angle/(pi/36))*(pi/36));
D=max(damage(k,v,cls,beta,1,mn),damage(k,-v,cls,beta,1,mn))+damage(k,a(:,3),cls,beta,2,mn);
end
function [lo,hi]=spatial_coefficients(g,l,u)
lp=l(g.group)';up=u(g.group)';A=eye(56)+diag(lp)-g.C;Al=eye(56)+diag(up)-g.C;
Rl=A\eye(56);Ru=Al\eye(56);Delta=(Rl-Ru);Delta=(Delta+Delta')/2;Rc=(Rl+Ru)/2;
b=g.B*g.dirs';center=(g.a0+g.h*Rc*g.B)*g.dirs';
hv=sqrt(max(sum((g.h*Delta).*g.h,2),0));bv=sqrt(max(sum(b.*(Delta*b),1),0));rad=.5*hv*bv;
lo=center-rad;hi=center+rad;
c=(l+u)/2;half=(u-l)/2;R=(eye(56)+diag(c(g.group))-g.C)\eye(56);
H=g.h*R;B=R*b;ac=(g.a0+g.h*R*g.B)*g.dirs';rad=zeros(size(ac));
for j=1:2,sel=g.group==j;rad=rad+abs(H(:,sel)*B(sel,:))*half(j);end
alpha=min(eig(A));rem=vecnorm(H,2,2)*vecnorm(B,2,1)*max(half)^2/alpha;
lo=max(lo,ac-rad-rem);hi=min(hi,ac+rad+rem);
pad=1e-12*max(abs([lo,hi]),[],2)+1e-24;lo=lo-pad;hi=hi+pad;
assert(all(lo<=hi,'all'));
end
function [L,U,low,up]=spatial_bounds(g,k,l,u)
[lo,hi]=spatial_coefficients(g,l,u);near=min(abs(lo(:,1:36)),abs(hi(:,1:36)));near(lo(:,1:36).*hi(:,1:36)<=0)=0;
far=max(abs(lo(:,1:36)),abs(hi(:,1:36)));nv=max(near,[],2);fv=max(far,[],2);
low=max(damage(k,nv,g.cls,g.beta,1,g.mn),damage(k,-nv,g.cls,g.beta,1,g.mn));
up=max(damage(k,fv,g.cls,g.beta,1,g.mn),damage(k,-fv,g.cls,g.beta,1,g.mn));
l=lo(:,37);u=hi(:,37);n=max(l,min(u,0));
low=low+damage(k,n,g.cls,g.beta,2,g.mn);
up=up+max(damage(k,l,g.cls,g.beta,2,g.mn),damage(k,u,g.cls,g.beta,2,g.mn));L=max(low);U=max(up);
end
function checks=spatial_checks(t,k,groups)
qerr=0;ferr=0;aerr=0;action=0;excess=0;kernelerr=0;
for pat=1:2
 g=make_target(t,groups{pat},1,false);[lo,hi]=spatial_coefficients(g,[.1,.1],[10,10]);
 for eta=[.1,.1;1,1;10,10;.1,10;10,.1;.3,4;4,.3]'
  theta=eta(g.group);v=(eye(56)+diag(theta)-t.Cp)\t.B3;q=t.u0+t.Z*v;d=-v./sqrt(t.ds);f=recover(t,q,d);
  Kc=t.K-sparse((t.Bp./(1+theta)')*t.Bp');qc=scaled_solve(Kc,t.F);dc=-(t.P'*qc)./(t.ds.*(1+theta));fc=recover(t,qc,dc);
  A=[t.K,t.P;t.P',spdiags(t.ds.*(1+theta),0,56,56)];qa=scaled_solve(A,[t.F;zeros(56,3)]);fa=recover(t,qa(1:486,:),qa(487:end,:));
  qerr=max([qerr,relative(q,qc),relative(q,qa(1:486,:))]);ferr=max([ferr,relative(f,fc),relative(f,fa)]);
  ac=t.a0+t.h*v;ar=coefficients(t,fc);aerr=max(aerr,relative(ac,ar));val=ac*t.dirs';
  excess=max(excess,max([0;lo(:)-val(:);val(:)-hi(:)])/max(abs(val),[],'all'));
  beam=zeros(56,3);for p=1:56,beam(p,:)=reshape(f(t.ports(p,1),t.ports(p,2),:),1,3);end
  action=max(action,norm(beam+t.ds.*theta.*d,'fro')/max(norm(beam,'fro'),1e-30));
 end
end
a=linspace(-4e-10,4e-10,81)';cls=ones(81,1);cls(2:2:end)=3;beta=ones(81,1)*1.265;
for mn=0:1,for ch=1:2,kernelerr=max(kernelerr,relative(damage(k,a,cls,beta,ch,mn),dense_damage(k,a,cls,beta,ch,mn)));end,end
checks=struct('passed',max([qerr,ferr,aerr,action,excess,kernelerr])<1e-8,'displacement_relative',qerr,'force_relative',ferr,'coefficient_relative',aerr,'action_reaction_relative',action,'coefficient_enclosure_relative_excess',excess,'grouped_kernel_relative',kernelerr,'full_points',size(t.h,1),'port_count',56);
end

function t=build_tower(inputs,scenario)
t.inputs=inputs;t.scenario=scenario;t.p=jsondecode(fileread(fullfile(inputs,'model_parameters.json')));
n=readmatrix(fullfile(inputs,'nodes.csv'));t.nodes=n(:,2:4);t.mem=readtable(fullfile(inputs,'members.csv'));
t.nd=6*size(t.nodes,1);t.ne=height(t.mem);
fixed=reshape((6*(t.p.BaseNodes(:)-1)+(1:6))',[],1);
slave=reshape((6*(t.p.TopSlaveNodes(:)-1)+(1:6))',[],1);
indep=setdiff((1:t.nd)',[fixed;slave]);t.C=sparse(indep,1:numel(indep),1,t.nd,numel(indep));
md=6*(t.p.MasterNode-1)+(1:6);[~,cols]=ismember(md,indep);
for j=t.p.TopSlaveNodes(:)'
    r=t.nodes(j,:)-t.nodes(t.p.MasterNode,:);S=[0,-r(3),r(2);r(3),0,-r(1);-r(2),r(1),0];
    t.C(6*(j-1)+(1:6),cols)=[eye(3),-S;zeros(3),eye(3)];
end
t.elements=cell(t.ne,1);K=sparse(t.nd,t.nd);
for e=1:t.ne
    ni=t.mem.NodeI(e);nj=t.mem.NodeJ(e);v=t.nodes(nj,:)-t.nodes(ni,:);L=norm(v);ex=v/L;
    ref=[0,0,1];if abs(ex(3))>.95,ref=[1,0,0];end
    ey=cross(ref,ex);ey=ey/norm(ey);ez=cross(ex,ey);R=[ex;ey;ez];T=kron(eye(4),R);
    d=t.mem.D_mm(e);th=t.mem.T_mm(e);A=pi*th*(d-th);I=pi/64*(d^4-(d-2*th)^4);
    kl=frame_stiffness(t.p.E,t.p.G,A,I,L);ix=[6*(ni-1)+(1:6),6*(nj-1)+(1:6)];
    K(ix,ix)=K(ix,ix)+T'*kl*T;
    t.elements{e}=struct('ix',ix,'T',T,'k',kl,'A',A,'I',I,'W',2*I/d,'L',L);
end
t.Kfull=K;t.K=t.C'*K*t.C;t.F6=sparse(md,1:6,1,t.nd,6);t.Fr6=t.C'*t.F6;
t.q6=scaled_solve(t.K,t.Fr6);t.u6=t.C*t.q6;t.F=t.Fr6(:,4:6);t.u0=t.q6(:,4:6);
ports=zeros(0,3);
if strcmp(scenario,'single')
    ports=[t.p.SpringElementID,t.p.SpringLocalDOF,t.mem.NodeJ(t.p.SpringElementID)];
else
    for e=1:t.ne
        if t.mem.MemberClass(e)~=3,continue;end
        ni=t.mem.NodeI(e);nj=t.mem.NodeJ(e);
        if min(t.nodes([ni,nj],3))>=t.p.Hlattice_mm-1e-6,continue;end
        endj=norm(t.nodes(nj,1:2))>norm(t.nodes(ni,1:2));r=6*endj+6;
        if endj,ncol=nj;else,ncol=ni;end
        ports(end+1,:)=[e,r,ncol];
    end
    assert(size(ports,1)==56);[~,~,gi]=unique(t.nodes(ports(:,3),3));assert(all(accumarray(gi,1)==8));
end
t.ports=ports;t.nport=size(ports,1);P=zeros(size(t.K,1),t.nport);t.ds=zeros(t.nport,1);
for j=1:t.nport
    el=t.elements{ports(j,1)};r=ports(j,2);pg=zeros(t.nd,1);pg(el.ix)=el.T'*el.k(:,r);
    P(:,j)=t.C'*pg;t.ds(j)=el.k(r,r);
end
t.P=sparse(P);t.Bp=P./sqrt(t.ds)';t.Z=scaled_solve(t.K,t.Bp);Cp=t.Bp'*t.Z;Cp=(Cp+Cp')/2;
[t.Q,M]=eig(Cp,'vector');[t.mu,ord]=sort(M);t.Q=t.Q(:,ord);t.Cp=Cp;t.B3=t.Bp'*t.u0;t.QB=t.Q'*t.B3;
assert(max(t.mu)<1,'Release pole: theta domain is not admissible.');
t.f0=recover(t,t.u0,zeros(t.nport,3));hforces=recover(t,t.Z,-diag(1./sqrt(t.ds)));
t.a0=coefficients(t,t.f0);h=coefficients(t,hforces);t.h=h;t.hq=h*t.Q;t.hnorm=vecnorm(h,2,2);
phi=(0:1.25:358.75)';t.cls=repelem(t.mem.MemberClass,2*numel(phi));
t.beta=repelem(1.265*max(1,(t.mem.T_mm/25).^.25),2*numel(phi));
t.meta=[repelem((1:t.ne)',2*numel(phi)),repmat(repelem([1;2],numel(phi)),t.ne,1),repmat(phi,2*t.ne,1)];
angle=deg2rad((0:5:175)');t.dirs=[-sin(angle),cos(angle),zeros(36,1);0,0,1];
end
function k=frame_stiffness(E,G,A,I,L)
k=zeros(12);k([1,7],[1,7])=E*A/L*[1,-1;-1,1];k([4,10],[4,10])=2*G*I/L*[1,-1;-1,1];
a=12*E*I/L^3;b=6*E*I/L^2;c=4*E*I/L;d=2*E*I/L;
q=[a,b,-a,b;b,c,-b,d;-a,-b,a,-b;b,d,-b,c];k([2,6,8,12],[2,6,8,12])=q;
s=diag([1,-1,1,-1]);k([3,5,9,11],[3,5,9,11])=s*q*s;
end
function x=scaled_solve(K,F)
s=1./sqrt(diag(K));S=spdiags(s,0,numel(s),numel(s));A=S*K*S;
L=chol(A,'lower');x=S*(L'\(L\(S*F)));
end
function f=recover(t,q,delta)
u=t.C*q;f=zeros(t.ne,12,size(q,2));
for e=1:t.ne
    el=t.elements{e};v=el.T*u(el.ix,:);j=find(t.ports(:,1)==e);
    if ~isempty(j),assert(numel(j)==1);v(t.ports(j,2),:)=v(t.ports(j,2),:)+delta(j,:);end
    f(e,:,:)=reshape(el.k*v,1,12,size(q,2));
end
end
function a=coefficients(t,f)
phi=deg2rad((0:1.25:358.75)');np=numel(phi);nc=size(f,3);a=zeros(t.ne*2*np,nc);
for e=1:t.ne
    el=t.elements{e};
    for en=0:1
        ff=reshape(f(e,6*en+[1,5,6],:),3,nc);ix=(e-1)*2*np+en*np+(1:np);
        a(ix,:)=(2*en-1)*(ff(1,:)/el.A+sin(phi)*ff(2,:)/el.W-cos(phi)*ff(3,:)/el.W);
    end
end
end

function k=build_kernels(file)
T=readtable(file,'TextType','string');k.spec=cell(2,1);k.groups=cell(2,2);
names=["My","Mz"];
for ch=1:2
    sel=T.Channel==names(ch);a=[T.Mean_Nmm(sel),T.Range_Nmm(sel),T.Count(sel)];k.spec{ch}=a;
    for mn=0:1
        m=zeros(size(a,1),1);if mn,m=a(:,1);end
        um=unique(m);groups=cell(numel(um),1);
        for j=1:numel(um)
            ix=m==um(j);[r,~,gi]=unique(a(ix,2)/1e10);nn=accumarray(gi,a(ix,3));
            groups{j}=struct('m',um(j),'r',r,'lo',[0;cumsum(nn.*r.^5)],'hi',[flipud(cumsum(flipud(nn.*r.^3)));0]);
        end
        k.groups{ch,mn+1}=groups;
    end
end
end
function D=damage(k,a,cls,beta,ch,mn)
a=a(:);a1=ones(size(a))*10^11.261;a2=ones(size(a))*10^14.101;
a1(cls==1)=10^11.855;a2(cls==1)=10^15.091;knee=sqrt(a2./a1);fac=knee.^3./a1;
v=beta.*abs(a)*1e10./knee;D=zeros(size(a));gr=k.groups{ch,mn+1};
for j=1:numel(gr)
    g=gr{j};den=1-max(a*g.m/345,0);assert(all(den>0),'Correction pole in coefficient set.');
    z=v./den;threshold=1./z;ix=discretize(threshold,[-Inf;g.r;Inf]);
    D=D+fac.*(z.^5.*g.lo(ix)+z.^3.*g.hi(ix));
end
end
function D=dense_damage(k,a,cls,beta,ch,mn)
s=k.spec{ch};den=ones(numel(a),size(s,1));if mn,den=1-max(a*s(:,1)'/345,0);end
x=beta.*abs(a).*s(:,2)'./den;a1=ones(size(a))*10^11.261;a2=ones(size(a))*10^14.101;
a1(cls==1)=10^11.855;a2(cls==1)=10^15.091;low=x<sqrt(a2./a1);
z=x.^5./a2;other=x.^3./a1;z(~low)=other(~low);D=z*s(:,3);
end

function x=relative(a,b),x=norm(a(:)-b(:))/max(norm(b(:)),1e-30);end
function write_json(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(data,'PrettyPrint',true));
end
function hash=sha256_file(path)
fid=fopen(path,'rb');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));data=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(data);hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
