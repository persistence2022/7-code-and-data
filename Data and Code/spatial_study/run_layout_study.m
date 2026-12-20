function summary=run_layout_study(outputRoot,mode)
arguments
 outputRoot (1,:) char
 mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
assert(~isfolder(outputRoot),'Choose a new output folder.');mkdir(outputRoot);
base=fileparts(fileparts(mfilename('fullpath')));
inp=fullfile(base,'mechanical_study','inputs');e=tower_fatigue_engine();
t=e.build_tower(inp,'family');k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xyz=t.nodes(t.ports(:,3),:);lines=mod(round(atan2(xyz(:,2),xyz(:,1))*2/pi),4)+1;
assert(all(ismember(lines,1:4))&&all(accumarray(lines,1)==14));
assert(isequal(xyz(:,1)+xyz(:,2)<0,lines>=3)&&max(t.ds)/min(t.ds)-1<1e-12);
assert(all(accumarray([lines,round((xyz(:,3)-5850)/11700)+1],1)==2,'all'));
p=readtable(fullfile(base,'connection_mapping','inputs','port_matrices.csv'),'TextType','string');
pairs=[.1,10;chord(p,'A24',t.ds(1));chord(p,'A20MATCH',t.ds(1))];
sets=["Design","A24","A20MATCH"]; names=["Xplus","Yplus","Xminus","Yminus"];
combs=nchoosek(1:4,2);N=sum(t.ds);tau=.8;
layouts={};slopes={};uniform={};control={};
if strcmp(mode,'formal'),ncases=3;else,ncases=1;end
for f=1:ncases
 pair=pairs(f,:);mu=mean(pair);ids=1:9;
 if strcmp(mode,'smoke'),ids=[1 3 4 5];end
 for m=ids
  if m<=3
   lev=[pair,mu];theta=repmat(lev(m),56,1);
   kinds=["Low","High","Mean"];class=kinds(m);label="uniform";
  else
   loc=combs(m-3,:);hard=ismember(lines,loc);assert(nnz(hard)==28)
   theta=pair(1)+diff(pair).*double(hard);
   assert(abs(dot(theta,t.ds)/N-mu)<1e-12*mu)
   class="Adjacent";if diff(loc)==2,class="Opposite";end
   label=join(names(loc),"+");
  end
  V=(eye(56)+diag(theta)-t.Cp)\t.B3;
  a=t.a0+t.h*V;
  rpt=crossing(e,k,a,t.cls,t.beta,t.meta,tau,5);
  layouts(end+1,:)={sets(f),class,label,pair(1),pair(2),dot(theta,t.ds)/N,rpt.J,rpt.check,rpt.left,rpt.right,rpt.cross,rpt.ties,rpt.active,rpt.sweep};
  if f==1&&ismember(m,[1,2,3,4,5])&&strcmp(mode,'formal')
   forces=e.recover(t,t.u0+t.Z*V,-V./sqrt(t.ds));
   assert(e.relative(a,e.coefficients(t,forces))<1e-10)
   for steps=[1.25,5;.625,2.5;.3125,1.25;.3125,0]'
    [ar,cls,beta,meta]=fine(t,forces,steps(1));
    ref=crossing(e,k,ar,cls,beta,meta,tau,steps(2));
    control(end+1,:)={class,label,steps(1),steps(2),numel(cls),ref.J,ref.check,ref.cross,ref.ties};
   end
  end
 end
 for hard=[1,2;1,3]'
  signvec=2*double(ismember(lines,hard))-1;tag="Adjacent";if diff(hard)==2,tag="Opposite";end
  result=directional(e,t,k,mu,signvec);
  for j=1:numel(result.steps)
   slopes(end+1,:)={sets(f),tag,mu,result.steps(j),result.J0,result.active,result.left,result.right,result.fdleft(j),result.fdright(j),result.centralLeft(j),result.centralRight(j),result.nearest};
  end
 end
 if strcmp(mode,'formal'),levels=[1 4 16 64 256];else,levels=[4];end
 for n=levels
  [lo,hi,keep,retained,value,flags]=family(e,t,k,pair,n,tau);
  uniform(end+1,:)={sets(f),n,pair(1),pair(2),keep,retained,lo,hi,value(1),value(2),value(3),flags};
  fprintf('%s %d points %d uniform safe multiplier %.12f bound at 1.076 %.12f\n',sets(f),n,keep,lo,value(2));
 end
end
L=cell2table(layouts,'VariableNames',{'Scale','Class','StiffLines','LowRatio','HighRatio','MeanRatio','JUnit','J10760','J10757','J10762','CriticalLoad','TiedMembers','RetainedPoints','GridPasses'});
S=cell2table(slopes,'VariableNames',{'Scale','Class','MeanRatio','ContrastStep','JUnit','ActiveBranches','LeftSlope','RightSlope','LeftQuotient','RightQuotient','CentralMin','CentralMax','NearestRelativeKnee'});
U=cell2table(uniform,'VariableNames',{'Scale','Segments','MinRatio','MaxRatio','InitialPoints','RetainedRows','SafeLower','SafeUpper','Upper10757','Upper10760','Upper10762','MonotoneFraction'});
if strcmp(mode,'formal')
 for f=sets
  for typ=["Adjacent","Opposite"]
   r=L(L.Scale==f&L.Class==typ,:);
   assert(height(r)==(2+2*(typ=="Adjacent"))&&range_safe(r.JUnit)<1e-8&&range_safe(r.CriticalLoad)<1e-8)
  end
  assert(all(U.SafeLower(U.Scale==f)<=L.CriticalLoad(L.Scale==f&L.Class=="Low")+1e-10));
 end
 T=cell2table(control,'VariableNames',{'Class','StiffLines','PhiStep','DirectionStep','MaterialPoints','JUnit','J10760','CriticalLoad','TiedMembers'});
 writetable(T,fullfile(outputRoot,'angle_check.csv'));
end
writetable(L,fullfile(outputRoot,'layouts.csv'));writetable(S,fullfile(outputRoot,'contrast.csv'));writetable(U,fullfile(outputRoot,'uniform_bounds.csv'));
summary=struct('status','PASS','mode',mode,'layouts',height(L),'threshold',tau,'uniform_bounds',height(U),'slopes',height(S),'grids',size(control,1),'spring_reference',mean(t.ds));
e.write_json(fullfile(outputRoot,'summary.json'),summary);
end

function s=range_safe(x)
s=max(x)-min(x);
end
function ratios=chord(p,tag,d)
r=p(p.Family==tag&p.Matrix=="central_half",:);assert(height(r)==36);
K=zeros(6);K(sub2ind([6,6],r.OutputComponent,r.InputComponent))=r.K_Nmm;
b=[1:4 6];hi=K(5,5);lo=hi-K(5,b)*(K(b,b)\K(b,5));
ratios=[lo hi]/d;assert(hi>lo&&lo>0);
end

function pt=crossing(e,k,a,cls,beta,meta,tau,step)
ay=hypot(a(:,1),a(:,2));az=a(:,3);
if step>0
 step=deg2rad(step);v=atan2(-a(:,1),a(:,2));ay=ay.*cos(v-round(v/step)*step);
end
J=range_sum(e,k,ay,az,cls,beta,1);
pt.J=max(J);pt.ties=join(string(unique(meta(J>=pt.J*(1-1e-10),1)))',',');
keep=range_sum(e,k,ay,az,cls,beta,1.2)>=tau-1e-12;
pt.active=nnz(keep);assert(any(keep)&&pt.J<tau);
ay=ay(keep);az=az(keep);cls=cls(keep);beta=beta(keep);
fun=@(x)max(range_sum(e,k,ay,az,cls,beta,x));
[low,high]=bisect(fun,1,1.2,tau);
pt.cross=(low+high)/2;
pt.left=fun(1.0757);pt.check=fun(1.0760);pt.right=fun(1.0762);
pt.sweep=sum((1:.005:1.2)<=pt.cross);
assert(pt.left>tau*(1.0762/1.2)^3);
assert(abs(fun(pt.cross)-tau)<1e-10);
end
function D=range_sum(e,k,ay,az,cls,beta,x)
D=e.damage(k,x*ay,cls,beta,1,false)+e.damage(k,x*az,cls,beta,2,false);
end
function [l,u]=bisect(fun,l,u,tau)
assert(fun(l)<=tau&&fun(u)>tau);
for j=1:42
 mid=(l+u)/2;
 if fun(mid)<=tau,l=mid;else,u=mid;end
end
end

function [a,cls,beta,meta]=fine(t,f,step)
phi=deg2rad((0:step:360-step)');np=numel(phi);a=zeros(t.ne*2*np,3);
for member=1:t.ne
 el=t.elements{member};
 for en=0:1
  ff=reshape(f(member,6*en+[1,5,6],:),3,3);ix=(member-1)*2*np+en*np+(1:np);
  a(ix,:)=(2*en-1)*(ff(1,:)/el.A+sin(phi)*ff(2,:)/el.W-cos(phi)*ff(3,:)/el.W);
 end
end
cls=repelem(t.mem.MemberClass,2*np);beta=repelem(1.265*max(1,(t.mem.T_mm/25).^.25),2*np);
meta=repelem((1:t.ne)',2*np);
end
function res=directional(e,t,k,mu,s)
A=(1+mu)*eye(56)-t.Cp;V=A\t.B3;
a=t.a0+t.h*V;da=-t.h*(A\(s.*V));
d=e.target_damage(k,a,t.cls,t.beta,false);res.J0=max(d);
ix=find(d>=res.J0*(1-1e-10));v=a(ix,:)*t.dirs(1:36,:)';dv=da(ix,:)*t.dirs(1:36,:)';
[i,j]=find(abs(v)>=max(abs(v),[],2)*(1-1e-10));z=ix(i);ij=sub2ind(size(v),i,j);
y=v(ij);dy=dv(ij);w=a(z,3);dw=da(z,3);dirs=t.dirs(j,:);
[s1,r1]=branch(k.spec{1},t.cls(z),t.beta(z),y,dy);
[s2,r2]=branch(k.spec{2},t.cls(z),t.beta(z),w,dw);
g=s1+s2;res.left=min(g);res.right=max(g);res.nearest=min(r1,r2);res.active=numel(g);
res.steps=[1e-3,1e-4,1e-5,1e-6]*mu;
for j=1:numel(res.steps)
 h=res.steps(j);v=t.a0+t.h*((A+h*diag(s))\t.B3);w=t.a0+t.h*((A-h*diag(s))\t.B3);
 p=max(e.target_damage(k,v,t.cls,t.beta,false));q=max(e.target_damage(k,w,t.cls,t.beta,false));
 res.fdright(j)=(p-res.J0)/h;res.fdleft(j)=(res.J0-q)/h;
 dv=range_sum(e,k,sum(v(z,:).*dirs,2),v(z,3),t.cls(z),t.beta(z),1);
 dw=range_sum(e,k,sum(w(z,:).*dirs,2),w(z,3),t.cls(z),t.beta(z),1);
 fd=(dv-dw)/(2*h);res.centralLeft(j)=min(fd);res.centralRight(j)=max(fd);
end
assert(res.nearest>1e-10&&abs(res.left+res.right)<1e-10)
fprintf('Slopes %.10g %.10g, quotient discrepancies %.4g %.4g, central discrepancies %.4g %.4g\n',res.left,res.right,res.fdleft(end)-res.left,res.fdright(end)-res.right,res.centralLeft(2)-res.left,res.centralRight(2)-res.right);
assert(abs(res.centralLeft(2)-res.left)<2e-7&&abs(res.centralRight(2)-res.right)<2e-7);
end
function [g,dist]=branch(spec,cls,beta,a,da)
A1=10.^((cls==1)*11.855+(cls~=1)*11.261);A2=10.^((cls==1)*15.091+(cls~=1)*14.101);
knee=sqrt(A2./A1);x=beta.*abs(a)*spec(:,2)';below=x<knee;
s=x.^5./A2;v=x.^3./A1;s(~below)=v(~below);
g=(s.*(3+2*below))*spec(:,3);
m=a~=0;g(m)=g(m).*da(m)./a(m);g(~m)=0;
dist=min(abs(x./knee-1),[],'all');
end

function [low,high,keep,retained,test,mfrac]=family(e,t,k,pair,n,tau)
b=t.QB*t.dirs';a=t.a0*t.dirs';h=t.hq;
[y,z]=box(a,h,t.mu,b,pair(1),pair(2));
take=range_sum(e,k,y,z,t.cls,t.beta,1.08)>=tau-1e-12;
keep=nnz(take);assert(keep>0);
a=a(take,:);h=h(take,:);cls=t.cls(take);beta=t.beta(take);
seg=linspace(pair(1),pair(2),n+1);list=cell(n,1);nmon=0;
for j=1:n
 [y,z,number]=box(a,h,t.mu,b,seg(j),seg(j+1));nmon=nmon+number;
 sel=range_sum(e,k,y,z,cls,beta,1.08)>=tau-1e-12;
 list{j}=[y(sel),z(sel),cls(sel),beta(sel)];
end
mfrac=nmon/(n*size(a,1)*size(a,2));w=vertcat(list{:});retained=size(w,1);assert(retained>0);
val=@(x)max(range_sum(e,k,w(:,1),w(:,2),w(:,3),w(:,4),x));
[low,high]=bisect(val,1,1.08,tau);
test=[val(1.0757),val(1.0760),val(1.0762)];
assert(all(test>tau*([1.0757,1.0760,1.0762]/1.08).^3));
end

function [y,z,count]=box(a,h,mu,b,l,u)
v=1./(1+l-mu);w=1./(1+u-mu);assert(all(w>0));
av=a+h*(v.*b);aw=a+h*(w.*b);
r=0.5*sqrt((h.^2)*(v-w))*sqrt(sum((v-w).*(b.^2),1));
cc=(av+aw)/2;
dr=0.5*sqrt((h.^2)*(v.^2-w.^2))*sqrt(sum((v.^2-w.^2).*(b.^2),1));
dc=-h*((v.^2+w.^2).*b/2);
tol=1e-12*max(abs(dc)+dr,[],2)+1e-24;
mon=abs(dc)>dr+tol;count=nnz(mon);
mx=abs(cc)+r;
ends=max(abs(av),abs(aw));mx(mon)=ends(mon);
mx=mx+1e-12*max(mx,[],2)+1e-24;
y=max(mx(:,1:36),[],2);z=mx(:,37);
end
