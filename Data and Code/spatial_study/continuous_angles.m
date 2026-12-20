function summary=continuous_angles(outputRoot,mode,domain)
arguments
 outputRoot (1,:) char
 mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
 domain (1,:) char {mustBeMember(domain,{'design','extended'})}='design'
end
lo=.1;hi=10;load=1.0762;
if strcmp(domain,'extended'),lo=.048;load=1.0760;end
assert(~isfolder(outputRoot),'Choose a new output folder.');mkdir(outputRoot);
inputRoot=fullfile(fileparts(fileparts(mfilename('fullpath'))),'mechanical_study','inputs');
eng=tower_fatigue_engine();t=eng.build_tower(inputRoot,'family');k=eng.build_kernels(fullfile(inputRoot,'spectra_bins.csv'));
n=2*t.ne;ii=1+288*(0:n-1)';ij=ii+72;ik=ii+144;im=ii+216;
g.a0=(t.a0(ii,:)+t.a0(ik,:))/2;g.ax=(t.a0(ii,:)-t.a0(ik,:))/2;g.ay=(t.a0(ij,:)-t.a0(im,:))/2;
g.h0=(t.hq(ii,:)+t.hq(ik,:))/2;g.hx=(t.hq(ii,:)-t.hq(ik,:))/2;g.hy=(t.hq(ij,:)-t.hq(im,:))/2;
g.b=t.QB;g.mu=t.mu';g.cls=t.cls(ii);g.beta=t.beta(ii);
g.second=hypot(abs(g.ax)+(abs(g.hx)./(1+lo-g.mu))*abs(g.b),abs(g.ay)+(abs(g.hy)./(1+lo-g.mu))*abs(g.b));
g.second=g.second*(1+1e-12)+1e-24;
phi=deg2rad(t.meta(:,3));id=ceil((1:size(t.meta,1))'/288);
V=1./(2-g.mu').*g.b;
a=t.a0+t.hq*V;f0=g.a0+g.h0*V;fx=g.ax+g.hx*V;fy=g.ay+g.hy*V;
check=f0(id,:)+cos(phi).*fx(id,:)+sin(phi).*fy(id,:);
assert(eng.relative(a,check)<1e-12)
v=1./(1+lo-g.mu').*g.b;coef=t.a0+t.hq*v;
witness=max(eng.target_damage(k,load*coef,t.cls,t.beta,false));
tol=min(.8-1e-9,witness+5e-5);
segments=72;if strcmp(mode,'smoke'),segments=36;end
m=n*segments;id=repelem((1:n)',segments);a=repmat((0:segments-1)'*(2*pi/segments),n,1);b=a+2*pi/segments;
q=1/(1+hi);u=1/(1+lo);
boxes=[id,a,b,q*ones(m,1),u*ones(m,1)];history={};bound=-Inf;weight=0;visits=0;leaves=0;
for level=0:24
 m=size(boxes,1);U=zeros(m,1);visits=visits+m;
 for first=1:4096:m
  j=first:min(first+4095,m);V=boxes(j,:);r=V(:,1);
  vl=V(:,4)./(1-V(:,4).*g.mu);vu=V(:,5)./(1-V(:,5).*g.mu);
  cv=(vl+vu)/2;rv=(vu-vl)/2;
  l=magnitudes(g,r,V(:,2),cv,rv);h=magnitudes(g,r,V(:,3),cv,rv);
  rem=(V(:,3)-V(:,2)).^2/8.*g.second(r,:);
  y=max(hypot(l(:,1),l(:,2)),hypot(h(:,1),h(:,2)))+hypot(rem(:,1),rem(:,2));
  z=max(l(:,3),h(:,3))+rem(:,3);
  U(j)=eng.damage(k,load*y,g.cls(r),g.beta(r),1,false)+eng.damage(k,load*z,g.cls(r),g.beta(r),2,false);
 end
 assert(all(isfinite(U))&&all(U>=0));
 done=U<=tol;
 if any(done)
  bound=max(bound,max(U(done)));leaves=leaves+nnz(done);
  weight=weight+sum((boxes(done,3)-boxes(done,2)).*(boxes(done,5)-boxes(done,4)));
 end
 active=boxes(~done,:);
 history(end+1,:)={level,m,nnz(done),size(active,1),max(U),bound};
 fprintf('Angular level %d cells %d unresolved %d largest discarded %.12g\n',level,m,size(active,1),bound)
 if isempty(active)||strcmp(mode,'smoke'),break;end
 assert(size(active,1)<250000,'Refine in smaller batches');
 mid=(active(:,2)+active(:,3))/2;cmid=(active(:,4)+active(:,5))/2;
 lo1=active;hi1=active;lo1(:,3)=mid;hi1(:,2)=mid;
 a1=[lo1;hi1];b1=a1;a1(:,5)=[cmid;cmid];b1(:,4)=[cmid;cmid];boxes=[a1;b1];
end
coverage=weight/(n*2*pi*(u-q));
if strcmp(mode,'formal')
 assert(isempty(active)&&abs(coverage-1)<1e-10&&bound<=tol)
 assert(witness<=bound&&witness>0&&bound-witness<=5e-5);
else
 witness=NaN;
end
T=cell2table(history,'VariableNames',{'Level','Evaluated','Accepted','Remaining','MaxActiveBound','GlobalAcceptedBound'});
writetable(T,fullfile(outputRoot,'angle_enclosures.csv'));
summary=struct('mode',mode,'domain',domain,'lo',lo,'hi',hi,'load',load,'threshold',.8,'coverage',coverage,'upper',bound,'witness',witness,'visited',visits,'leaves',leaves,'remaining',size(active,1));
eng.write_json(fullfile(outputRoot,'angle_summary.json'),summary);
end

function v=magnitudes(g,id,phi,c,r)
co=cos(phi);si=sin(phi);
a=g.a0(id,:)+co.*g.ax(id,:)+si.*g.ay(id,:);
h=g.h0(id,:)+co.*g.hx(id,:)+si.*g.hy(id,:);
v=abs(a+(h.*c)*g.b)+(abs(h).*r)*abs(g.b);
v=v+1e-12*max(v,[],2)+1e-24;
end
