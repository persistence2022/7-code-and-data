function report=pair_exchange(outputRoot)
assert(~isfolder(outputRoot),'Choose a new folder.');mkdir(outputRoot);
inp=fullfile(fileparts(fileparts(mfilename('fullpath'))),'mechanical_study','inputs');
e=tower_fatigue_engine();t=e.build_tower(inp,'family');k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xy=t.nodes(t.ports(:,3),1:2);
line=mod(round(atan2(xy(:,2),xy(:,1))*2/pi),4)+1;
rows={};lam=1.0756;labels=["Xplus","Yplus","Xminus","Yminus"];
for j=nchoosek(1:4,2)'
 stiff=ismember(line,j);theta=.1+9.9*double(stiff);
 assert(nnz(stiff)==28&&abs(t.ds'*theta/sum(t.ds)-5.05)<1e-11)
 V=(eye(56)+diag(theta)-t.Cp)\t.B3;
 a=(t.a0+t.h*V)*lam;
 target=e.target_damage(k,a,t.cls,t.beta,false);
 sampled=max(target);
 [LB,UB,remaining,evals]=circumferential(e,t,k,a);
 assert(LB+1e-11>=sampled&&UB>=LB&&remaining==0)
 kind="Adjacent";if diff(j)==2,kind="Opposite";end
 rows(end+1,:)={kind,join(labels(j),"+"),lam,sampled,LB,UB,evals,remaining};
end
T=cell2table(rows,'VariableNames',{'Class','StiffLines','Load','Sampled','Attained','Upper','AngularIntervals','Remaining'});
writetable(T,fullfile(outputRoot,'exchange.csv'));
report=struct('load',lam,'threshold',.8,'min_adjacent',min(T.Sampled(T.Class=="Adjacent")),'max_opposite_bound',max(T.Upper(T.Class=="Opposite")),'layouts',height(T));
e.write_json(fullfile(outputRoot,'exchange_summary.json'),report);
end

function [low,upper,remaining,visited]=circumferential(e,t,k,a)
r0=(1:288:size(a,1))';cls=t.cls(r0);beta=t.beta(r0);
A=(a(r0,:)+a(r0+144,:))/2;B=(a(r0,:)-a(r0+144,:))/2;C=(a(r0+72,:)-a(r0+216,:))/2;
H=hypot(B,C);
id=repelem((1:numel(r0))',288);
x1=repmat(deg2rad((0:1.25:358.75)'),numel(r0),1);x2=x1+deg2rad(1.25);
low=0;upper=0;visited=0;
for level=0:22
 visited=visited+numel(id);
 l=A(id,:)+B(id,:).*cos(x1)+C(id,:).*sin(x1);
 u=A(id,:)+B(id,:).*cos(x2)+C(id,:).*sin(x2);
 err=H(id,:).*((x2-x1).^2/8)+1e-22;
 y1=hypot(l(:,1),l(:,2));y2=hypot(u(:,1),u(:,2));
 z1=abs(l(:,3));z2=abs(u(:,3));
 vv=@(y,z)e.damage(k,y,cls(id),beta(id),1,false)+e.damage(k,z,cls(id),beta(id),2,false);
 low=max([low;vv(y1,z1);vv(y2,z2)]);
 U=vv(max(y1,y2)+hypot(err(:,1),err(:,2)),max(z1,z2)+err(:,3));
 assert(all(isfinite(U)))
 done=U<=low+1e-7;
 if any(done),upper=max(upper,max(U(done)));end
 remaining=nnz(~done);
 if ~remaining,break;end
 id=repmat(id(~done),2,1);l=x1(~done);r=x2(~done);c=(l+r)/2;x1=[l;c];x2=[c;r];
end
assert(upper<=low+1.001e-7);
end
