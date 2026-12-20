function result=critical_loads(layoutRoot,outputRoot,mode)
arguments
    layoutRoot (1,:) char
    outputRoot (1,:) char
    mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
assert(~isfolder(outputRoot),'Use an absent output folder.');
mkdir(outputRoot);
e=tower_fatigue_engine();
source=fileparts(which('tower_fatigue_engine'));
inp=fullfile(fileparts(source),'mechanical_study','inputs');
t=e.build_tower(inp,'family');
k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xy=t.nodes(t.ports(:,3),1:2);
names=["Xplus","Yplus","Xminus","Yminus"];
line=mod(round(atan2(xy(:,2),xy(:,1))*2/pi),4)+1;
L=readtable(fullfile(layoutRoot,'layouts.csv'),'TextType','string');
L=L(ismember(L.Class,["Low","Adjacent","Opposite"]),:);
if strcmp(mode,'smoke')
    L=L([find(L.Class=="Low",1),find(L.Class=="Adjacent",1),find(L.Class=="Opposite",1)],:);
end
rows=cell(0,14);tau=0.8;guard=1e-10;
for q=1:height(L)
    low=L.LowRatio(q);high=L.HighRatio(q);label=L.StiffLines(q);
    family=L.Class(q)=="Low";
    ratios=low*ones(56,1);
    if family
        kind="Uniform";
    else
        kind=L.Class(q);
        stiff=ismember(line,find(ismember(names,split(label,"+"))));
        assert(nnz(stiff)==28);ratios(stiff)=high;
    end
    V=(eye(56)+diag(ratios)-t.Cp)\t.B3;
    a=t.a0+t.h*V;
    [loadU,idx,phi,attained]=witness(e,t,k,a,L.CriticalLoad(q),tau,guard);
    loadL=loadU-4e-9;
    assert(attained>tau+guard && loadL>1 && loadU<1.2);
    [bound,visited,leaves,weight]=certify(e,t,k,a,low,high,family,loadL,tau-guard);
    assert(bound<tau && abs(weight-1)<1e-9);
    rows(end+1,:)={L.Scale(q),kind,label,low,high,loadL,loadU,bound,attained,idx,rad2deg(phi),visited,leaves,weight};
    fprintf('%s %s %s [%.12f, %.12f] margins %.4g %.4g cells %d\n',L.Scale(q),kind,label,loadL,loadU,tau-bound,attained-tau,visited)
end
T=cell2table(rows,'VariableNames',{'Scale','Class','StiffLines','LowRatio','HighRatio','LoadLower','LoadUpper','UpperAtLowerLoad','AttainedAtUpperLoad','EndIndex','PhiDegrees','Evaluated','Accepted','Coverage'});
writetable(T,fullfile(outputRoot,'critical_load_intervals.csv'));
scales=unique(T.Scale,'stable')';effects=cell(0,8);
for id=scales
    uniform=T(T.Scale==id&T.Class=="Uniform",:);
    assert(height(uniform)==1)
    for category=["Adjacent","Opposite"]
        v=T(T.Scale==id&T.Class==category,:);
        assert(~isempty(v));
        lower=min(v.LoadLower);upper=max(v.LoadUpper);
        effects(end+1,:)={id,category,uniform.LoadLower,uniform.LoadUpper,lower,upper,...
            100*(uniform.LoadLower/upper-1),100*(uniform.LoadUpper/lower-1)};
    end
end
E=cell2table(effects,'VariableNames',{'Scale','Class','UniformLower','UniformUpper','MixedLower','MixedUpper','ExcessPercentLower','ExcessPercentUpper'});
writetable(E,fullfile(outputRoot,'critical_load_effects.csv'));
if strcmp(mode,'formal'),assert(height(T)==21&&height(E)==6);end
result=struct('threshold',tau,'states',height(T),'max_width',max(T.LoadUpper-T.LoadLower),...
    'min_lower_margin',min(tau-T.UpperAtLowerLoad),'min_upper_margin',min(T.AttainedAtUpperLoad-tau),'max_coverage_error',max(abs(T.Coverage-1)));
end

function [upper,idx,phi,value]=witness(e,t,k,a,guess,tau,guard)
d=e.damage(k,guess*hypot(a(:,1),a(:,2)),t.cls,t.beta,1,false)+e.damage(k,guess*a(:,3),t.cls,t.beta,2,false);
[~,ix]=max(d);idx=ceil(ix/288);i=1+(idx-1)*288;
m=(a(i,:)+a(i+144,:))/2;
c=(a(i,:)-a(i+144,:))/2;
s=(a(i+72,:)-a(i+216,:))/2;
h=@(v)m+c.*cos(v)+s.*sin(v);
at=@(v,z)point(e,k,h(v),t.cls(ix),t.beta(ix),z);
mid=deg2rad(t.meta(ix,3));step=deg2rad(1.25);
phi=fminbnd(@(p)-at(p,guess),mid-step,mid+step,optimset('TolX',1e-12,'Display','off'));
lo=1;upper=1.2;
assert(at(phi,lo)<tau&&at(phi,upper)>tau+2*guard);
for j=1:44
    v=(lo+upper)/2;
    if at(phi,v)>tau+2*guard,upper=v;else,lo=v;end
end
value=at(phi,upper);
v=h(phi)*upper;
y=e.dense_damage(k,hypot(v(1),v(2)),t.cls(ix),t.beta(ix),1,false);
z=e.dense_damage(k,v(3),t.cls(ix),t.beta(ix),2,false);
assert(abs(value-(y+z))<1e-11)
end

function d=point(e,k,v,cls,beta,z)
d=e.damage(k,z*hypot(v(1),v(2)),cls,beta,1,false)+e.damage(k,z*v(3),cls,beta,2,false);
end
function [upper,visits,leaves,coverage]=certify(e,t,k,a,lo,hi,family,lambda,limit)
evaluate=@(y,z,cls,beta)e.damage(k,lambda*y,cls,beta,1,false)+e.damage(k,lambda*z,cls,beta,2,false);
[upper,visits,leaves,coverage]=cover_ends(t,a,lo,hi,family,evaluate,limit);
end
