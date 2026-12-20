function result=range_order(crossingRoot,outputRoot,mode)
arguments
    crossingRoot (1,:) char
    outputRoot (1,:) char
    mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
assert(~isfolder(outputRoot),'Specify an unused output directory.');mkdir(outputRoot);
e=tower_fatigue_engine();
inp=fullfile(fileparts(fileparts(which('tower_fatigue_engine'))),'mechanical_study','inputs');
t=e.build_tower(inp,'family');
k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xy=t.nodes(t.ports(:,3),1:2);
line=mod(round(atan2(xy(:,2),xy(:,1))*2/pi),4)+1;
assert(isequal(accumarray(line,1),14*ones(4,1)))
T=readtable(fullfile(crossingRoot,'critical_load_intervals.csv'),'TextType','string');
if strcmp(mode,'smoke')
    T=T([find(T.Class=="Uniform",1),find(T.Class=="Opposite",1),find(T.Class=="Adjacent",1)],:);
end
g1=k.groups{1,1}{1};g2=k.groups{2,1}{1};
assert(numel(g1.r)==94 && numel(g2.r)==80 && all([g1.r;g2.r]>0))
check_curves(k,g1,g2);
outs=cell(0,13);profiles=cell(0,5);
smaller=["Uniform","Opposite"];larger=["Opposite","Adjacent"];targets=[2e-4,2e-5];
scales=unique(T.Scale,'stable')';guard=1e-10;abscissa=(0:200)'/200;probes=abscissa./(1-abscissa);
for tag=scales
    for u=1:2
        high=T(T.Scale==tag & T.Class==larger(u),:);
        low=T(T.Scale==tag & T.Class==smaller(u),:);
        if strcmp(mode,'formal')
            assert(height(high)==2*u && height(low)==u)
        end
        W=zeros(height(high),2);
        for m=1:height(high)
            a=solution(t,line,high(m,:));
            ix=1+288*(high.EndIndex(m)-1);
            assert(t.cls(ix)==2)
            p=deg2rad(high.PhiDegrees(m));
            v0=(a(ix,:)+a(ix+144,:))/2;
            v=v0+(a(ix,:)-v0)*cos(p)+(a(ix+72,:)-v0)*sin(p);
            W(m,:)=t.beta(ix)*[hypot(v(1),v(2)),abs(v(3))];
        end
        w=min(W,[],1)*(1-1e-11);assert(all(w>0))
        test=@(y,z,kind,b)curve_test(g1,g2,w,b.*y,b.*z,kind);
        profile=inf(numel(probes),1);
        for m=1:height(low)
            cfg=low(m,:);family=cfg.Class=="Uniform";
            a=solution(t,line,cfg);
            [bound,visits,leaves,fraction,cells]=cover_ends(t,a,cfg.LowRatio,cfg.HighRatio,family,test,1/(1+targets(u))-guard);
            assert(0<bound&&bound<1/(1+targets(u)) && abs(fraction-1)<1e-9 && size(cells,1)==leaves)
            gap=1/bound-1;
            [~,i]=max(cells(:,8));extreme=cells(i,:);
            outs(end+1,:)={tag,smaller(u),cfg.StiffLines,larger(u),targets(u),gap,w(1),w(2),visits,leaves,fraction,extreme(1),size(W,1)};
            fprintf('%s %s %s to %s floor %.12g cells %d\n',tag,cfg.StiffLines,smaller(u),larger(u),gap,visits);
            if strcmp(mode,'formal')
                z=sample_gaps(e,t,k,probes,w,cells);
                assert(all(z>=gap-1e-10))
                profile=min(profile,z);
            end
        end
        if strcmp(mode,'formal')
            for m=1:numel(probes)
                profiles(end+1,:)={tag,smaller(u),larger(u),abscissa(m),profile(m)};
            end
        end
    end
end
U=cell2table(outs,'VariableNames',{'Scale','UpperClass','StiffLines','LowerClass','Target','LowerRatioExcess','ScaledY','ScaledZ','Evaluated','Accepted','Coverage','TightestEnd','WitnessCount'});
writetable(U,fullfile(outputRoot,'order_bounds.csv'));
if strcmp(mode,'formal')
    P=cell2table(profiles,'VariableNames',{'Scale','UpperClass','LowerClass','TransformedLoad','LowerRatioExcess'});
    assert(height(P)==1206 && height(U)==9);
    writetable(P,fullfile(outputRoot,'order_profiles.csv'));
end
result=struct('domains',height(U),'kinks_per_cell',numel(g1.r)+numel(g2.r),...
    'worst_coverage_error',max(abs(U.Coverage-1)),'min_excess_over_target',min(U.LowerRatioExcess-U.Target));
end

function a=solution(t,line,cfg)
ratios=cfg.LowRatio*ones(56,1);
if cfg.Class~="Uniform"
    names=["Xplus","Yplus","Xminus","Yminus"];
    h=ismember(line,find(ismember(names,split(cfg.StiffLines,"+"))));
    assert(nnz(h)==28);ratios(h)=cfg.HighRatio;
end
a=t.a0+t.h*((eye(56)+diag(ratios)-t.Cp)\t.B3);
end

function q=curve_test(g1,g2,w,y,z,kind)
a1=ones(size(y))*10^11.261;a2=ones(size(y))*10^14.101;
a1(kind==1)=10^11.855;a2(kind==1)=10^15.091;
knee=sqrt(a2./a1);weight=knee.^3./a1;
k0=sqrt(10^14.101/10^11.261);w0=k0^3/10^11.261;
cy=1e10*y./knee;cz=1e10*z./knee;w=1e10*w/k0;
assert(all(cy>0 & cz>0))
q=zeros(size(y));
for i=1:512:numel(y)
    ix=i:min(i+511,numel(y));
    v=[cy(ix)*g1.r',cz(ix)*g2.r'];s=1./v.^2;
    upper=weight(ix).*(piece(g1,cy(ix),v,s)+piece(g2,cz(ix),v,s));
    lower=w0*(piece(g1,w(1),v,s)+piece(g2,w(2),v,s));
    q(ix)=max(upper./lower,[],2);
end
end

function f=piece(g,c,v,s)
ix=discretize(v./c,[-Inf;g.r;Inf]);
f=c.^3.*reshape(g.hi(ix),size(v))+s.*c.^5.*reshape(g.lo(ix),size(v));
end

function gap=sample_gaps(e,t,k,load,w,cells)
id=288*(cells(:,1)-1)+1;kind=t.cls(id);
pairs=t.beta(id).*cells(:,6:7);
use=false(size(id));
for c=[1 2]
    ids=find(kind==c);if isempty(ids),continue;end
    [v,j]=sortrows(pairs(ids,:),[-1 -2]);
    keep=v(:,2)>[-inf;cummax(v(1:end-1,2))];
    use(ids(j(keep)))=true;
end
B=pairs(use,:);cls=kind(use);one=ones(size(cls));gap=zeros(size(load));
assert(load(1)==0 && isinf(load(end)))
ref=zeros(size(load));mid=load(2:end-1);
ref(2:end-1)=e.damage(k,w(1)*mid,2*ones(size(mid)),ones(size(mid)),1,false)+...
    e.damage(k,w(2)*mid,2*ones(size(mid)),ones(size(mid)),2,false);
for p=[5 3]
    if p==5
        id0=1;ac=10^15.091;ab=10^14.101;
    else
        id0=numel(load);ac=10^11.855;ab=10^11.261;
    end
    moment=zeros(2,1);
    for ch=1:2
        moment(ch)=sum(k.spec{ch}(:,2).^p.*k.spec{ch}(:,3));
    end
    value=B.^p*moment;value(cls==1)=value(cls==1)*ab/ac;
    gap(id0)=(w.^p*moment)/max(value)-1;
end
for j=2:numel(load)-1
    val=e.damage(k,load(j)*B(:,1),cls,one,1,false)+e.damage(k,load(j)*B(:,2),cls,one,2,false);
    gap(j)=ref(j)/max(val)-1;
end
end

function check_curves(k,g1,g2)
s=[0,1/6,1,2,3];a=min(1.5*s,.25)+min(.5*s,1);b=min(s,1);
assert(a(2)>b(2)&&a(3)==.75&&a(3)<b(3)&&a(5)>b(5))
for c=[1 2]
    if c==1,a1=10^11.855;a2=10^15.091;else,a1=10^11.261;a2=10^14.101;end
    knee=sqrt(a2/a1);
    for ch=[1 2]
        if ch==1,g=g1;else,g=g2;end
        r=k.spec{ch}(:,2);n=k.spec{ch}(:,3);z=(1.2+ch)*1e-10;
        v=1e10*z/knee*g.r';s=1./v.^2;
        exact=n'*min((r*z).^3/a1,(r*z).^5/a2.*s);
        fast=knee^3/a1*piece(g,1e10*z/knee,v,s);
        assert(max(abs(fast./exact-1))<1e-11)
    end
end
end
