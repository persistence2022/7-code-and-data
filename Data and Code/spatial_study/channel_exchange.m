function summary=channel_exchange(layoutRoot,outputRoot,mode)
arguments
    layoutRoot (1,:) char
    outputRoot (1,:) char
    mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
if ~isfolder(outputRoot),mkdir(outputRoot);end
file=fullfile(outputRoot,'channel_exchange.csv');
assert(~isfile(file),'Use a new destination.')
root=fileparts(fileparts(mfilename('fullpath')));
inp=fullfile(root,'mechanical_study','inputs');
e=tower_fatigue_engine();t=e.build_tower(inp,'family');k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xy=t.nodes(t.ports(:,3),1:2);
line=mod(round(atan2(xy(:,2),xy(:,1))*2/pi),4)+1;
names=["Xplus","Yplus","Xminus","Yminus"];
L=readtable(fullfile(layoutRoot,'layouts.csv'),'TextType','string');
L=L(ismember(L.Class,["Adjacent","Opposite"]),:);
if strcmp(mode,'smoke')
    L=L([find(L.Class=="Adjacent",1),find(L.Class=="Opposite",1)],:);
end
loadLevel=1.0756;tolerance=1e-10;
peaks=cell(height(L),1);maxZ=zeros(height(L),1);
for j=1:height(L)
    stiff=ismember(line,find(ismember(names,split(L.StiffLines(j),"+"))));
    assert(nnz(stiff)==28)
    ratio=L.LowRatio(j)+double(stiff)*(L.HighRatio(j)-L.LowRatio(j));
    coef=t.a0+t.h*((eye(56)+diag(ratio)-t.Cp)\t.B3);
    ph=mod(5*round(atan2d(-coef(:,1),coef(:,2))/5),180);
    y=-coef(:,1).*sind(ph)+coef(:,2).*cosd(ph);
    z=coef(:,3);
    dy=e.damage(k,loadLevel*y,t.cls,t.beta,1,false);
    dz=e.damage(k,loadLevel*z,t.cls,t.beta,2,false);
    total=dy+dz;idx=find(total>=max(total)*(1-tolerance));
    assert(abs(max(total)-max(e.target_damage(k,loadLevel*coef,t.cls,t.beta,false)))<1e-10);
    assert(max(abs(dy(idx)-e.dense_damage(k,loadLevel*y(idx),t.cls(idx),t.beta(idx),1,false)))<1e-11);
    assert(max(abs(dz(idx)-e.dense_damage(k,loadLevel*z(idx),t.cls(idx),t.beta(idx),2,false)))<1e-11);
    peaks{j}=[idx,ph(idx),y(idx),z(idx),dy(idx),dz(idx)];
    v=reshape(z,288,[]);m=(v(1,:)+v(145,:))/2;
    c=(v(1,:)-v(145,:))/2;s=(v(73,:)-v(217,:))/2;
    w=abs(m)+hypot(c,s);
    maxZ(j)=max(e.damage(k,loadLevel*w',t.cls(1:288:end),t.beta(1:288:end),2,false));
    assert(maxZ(j)>=max(dz)-1e-12)
end
tableRows=cell(0,22);
for ja=find(L.Class=="Adjacent")'
    for jo=find(L.Class=="Opposite" & L.Scale==L.Scale(ja))'
        p=peaks{ja};r=peaks{jo};
        [shared,ip,ir]=intersect(p(:,1:2),r(:,1:2),'rows');
        assert(size(shared,1)==1,'Expected one common active point and direction modulo 180 degrees.')
        pv=p(ip,3:end);rv=r(ir,3:end);
        gain=pv(3:4)-rv(3:4);assert(abs(sum(gain))>1e-10)
        tableRows(end+1,:)=[{L.Scale(ja),L.StiffLines(ja),L.StiffLines(jo),loadLevel},...
            num2cell([t.meta(shared(1),:),shared(2),pv,rv,maxZ(ja),maxZ(jo),gain,sum(gain),100*gain(2)/sum(gain)])];
    end
end
T=cell2table(tableRows,'VariableNames',{'Scale','Adjacent','Opposite','Load','Member','End','Phi','Theta',...
    'AdjacentAy','AdjacentAz','AdjacentDy','AdjacentDz','OppositeAy','OppositeAz','OppositeDy','OppositeDz',...
    'AdjacentVerticalMax','OppositeVerticalMax','DeltaY','DeltaZ','DeltaIndex','VerticalSharePercent'});
if strcmp(mode,'formal'),assert(height(T)==24);end
writetable(T,file);
summary=struct('layoutPairs',height(T),'verticalSharePercent',[min(T.VerticalSharePercent),max(T.VerticalSharePercent)],...
    'maxContinuousVertical',max([maxZ;0]),'angleEquivalenceDegrees',180,'multiplier',loadLevel);
fprintf('Channel decomposition at %.4f. %d paired comparisons. Vertical fraction %.8f to %.8f percent.\n',...
    loadLevel,height(T),summary.verticalSharePercent);
end
