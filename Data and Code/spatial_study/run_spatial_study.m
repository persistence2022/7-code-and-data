function report=run_spatial_study(inputRoot,outputRoot,mode)
arguments
 inputRoot (1,:) char
 outputRoot (1,:) char
 mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
assert(~isfolder(outputRoot),'Choose a new output folder.');mkdir(outputRoot);
engine=tower_fatigue_engine();
started=tic;rng(20261210,'twister');
protocol=struct('domain',[.1,10],'patterns',{{'height','east_west'}},'kernels',{{'range_only','inherited_mean'}},...
 'loads',[.8,1,1.2],'grid',logspace(-1,1,21),'subdivisions',[1,2,4,8,16,32,64],...
 'endpoint_gap_absolute',1e-6,'endpoint_gap_relative',1e-3,'threshold',.8,...
 'scope','Two prescribed two-zone domains on the same 56-port tower with fixed spectra and beam sections',...
 'pruning','Full registered grid and domain-wide lower/upper enclosure, independently for each setting');
engine.write_json(fullfile(outputRoot,'protocol.json'),protocol);
t=engine.build_tower(inputRoot,'family');k=engine.build_kernels(fullfile(inputRoot,'spectra_bins.csv'));
xyz=t.nodes(t.ports(:,3),:); z=xyz(:,3); xE=xyz(:,1)+xyz(:,2);
assert(all(abs(xE)>0.5*hypot(xyz(:,1),xyz(:,2)))&&nnz(xE<0)==28);
groups={1+(z>median(z)),1+(xE<0)};
engine.write_json(fullfile(outputRoot,'port_groups.json'),struct('ports',t.ports,'xyz_mm',t.nodes(t.ports(:,3),:),'height_group',groups{1},'east_west_group',groups{2},'stiffness_scales',t.ds));
checks=engine.spatial_checks(t,k,groups);engine.write_json(fullfile(outputRoot,'module_checks.json'),checks);assert(checks.passed);
if strcmp(mode,'smoke')
 report=struct('status','PASS','mode',mode,'matlab',version,'checks',checks,'seconds',toc(started));engine.write_json(fullfile(outputRoot,'run_summary.json'),report);return
end
allcurves={};allbounds={};allmembers={};allstates={};common={};comparison={};
grid=protocol.grid;ch=linspace(.1,10,257);surfaceGrids=cell(2,2,3);results=cell(2,2,3);
for pat=1:2
 group=groups{pat};
 for mn=0:1
  for li=1:3
   load=protocol.loads(li);g=engine.make_target(t,group,load,mn);[L0,U0,low,up]=engine.spatial_bounds(g,k,[.1,.1],[10,10]);
   keep=up>=L0*(1-1e-12);total=numel(keep);g=engine.select_target(g,keep);retained=sum(keep);
   sample=zeros(21,21);imin=Inf;imax=-Inf;
   for i=1:21
    for j=1:21
     [value,meta]=engine.spatial_point(g,k,[grid(i),grid(j)]);sample(i,j)=value;
     allcurves(end+1,:)={protocol.patterns{pat},protocol.kernels{mn+1},load,grid(i),grid(j),value,meta(1),meta(2),meta(3)};
    end
   end
   imin=min(sample,[],'all');imax=max(sample,[],'all');surfaceGrids{pat,mn+1,li}=sample;
   for n=protocol.subdivisions
    edges=logspace(-1,1,n+1);ls=zeros(n,n);us=ls;
    for i=1:n
     for j=1:n
      [ls(i,j),us(i,j)]=engine.spatial_bounds(g,k,edges([i,j]),edges([i+1,j+1]));
     end
    end
    for i=1:n+1
     for j=1:n+1
      value=engine.spatial_point(g,k,[edges(i),edges(j)]);imin=min(imin,value);imax=max(imax,value);
     end
    end
    L=min(ls,[],'all');U=max(us,[],'all');decision='unresolved';if U<=.8,decision='all_pass';elseif L>.8,decision='all_fail';end
    row={protocol.patterns{pat},protocol.kernels{mn+1},load,n,n*n,L,imin,imax,U,imin-L,U-imax,L0,U0,total,retained,decision};
    allbounds(end+1,:)=row;fprintf('%s %s %.1f %d [%.10g, %.10g] gaps %.3g %.3g retained %d\n',protocol.patterns{pat},protocol.kernels{mn+1},load,n,L,U,imin-L,U-imax,retained);
    if max(imin-L,U-imax)<=max(protocol.endpoint_gap_absolute,protocol.endpoint_gap_relative*max(abs([imin,imax]))),break;end
   end
   results{pat,mn+1,li}=row;
   cv=zeros(numel(ch),1);for j=1:numel(ch),cv(j)=engine.spatial_point(g,k,[ch(j),ch(j)]);end
   cl=zeros(256,1);cu=cl;
   for j=1:256,[cl(j),cu(j)]=engine.spatial_bounds(g,k,[ch(j),ch(j)],[ch(j+1),ch(j+1)]);end
   common(end+1,:)={protocol.patterns{pat},protocol.kernels{mn+1},load,min(cl),min(cv),max(cv),max(cu)};
   validation_excess=0;
   gf=engine.make_target(t,group,load,mn);
   for v=1:5
    eta=.1+9.9*rand(1,2);jf=engine.spatial_point(gf,k,eta);jr=engine.spatial_point(g,k,eta);
    validation_excess=max(validation_excess,abs(jf-jr));assert(abs(jf-jr)<=1e-9*max(1,abs(jf)));
   end
   comparison(end+1,:)={protocol.patterns{pat},protocol.kernels{mn+1},load,validation_excess};
  end
 end
 etaStates=[.1,.1;10,10;.1,10;10,.1;1,1];
 for j=1:size(etaStates,1)
  eta=etaStates(j,:);etaPort=eta(group)';v=(eye(t.nport)+diag(etaPort)-t.Cp)\t.B3;
  q=t.u0+t.Z*v;delta=-v./sqrt(t.ds);f=engine.recover(t,q,delta);a=engine.coefficients(t,f);
  D=engine.target_damage(k,a,t.cls,t.beta,false);members=max(reshape(D,576,t.ne),[],1)';
  for e=1:t.ne,allmembers(end+1,:)={protocol.patterns{pat},eta(1),eta(2),e,t.mem.MemberClass(e),members(e)};end
  beam=zeros(56,3);for p=1:56,beam(p,:)=reshape(f(t.ports(p,1),t.ports(p,2),:),1,3);end
  jmax=max(D);ties=find(D>=jmax*(1-1e-10));
  allstates(end+1,:)={protocol.patterns{pat},eta(1),eta(2),jmax,numel(ties),strjoin(string(unique(t.meta(ties,1)))',','),norm(delta,'fro'),norm(beam,'fro')};
 end
end
writetable(cell2table(allcurves,'VariableNames',{'Pattern','Kernel','Load','Eta1','Eta2','J','Element','End','Phi_deg'}),fullfile(outputRoot,'surfaces.csv'));
headers={'Pattern','Kernel','Load','SegmentsPerAxis','Cells','Lower','AttainedMin','AttainedMax','Upper','MinGap','MaxGap','UnsplitLower','UnsplitUpper','FullPoints','RetainedPoints','Decision'};
writetable(cell2table(allbounds,'VariableNames',headers),fullfile(outputRoot,'enclosures.csv'));
final=vertcat(results{:});writetable(cell2table(final,'VariableNames',headers),fullfile(outputRoot,'formal_summary.csv'));
writetable(cell2table(common,'VariableNames',{'Pattern','Kernel','Load','Lower','AttainedMin','AttainedMax','Upper'}),fullfile(outputRoot,'common_path.csv'));
writetable(cell2table(allmembers,'VariableNames',{'Pattern','Eta1','Eta2','Member','Class','J'}),fullfile(outputRoot,'member_targets.csv'));
writetable(cell2table(allstates,'VariableNames',{'Pattern','Eta1','Eta2','J','TiedPoints','TiedMembers','RelativeRotationFrobenius','PortMomentFrobenius'}),fullfile(outputRoot,'mechanism_states.csv'));
writetable(cell2table(comparison,'VariableNames',{'Pattern','Kernel','Load','MaxPrunedVsFullDifference'}),fullfile(outputRoot,'pruning_verification.csv'));
save(fullfile(outputRoot,'spatial_results.mat'),'surfaceGrids','results','protocol','checks','-v7');
report=struct('status','PASS','matlab',version,'release',version('-release'),'computer',computer,'seconds',toc(started),'checks',checks,'protocol',protocol,'code_sha256',engine.sha256_file([mfilename('fullpath') '.m']));
engine.write_json(fullfile(outputRoot,'run_summary.json'),report);
end
