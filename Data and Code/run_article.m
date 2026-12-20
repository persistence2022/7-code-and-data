function report=run_article(mode,scope,outputRoot)
if nargin<1||isempty(mode),mode='verify';end
if nargin<2||isempty(scope),scope='all';end
mode=validatestring(mode,{'verify','modules','smoke','formal'});
scope=validatestring(scope,{'all','legacy','mechanical','near_threshold','matched_benchmark','enhancements','spatial','layout','tower_benchmark','connection_mapping'});root=fileparts(mfilename('fullpath'));
if nargin<3||isempty(outputRoot)
    stamp=char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss_SSS'));
    outputRoot=fullfile(fileparts(root),'calculation_outputs',['article_matlab_' stamp]);
end
assert(~isfolder(outputRoot),'Output must be new; retained results are never overwritten.');mkdir(outputRoot);
prior=path;restorePath=onCleanup(@()path(prior));addpath(root);addpath(fullfile(root,'mechanical_study'));addpath(fullfile(root,'near_threshold_study'));addpath(fullfile(root,'matched_benchmark'));addpath(fullfile(root,'spatial_study'));addpath(fullfile(root,'tower_solver_benchmark'));addpath(fullfile(root,'connection_mapping'));
report=struct('status','RUNNING','mode',mode,'scope',scope,'matlab_version',version,'release',version('-release'),...
    'computer',computer,'base_license_available',license('test','MATLAB'),'entry_sha256',file_hash([mfilename('fullpath') '.m']));
report.distribution_manifest=verify_manifest(root,fullfile(root,'provenance','distribution_manifest.csv'));
if ismember(scope,{'all','enhancements','spatial'})
    report.spatial_manifest=verify_manifest(fullfile(root,'spatial_study'),fullfile(root,'spatial_study','package_manifest.csv'));
    if ~strcmp(mode,'verify')
        sm='smoke';if strcmp(mode,'formal'),sm='formal';end
        report.spatial=run_spatial_study(fullfile(root,'mechanical_study','inputs'),fullfile(outputRoot,'spatial'),sm);
        if strcmp(mode,'formal'),plot_spatial_study(fullfile(outputRoot,'spatial'),fullfile(root,'mechanical_study','inputs'),fullfile(outputRoot,'spatial','figures'));end
    end
end
if ismember(scope,{'all','enhancements','layout'})
    report.layout_manifest=verify_manifest(fullfile(root,'spatial_study'),fullfile(root,'spatial_study','package_manifest.csv'));
    if ~strcmp(mode,'verify')
        x='smoke';if strcmp(mode,'formal'),x='formal';end
        report.layouts=run_layout_study(fullfile(outputRoot,'layouts'),x);
        report.crossings=critical_loads(fullfile(outputRoot,'layouts'),fullfile(outputRoot,'crossings'),x);
        report.channel_exchange=channel_exchange(fullfile(outputRoot,'layouts'),fullfile(outputRoot,'crossings'),x);
        report.ordering=range_order(fullfile(outputRoot,'crossings'),fullfile(outputRoot,'ordering'),x);
        trace_exchange(fullfile(outputRoot,'paths'),x);
        report.angles=continuous_angles(fullfile(outputRoot,'angles'),x,'design');
        if strcmp(mode,'formal')
            report.extended=continuous_angles(fullfile(outputRoot,'extended'),x,'extended');
            report.exchange=pair_exchange(fullfile(outputRoot,'exchange'));
            plot_range_order(fullfile(outputRoot,'ordering'),fullfile(outputRoot,'figures'));
            plot_exchange(fullfile(outputRoot,'paths'),fullfile(outputRoot,'angles'),fullfile(outputRoot,'figures'),fullfile(outputRoot,'crossings'));
        end
    end
end
if ismember(scope,{'all','enhancements','tower_benchmark'})
    report.tower_benchmark_manifest=verify_manifest(fullfile(root,'tower_solver_benchmark'),fullfile(root,'tower_solver_benchmark','package_manifest.csv'));
    if ~strcmp(mode,'verify')
        tm='validation';if strcmp(mode,'formal'),tm='all';end
        report.tower_benchmark=run_tower_solver_benchmark(fullfile(outputRoot,'tower_benchmark'),tm);
        if strcmp(mode,'formal'),plot_tower_solver_benchmark(fullfile(outputRoot,'tower_benchmark'),fullfile(outputRoot,'tower_benchmark','figures'));end
    end
end
if ismember(scope,{'all','enhancements','connection_mapping'})
    report.connection_mapping_manifest=verify_manifest(fullfile(root,'connection_mapping'),fullfile(root,'connection_mapping','package_manifest.csv'));
    if ~strcmp(mode,'verify'),report.connection_mapping=table2struct(run_connection_mapping(fullfile(outputRoot,'connection_mapping')));end
end
if ismember(scope,{'all','matched_benchmark'})
    report.matched_benchmark_manifest=verify_manifest(fullfile(root,'matched_benchmark'),fullfile(root,'matched_benchmark','package_manifest.csv'));
    if ~strcmp(mode,'verify')
        bm='smoke';if strcmp(mode,'formal'),bm='formal';end
        report.matched_benchmark=run_matched_benchmark(bm,fullfile(outputRoot,'matched_benchmark'));
    end
end
if ismember(scope,{'all','legacy'})
    report.legacy_manifest=verify_manifest(root,fullfile(root,'provenance','runtime_manifest.csv'));
    if ~strcmp(mode,'verify')
        actions={mode};if strcmp(mode,'formal'),actions={'modules','smoke','formal','local','extensions','domain_tests'};end
        for j=1:numel(actions)
            action=actions{j};report.legacy.(action)=run_si_reproduction(action,true,fullfile(outputRoot,['legacy_' action]));
            if strcmp(action,'formal'),channel_signs(outputRoot);end
        end
    end
end
if ismember(scope,{'all','mechanical'})
    report.mechanical_manifest=verify_manifest(fullfile(root,'mechanical_study'),fullfile(root,'mechanical_study','package_manifest.csv'));
    if ~strcmp(mode,'verify')
        report.mechanical.single=run_mechanical_benchmark('single',mode,fullfile(outputRoot,'mechanical_single'));
        report.mechanical.family=run_mechanical_benchmark('family',mode,fullfile(outputRoot,'mechanical_family'));
    end
end
if ismember(scope,{'all','near_threshold'})
    base=fullfile(root,'near_threshold_study');manifest=fullfile(base,'file_manifest.json');rows=jsondecode(fileread(manifest));
    for k=1:numel(rows)
        rel=rows(k).file;assert(~startsWith(rel,'/')&&isempty(regexp(rel,'(^|/)\.\.(/|$)|^[A-Za-z]:','once')));
        assert(strcmp(file_hash(fullfile(base,strrep(rel,'/',filesep))),rows(k).sha256),'Near-threshold manifest mismatch: %s',rel);
    end
    report.near_threshold_manifest=struct('status','PASS','files',numel(rows),'manifest_sha256',file_hash(manifest));
    if ~strcmp(mode,'verify')
        ntmode='smoke';if strcmp(mode,'formal'),ntmode='formal';end
        report.near_threshold=run_near_threshold(ntmode,fullfile(outputRoot,'near_threshold'));
    end
end
report.status='PASS';fid=fopen(fullfile(outputRoot,'article_run_summary.json'),'w','n','UTF-8');assert(fid>=0);closeFile=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));
fprintf('PASS unified MATLAB %s %s\n',scope,mode);
end
function channel_signs(folder)
source=fullfile(folder,'legacy_formal','workspace','Data and Code','project_copy', ...
    'fatigue_analysis','05_results','matlab','formal','archive_member_analysis.csv');
t=readtable(source,'TextType','string','VariableNamingRule','preserve');
kinds=unique(t.Spectrum,'stable');tol=1e-12;
summary=cell(numel(kinds),1);
for j=1:numel(kinds)
    z=t(t.Spectrum==kinds(j),:);
    assert(height(z)==912&&numel(unique(z.CaseID+"|"+string(z.ElementID)))==height(z));
    v=z.Signed;pair=[z.PositiveEnvelope z.RelabelledPositiveEnvelope];
    common=max(pair,[],2);ch=z.SignCompleteUpper;
    assert(all(v>0 & min(pair,[],2)>=0 & common<=ch+tol));
    count=sum([pair common ch]+tol<v,1);
    summary{j}=struct('Spectrum',kinds(j),'Comparisons',height(z),'Tolerance',tol, ...
       'PositiveBelow',count(1),'NegativeBelow',count(2),'CommonBelow',count(3), ...
       'ByChannelBelow',count(4),'MaxShortfallPercent',max(0,max(100*(v-common)./v)), ...
       'MaxAbsoluteShortfall',max(0,max(v-common)));
end
writetable(struct2table(vertcat(summary{:})),fullfile(folder,'channel_signs.csv'));
end
function out=verify_manifest(base,file)
T=readtable(file,'TextType','string');
for k=1:height(T)
    rel=char(T.Path(k));assert(~startsWith(rel,'/')&&isempty(regexp(rel,'(^|/)\.\.(/|$)|^[A-Za-z]:','once')));
    p=fullfile(base,strrep(rel,'/',filesep));assert(strcmp(file_hash(p),char(T.SHA256(k))),'Hash mismatch: %s',rel);
end
out=struct('status','PASS','files',height(T),'manifest_sha256',file_hash(file));
end
function h=file_hash(p)
fid=fopen(p,'rb');assert(fid>=0,'Cannot read %s',p);c=onCleanup(@()fclose(fid));b=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
