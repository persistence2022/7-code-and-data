function trace_exchange(outputRoot,mode)
arguments
 outputRoot (1,:) char
 mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
end
assert(~isfolder(outputRoot),'Choose a new output folder.');mkdir(outputRoot);
base=fileparts(fileparts(mfilename('fullpath')));
inp=fullfile(base,'mechanical_study','inputs');e=tower_fatigue_engine();
t=e.build_tower(inp,'family');k=e.build_kernels(fullfile(inp,'spectra_bins.csv'));
xy=t.nodes(t.ports(:,3),1:2);line=mod(round(atan2(xy(:,2),xy(:,1))*2/pi),4)+1;
members=[129,130,135,136,141,142,147,148];mu=5.05;
contrast=sort(unique([-4.95,-.5,0,.5,4.95,(-99:99)/20,(-20:20)/40]));
loads=(107540:107645)*1e-5;
if strcmp(mode,'smoke'),contrast=[-4.95,-.5,0,.5,4.95];loads=[1.0756,1.0760];end
J=cell(2*numel(contrast),12);M=cell(3*numel(loads),4);ir=0;il=0;
sets=["Adjacent","Opposite","Uniform"];
for form=1:3
 if form<=2
  s=2*double(ismember(line,[1 form+1]))-1;
  assert(nnz(s>0)==28);
  for z=contrast
   ratios=mu+z*s;
   if abs(z)==4.95,ratios=.1+9.9*double(z*s>0);end
   assert(abs(dot(ratios,t.ds)/sum(t.ds)-mu)<1e-11);
   a=t.a0+t.h*((eye(56)+diag(ratios)-t.Cp)\t.B3);
   d=e.target_damage(k,a,t.cls,t.beta,false);
   v=accumarray(t.meta(:,1),d,[228 1],@max);
   assert(abs(max(v)-max(v(members)))<1e-11);
   ir=ir+1;J(ir,:)=[{sets(form),z,max(v),sum(v>=max(v)*(1-1e-10))},num2cell(v(members)')];
  end
 else
  a=t.a0+t.h*((1.1*eye(56)-t.Cp)\t.B3);
 end
 assert(max(abs(t.ds/t.ds(1)-1))<1e-12);
 for lambda=loads
  v=e.target_damage(k,a.*lambda,t.cls,t.beta,false);
  il=il+1;M(il,:)={sets(form),lambda,max(v),max(v)-.8};
 end
end
T=cell2table(J,'VariableNames',["Class","Contrast","Maximum","Ties","Member"+string(members)]);
P=cell2table(M,'VariableNames',{'Class','Load','Maximum','Margin'});
for j=1:2
 i=T.Class==sets(j);v=T.Maximum(i);
 assert(max(abs(v-flip(v)))<1e-10);
end
for j=1:3
 assert(all(diff(P.Maximum(P.Class==sets(j)))>0));
end
writetable(T,fullfile(outputRoot,'contrast_paths.csv'));writetable(P,fullfile(outputRoot,'threshold_paths.csv'));
fprintf('%s: %d unit-load states and %d threshold states\n',mode,height(T),height(P));
end
