function plot_tower_solver_benchmark(resultRoot,figureRoot)
arguments
 resultRoot (1,:) char=fullfile(fileparts(mfilename('fullpath')),'results')
 figureRoot (1,:) char=fullfile(fileparts(mfilename('fullpath')),'figures')
end
if ~isfolder(figureRoot),mkdir(figureRoot);end
T=readtable(fullfile(resultRoot,'neumann_validation.csv'),'TextType','string');
C=readtable(fullfile(resultRoot,'query_costs.csv'),'TextType','string');
blue=[0 114 178]/255;orange=[213 94 0]/255;gray=[138 148 158]/255;
ink=[32 37 43]/255;gridcol=[217 222 227]/255;
fw=510.24;fh=308;fn='Times New Roman';
f=figure('Visible','off','Color','w','Units','points','Position',[70 70 fw fh],'Renderer','painters');
set(f,'defaultAxesFontName',fn,'defaultTextFontName',fn,'defaultAxesFontSize',8.85,...
 'defaultTextFontSize',8.85,'defaultTextColor',ink,'defaultAxesXColor',ink,'defaultAxesYColor',ink,...
 'defaultAxesLineWidth',.72,'defaultAxesTickDir','out','defaultAxesLabelFontSizeMultiplier',1.12);
boxes=[50 185 193 100;302 185 193 100;50 22 193 110;302 22 193 110];
ax=gobjects(4,1);
for j=1:4
 ax(j)=axes(f,'Units','points','Position',boxes(j,:),'Box','off','Tag',char(96+j));hold(ax(j),'on');
 ax(j).TickDir='out';ax(j).GridColor=gridcol;ax(j).GridAlpha=1;ax(j).GridLineWidth=.33;ax(j).Layer='bottom';
 ax(j).XGrid='off';ax(j).YGrid='on';ax(j).YMinorGrid='off';
end
for k=1:2
 a=ax(k);tag="range_only";if k==2,tag="inherited_mean";end
 U=T(T.Kernel==tag,:);orders=unique(U.Order);err=zeros(size(orders));width=err;
 for i=1:numel(orders)
  v=U(U.Order==orders(i),:);
  err(i)=max(v.RelativeTargetError);width(i)=max(v.RelativeBoundWidth);
 end
 assert(all(err>0) && all(width>0));
 semilogy(a,orders,err,'-o','Color',orange,'LineWidth',1.2,'MarkerSize',4,'MarkerFaceColor','w','Tag','error');
 semilogy(a,orders,width,'--s','Color',blue,'LineWidth',1.2,'MarkerSize',4,'MarkerFaceColor','w','Tag','width');
 set(a,'YScale','log','YMinorTick','off');xlabel(a,'Truncation order');ylabel(a,'Relative discrepancy');
 xlim(a,[-.2,6.2]);ylim(a,[1e-10,.1]);yticks(a,10.^(-9:2:-1));xticks(a,orders);
 leg=legend(a,{'Observed error','Enclosure width'},'Location','northeast','Box','on','EdgeColor','w','Color','w',...
     'FontSize',8.85,'FontName',fn,'TextColor',ink,'AutoUpdate','off');leg.ItemTokenSize=[16,11];
end
methods=["condensed_direct","augmented_direct","port_exact","port_neumann_bounded"];
labels={'Condensed','Augmented','Exact port','Bounded'};
med=zeros(4,3);lo=zeros(4,1);hi=lo;
for m=1:4
 U=C(C.Method==methods(m),:);batch=zeros(5,3);
 for r=1:5
  V=U(U.Repeat==r,:);assert(height(V)==17 && numel(unique(V.State))==17);
  batch(r,:)=[sum(V.SolveSeconds),sum(V.RecoverySeconds),sum(V.FatigueSeconds)]/height(V)*1000;
 end
 med(m,:)=median(batch,1);lo(m)=min(batch(:,1));hi(m)=max(batch(:,1));
end
a=ax(3);b=bar(a,1:4,med(:,1),.57,'FaceColor',orange,'EdgeColor','none','Tag','solve');
e=errorbar(a,1:4,med(:,1),med(:,1)-lo,hi-med(:,1),'.','Color',ink,'LineWidth',.88,'CapSize',6,'Tag','spread');
set(a,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',0);ylabel(a,'Solve and setup (ms)');
xlim(a,[.5 4.5]);ylim(a,[0,ceil(max(hi))]);yticks(a,0:ceil(max(hi)));
leg=legend(a,[b,e],{'Median','Batch range'},'Location','northwest','Box','on','EdgeColor','w','Color','w','FontSize',8.85,...
 'FontName',fn,'TextColor',ink,'AutoUpdate','off');leg.ItemTokenSize=[14 11];
a=ax(4);b=bar(a,1:4,med,'stacked','BarWidth',.57);
b(1).FaceColor=orange;b(2).FaceColor=gray;b(3).FaceColor=blue;
for j=1:3,b(j).EdgeColor='none';b(j).Tag=['cost' num2str(j)];end
set(a,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',0);ylabel(a,'Complete query (ms)');
xlim(a,[.5 4.5]);ylim(a,[0,50*ceil(max(sum(med,2))*1.05/50)]);
leg=legend(a,b([3 2 1]),{'Fatigue evaluation','Stress recovery','Solve and setup'},...
 'Location','northwest','Box','on','EdgeColor','w','Color','w','FontSize',8.85,'FontName',fn,'TextColor',ink,'AutoUpdate','off');
leg.ItemTokenSize=[14 11];drawnow;
for j=1:4
 a=ax(j);
 if j<=2
  a.XLabel.Units='points';p=a.XLabel.Position;p(2)=p(2)-.1;a.XLabel.Position=p;
 end
 a.YLabel.Units='points';p=a.YLabel.Position;p(1)=p(1)-1.6;a.YLabel.Position=p;
 text(a,-35,boxes(j,4)+12,['(' char(j+96) ')'],'Units','points','FontWeight','bold',...
  'FontSize',12.15,'VerticalAlignment','middle','Clipping','off','Tag','panel');
end
set(f,'PaperUnits','points','PaperPosition',[0,0,fw,fh],'PaperSize',[fw,fh]);
annotation(f,'rectangle',[0,0,1,1],'Color','w','LineWidth',.01,'FaceColor','none');drawnow;
stem=fullfile(figureRoot,'Tower_solver_benchmark');
axesInFigure = findall(f,'Type','axes');
for axNative = reshape(axesInFigure,1,[])
    axNative.FontSizeMode = 'manual';
    axNative.XTickMode = 'manual';
    axNative.YTickMode = 'manual';
    if ~strcmp(axNative.Tag,'keys'), axNative.TickDir = 'out'; end
    axNative.TickLength = axNative.TickLength;
    axNative.XLabel.FontSizeMode = 'manual';
    axNative.YLabel.FontSizeMode = 'manual';
    if strcmp(axNative.XScale,'log') && strcmp(axNative.XMinorTick,'off'),axNative.XAxis.MinorTickValues=[];end
    if strcmp(axNative.YScale,'log') && strcmp(axNative.YMinorTick,'off'),axNative.YAxis.MinorTickValues=[];end
end
drawnow;
savefig(f,[stem '.fig']);close(f);
f=openfig([stem '.fig'],'new','invisible');drawnow;
exportgraphics(f,[stem '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[stem '.svg'],'-dsvg','-painters');print(f,[stem '.emf'],'-dmeta','-painters');close(f);
end
