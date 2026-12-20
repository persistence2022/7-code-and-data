function plot_range_order(dataRoot,outputRoot)
if ~isfolder(outputRoot),mkdir(outputRoot);end
T=readtable(fullfile(dataRoot,'order_bounds.csv'),'TextType','string');
P=readtable(fullfile(dataRoot,'order_profiles.csv'),'TextType','string');
assert(height(T)==9&&height(P)==1206)
blue=[0 114 178]/255;orange=[213 94 0]/255;dark=[32 37 43]/255;gray=[100 115 127]/255;
light=[209 216 221]/255;fw=510.24;fh=313;fn='Times New Roman';
f=figure('Visible','off','Color','w','Units','points','Position',[70 70 fw fh],'Renderer','painters');
set(f,'defaultAxesFontName',fn,'defaultTextFontName',fn,'defaultAxesFontSize',8.85,...
'defaultTextFontSize',8.85,'defaultTextColor',dark,'defaultAxesXColor',dark,'defaultAxesYColor',dark,...
'defaultAxesLineWidth',.72,'defaultAxesTickDir','out','defaultAxesLabelFontSizeMultiplier',1.12);
boxes=[42 187 202 104;296 187 202 104;42 30 202 104;296 30 202 104];
a=gobjects(4,1);
for j=1:4
    a(j)=axes(f,'Units','points','Position',boxes(j,:),'Box','off','Tag',char(96+j));hold(a(j),'on');
    a(j).GridColor=light;a(j).GridAlpha=1;a(j).GridLineWidth=.33;a(j).Layer='bottom';
    a(j).YAxis.Exponent=0;a(j).XAxis.Exponent=0;
    if j==2,a(j).XGrid='on';else,a(j).YGrid='on';end
end
ax=a(1);s=[0 1/6 .5 1 1.5 2 2.5];
u=min(1.5*s,.25)+min(.5*s,1);v=min(s,1);
line(ax,[1 1],[0 1],'LineStyle',':','Color',gray,'LineWidth',.85);
plot(ax,s,u,'-','Color',blue,'LineWidth',1.33,'Marker','o','MarkerIndices',[2 4 6],'MarkerSize',4.8,'MarkerFaceColor','w');
plot(ax,s,v,'--','Color',orange,'LineWidth',1.33,'Marker','s','MarkerIndices',4,'MarkerSize',4.8,'MarkerFaceColor','w');
xlim(ax,[0 2.5]);ylim(ax,[0 1.35]);xticks(ax,0:.5:2.5);yticks(ax,0:.25:1.25);
xlabel(ax,'Squared load multiplier');ylabel(ax,'Normalized response');
ax=a(2);cls=["Uniform","Opposite"];pairs=["Design","A24","A20MATCH"];
cols={blue,orange};marks={'o','s'};
xlim(ax,[.00155 .072]);set(ax,'XScale','log','XMinorTick','off','XMinorGrid','off');
xticks(ax,[.002 .005 .01 .02 .05]);xticklabels(ax,{'0.002','0.005','0.01','0.02','0.05'});
yticks(ax,[1 2 3]);yticklabels(ax,{'A20','A24','Design'});ylim(ax,[.42 3.58])
for i=1:2
    tar=unique(100*T.Target(T.UpperClass==cls(i)));assert(isscalar(tar))
    line(ax,[tar tar],[.42 3.58],'LineStyle',':','Color',cols{i},'LineWidth',.98);
    for j=1:3
        x=min(T.LowerRatioExcess(T.Scale==pairs(j)&T.UpperClass==cls(i)))*100;
        y=4-j;
        line(ax,[tar x],[y y],'Color',cols{i},'LineWidth',1.38);
        plot(ax,x,y,marks{i},'Color',cols{i},'MarkerFaceColor',cols{i},'MarkerSize',5.8);
    end
end
xlabel(ax,'Minimum lower bound (%)')
for i=1:2
    ax=a(i+2);
    tab=P(P.UpperClass==cls(i),:);
    x=tab.TransformedLoad(tab.Scale=="Design");assert(isequal(x,[0:200]'/200)||max(abs(x-(0:200)'/200))<1e-13);
    A=100*tab.LowerRatioExcess(tab.Scale=="Design");
    B=100*min(tab.LowerRatioExcess(tab.Scale=="A24"),tab.LowerRatioExcess(tab.Scale=="A20MATCH"));
    floor=100*unique(T.Target(T.UpperClass==cls(i)));
    assert(all(min(A,B)>=floor))
    line(ax,[0 1],[floor floor],'Color',gray,'LineStyle',':','LineWidth',1.10);
    plot(ax,x,A,'-','Color',cols{i},'LineWidth',1.34,'Marker',marks{i},'MarkerIndices',11:40:199,'MarkerFaceColor',cols{i},'MarkerSize',4.1);
    plot(ax,x,B,'--','Color',dark,'LineWidth',1.15,'Marker',marks{i},'MarkerIndices',31:40:199,'MarkerFaceColor','w','MarkerSize',4.1);
    xlim(ax,[0 1]);xticks(ax,0:.2:1);xlabel(ax,'Transformed load');ylabel(ax,'Lower bound on excess (%)');
    if i==1,ylim(ax,[0 .112]);yticks(ax,0:.02:.10);else,ylim(ax,[0 .028]);yticks(ax,0:.005:.025);end
end
drawnow;
for j=1:4
    ax=a(j);ax.YLabel.Units='points';h=ax.YLabel.Position;h(1)=-25.4;if j==4,h(1)=-29;end;ax.YLabel.Position=h;
    ax.XLabel.Units='points';h=ax.XLabel.Position;h(2)=-15.8;ax.XLabel.Position=h;
end
ov=axes(f,'Units','points','Position',[0 0 fw fh],'Color','none','Visible','off','Tag','keys');
hold(ov,'on');xlim(ov,[0 fw]);ylim(ov,[0 fh]);axis(ov,'off');
for j=1:4
    x=5+254*mod(j-1,2);y=boxes(j,2)+boxes(j,4)+12;
    text(ov,x,y,['(' char(96+j) ')'],'FontSize',12.15,'FontWeight','bold','VerticalAlignment','middle','Tag','panel');
end
item(ov,42,303,blue,'-','o','Two knees','w');
item(ov,149,303,orange,'--','s','One knee','w');
item(ov,286,303,blue,'-','o','Opposite / uniform',blue);
item(ov,394,303,orange,'-','s','Adjacent / opposite',orange);
for j=1:2
    x=39+254*(j-1);y=146;
    item(ov,x,y,cols{j},'-',marks{j},'Design',cols{j});
    item(ov,x+61,y,dark,'--',marks{j},'CTJ minimum','w');
    item(ov,x+151,y,gray,':','none','Floor','w');
end
set(f,'PaperUnits','points','PaperPosition',[0,0,fw,fh],'PaperSize',[fw,fh]);
annotation(f,'rectangle',[0 0 1 1],'Color','w','LineWidth',.01,'FaceColor','none');drawnow;
fn=fullfile(outputRoot,'Range_Order');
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
savefig(f,[fn '.fig']);close(f);
f=openfig([fn '.fig'],'new','invisible');drawnow;
exportgraphics(f,[fn '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[fn '.svg'],'-dsvg','-painters');print(f,[fn '.emf'],'-dmeta','-painters');
close(f);
end
function item(ov,x,y,col,ls,mk,name,fill)
plot(ov,[x x+8 x+16],[y y y],'Color',col,'LineStyle',ls,'LineWidth',1.18,'Marker',mk,...
    'MarkerIndices',2,'MarkerSize',4.4,'MarkerFaceColor',fill);
text(ov,x+20,y,name,'VerticalAlignment','middle','FontSize',8.85);
end
