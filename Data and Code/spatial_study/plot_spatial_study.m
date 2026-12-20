function plot_spatial_study(resultRoot,inputRoot,outputRoot)
if ~isfolder(outputRoot),mkdir(outputRoot);end
S=readtable(fullfile(resultRoot,'surfaces.csv'),'TextType','string');
E=readtable(fullfile(resultRoot,'enclosures.csv'),'TextType','string');
M=readtable(fullfile(resultRoot,'member_targets.csv'),'TextType','string');
P=jsondecode(fileread(fullfile(resultRoot,'port_groups.json')));
nodes=readmatrix(fullfile(inputRoot,'nodes.csv'));mem=readtable(fullfile(inputRoot,'members.csv'));
assert(isequal(nodes(:,1),(1:size(nodes,1))') && height(mem)==228);
assert(all(mem.NodeJ(P.ports(:,1))==P.ports(:,3)));
blue=[0 114 178]/255;orange=[213 94 0]/255;ink=[32 37 43]/255;
gray=[142 157 169]/255; gridcol=[217 222 227]/255;
fn='Times New Roman';fw=510.24;fh=322;
f=figure('Visible','off','Color','w','Units','points','Position',[70 70 fw fh],'Renderer','painters');
set(f,'defaultAxesFontName',fn,'defaultTextFontName',fn,'defaultAxesFontSize',8.85,...
    'defaultTextFontSize',8.85,'defaultTextColor',ink,'defaultAxesXColor',ink,'defaultAxesYColor',ink,...
    'defaultAxesLineWidth',.72,'defaultAxesTickDir','out','defaultAxesLabelFontSizeMultiplier',1.12);
boxes=[10 188 145 108;202 188 101 108;354 188 101 108;47 32 105 108;202 32 101 108;358 32 125 108];
ax=gobjects(6,1);
for i=1:6
 ax(i)=axes(f,'Units','points','Position',boxes(i,:),'Box','off','Tag',char(96+i));hold(ax(i),'on');
 ax(i).TickDir='out';ax(i).GridColor=gridcol;ax(i).GridAlpha=1;ax(i).GridLineWidth=.33;ax(i).Layer='bottom';
end
xy=[nodes(:,2)+.36*nodes(:,3),nodes(:,4)];
xy(:,1)=xy(:,1)/max(abs(xy(:,1)));xy(:,2)=xy(:,2)/max(xy(:,2));
a=ax(1);mkr={'o','s'};cols={blue,orange};tags={'Height','East–west'};
for part=1:2
 pg=P.height_group;if part==2,pg=P.east_west_group;end
 for e=1:height(mem)
  ij=[mem.NodeI(e),mem.NodeJ(e)];
  plot(a,xy(ij,1)*.335+part-1,xy(ij,2),'Color',gray,'LineWidth',.46,'Tag','member');
 end
 for g=1:2
  ix=P.ports(pg==g,3);assert(numel(ix)==2*numel(unique(ix)));
  scatter(a,xy(ix,1)*.335+part-1,xy(ix,2),10.7,cols{g},mkr{g},'filled','Tag','port');
 end
 text(a,part-1,-.11,tags{part},'HorizontalAlignment','center');
 text(a,part-1,-.225,sprintf('%d / %d',nnz(pg==1),nnz(pg==2)),'HorizontalAlignment','center');
end
xlim(a,[-.52 1.52]);ylim(a,[-.015 1.04]);axis(a,'off');
map=[linspace(.93,blue(1),128)',linspace(.97,blue(2),128)',linspace(.99,blue(3),128)'];
edges=linspace(.5935,.6006,129);
for pat=1:2
 a=ax(1+pat);pattern="height";if pat==2,pattern="east_west";end
 T=S(S.Pattern==pattern&S.Kernel=="range_only"&S.Load==1,:);
 eta=unique(T.Eta1);assert(numel(eta)==21 && height(T)==441);
 [~,ix]=ismember(T.Eta1,eta);[~,iy]=ismember(T.Eta2,eta);
 Z=nan(21);Z(sub2ind(size(Z),iy,ix))=T.J;
 assert(all(isfinite(Z),'all') && min(Z,[],'all')>=edges(1) && max(Z,[],'all')<=edges(end));
 ee=[-1,((log10(eta(1:end-1))+log10(eta(2:end)))/2)',1];
 for iy=1:21
  for ix=1:21
   ci=1+round(127*(Z(iy,ix)-edges(1))/(edges(end)-edges(1)));
   patch(a,ee([ix,ix+1,ix+1,ix]),ee([iy,iy,iy+1,iy+1]),map(ci,:),'EdgeColor',map(ci,:),'LineWidth',.16,'Tag','cell','UserData',Z(iy,ix));
  end
 end
 plot(a,[-1,1],[-1,1],'--','Color',ink,'LineWidth',.95,'Tag','equal');
 xlim(a,[-1,1]);ylim(a,[-1,1]);xticks(a,[-1,0,1]);yticks(a,[-1,0,1]);
 xticklabels(a,{'0.1','1','10'});yticklabels(a,{'0.1','1','10'});
 a.Layer='top';xlabel(a,'Zone 1 stiffness ratio');ylabel(a,'Zone 2 stiffness ratio');
end
cax=axes(f,'Units','points','Position',[465 188 9 108],'Color','none','Tag','scale');
hold(cax,'on');
for j=1:128
 patch(cax,[0,1,1,0],edges([j,j,j+1,j+1]),map(j,:),'EdgeColor','none','Tag','scale swatch');
end
set(cax,'XLim',[0,1],'YLim',[edges(1),edges(end)],'XTick',[],'YTick',[.594,.597,.600],...
 'YAxisLocation','right','FontName',fn,'FontSize',8.85,'Box','on','Layer','top','TickDir','out','TickLength',[.012,.012]);
ytickformat(cax,'%.3f');
a=ax(4);T=S(S.Pattern=="east_west"&S.Kernel=="range_only"&S.Load==1,:);
A=sortrows(T(abs(T.Eta1-T.Eta2)<1e-10,:),'Eta2');B=sortrows(T(abs(T.Eta1-.1)<1e-10,:),'Eta2');
plot(a,A.Eta2,A.J,'-','Color',blue,'LineWidth',1.22,'DisplayName','Both zones','Tag','both');
plot(a,B.Eta2,B.J,'--','Color',orange,'LineWidth',1.22,'DisplayName','Zone 2 only','Tag','selective');
set(a,'XScale','log','XMinorTick','off','YGrid','on');
xlim(a,[.1,10]);xticks(a,[.1,1,10]);xticklabels(a,{'0.1','1','10'});
ylim(a,[.592,.602]);yticks(a,.592:.002:.602);ytickformat(a,'%.3f');
xlabel(a,'Stiffness ratio');ylabel(a,'Nominal fatigue target');
l1=legend(a,'show','Location','southwest','Box','on','EdgeColor','w','Color','w','FontSize',8.85,'FontName',fn,'TextColor',ink,'AutoUpdate','off');
a=ax(5);
for pat=1:2
 pattern="height";spec='-o';if pat==2,pattern="east_west";spec='--s';end
 T=sortrows(E(E.Pattern==pattern&E.Kernel=="range_only"&E.Load==1,:),'Cells');
 plot(a,T.Cells,max(T.MinGap,T.MaxGap),spec,'Color',cols{pat},'LineWidth',1.2,...
     'MarkerSize',4,'MarkerFaceColor','w','DisplayName',tags{pat},'Tag',char(pattern));
end
set(a,'XScale','log','YScale','log','XMinorTick','off','YMinorTick','off','YGrid','on','YMinorGrid','off');
xlim(a,[.82,315]);xticks(a,[1 4 16 64 256]);xticklabels(a,{'1','4','16','64','256'});
ylim(a,[1e-4 .027]);yticks(a,[1e-4 1e-3 1e-2]);xlabel(a,'Parameter cells');ylabel(a,'Maximum endpoint gap');
l2=legend(a,'show','Location','southwest','Box','on','EdgeColor','w','Color','w','FontSize',8.85,'FontName',fn,'TextColor',ink,'AutoUpdate','off');
set([l1 l2],'ItemTokenSize',[15.5,11.0]);
a=ax(6);A=sortrows(M(M.Pattern=="east_west"&M.Eta1==.1&M.Eta2==.1,:),'Member');
B=sortrows(M(M.Pattern=="east_west"&M.Eta1==.1&M.Eta2==10,:),'Member');
assert(isequal(A.Member,B.Member) && height(A)==228);
change=B.J-A.J;eligible=find(A.J>.02*max(A.J));neg=eligible(change(eligible)<0);pos=eligible(change(eligible)>0);
[~,ord]=sort(change(neg),'ascend');neg=neg(ord(1:4));[~,ord]=sort(change(pos),'descend');pos=pos(ord(1:4));
idx=[neg;pos];[~,order]=sort(change(idx));idx=idx(order);
for j=1:numel(idx)
 g=1+(change(idx(j))>0);col=cols{g};
 plot(a,[0,change(idx(j))],[j,j],'-','Color',col,'LineWidth',1.32,'Tag','change');
 scatter(a,change(idx(j)),j,17,col,mkr{g},'filled','Tag','member endpoint');
end
yticks(a,1:numel(idx));yticklabels(a,string(A.Member(idx)));xline(a,0,'-','Color',gray,'LineWidth',.72);
xlabel(a,'Change in member target');ylabel(a,'Member number');ylim(a,[.5,numel(idx)+.5]);
a.XAxis.Exponent=0;xticks(a,[-.006,-.003,0,.002]);xticklabels(a,{'−0.006','−0.003','0','0.002'});
xlim(a,[1.10*min(change(idx)),max(.0025,1.17*max(change(idx)))]);
drawnow;
for j=2:6
 a=ax(j);a.XLabel.Units='points';p=a.XLabel.Position;p(2)=p(2)-.1;a.XLabel.Position=p;
 a.YLabel.Units='points';p=a.YLabel.Position;p(1)=p(1)-2.4;a.YLabel.Position=p;
end
for k=1:2
 l=l1;if k==2,l=l2;end
 l.Units='points';p=l.Position;l.Position=[boxes(k+3,1)+1 boxes(k+3,2)+1 p(3:4)];
end
ov=axes(f,'Units','points','Position',[0 0 fw fh],'Color','none','Visible','off','Tag','keys');
hold(ov,'on');xlim(ov,[0 fw]);ylim(ov,[0 fh]);axis(ov,'off');
for i=1:6
 lx=[10 163 316];xx=lx(mod(i-1,3)+1);yy=boxes(i,2)+boxes(i,4)+13;
 text(ov,xx,yy,['(' char(96+i) ')'],'FontSize',12.15,'FontWeight','bold','VerticalAlignment','middle','Tag','panel');
end
for i=1:2
 xx=44+52*(i-1);yy=309;col=cols{i};
 plot(ov,xx,yy,mkr{i},'Color',col,'MarkerSize',4.2,'MarkerFaceColor',col);
 text(ov,xx+6,yy,['Zone ' num2str(i)],'VerticalAlignment','middle');
 xx=boxes(i+1,1)+12;
 plot(ov,[xx xx+16],[yy yy],'--','Color',ink,'LineWidth',.95);
 text(ov,xx+20,yy,'Equal stiffness','VerticalAlignment','middle');
 xx=366+59*(i-1);yy=153;which={'Decrease','Increase'};
 plot(ov,xx,yy,mkr{i},'Color',col,'MarkerSize',4.2,'MarkerFaceColor',col);
 text(ov,xx+6,yy,which{i},'VerticalAlignment','middle');
end
text(ov,469.5,309,'J','FontAngle','italic','HorizontalAlignment','center','FontSize',10,'VerticalAlignment','middle');
set(f,'PaperUnits','points','PaperPosition',[0,0,fw,fh],'PaperSize',[fw,fh]);
annotation(f,'rectangle',[0 0 1 1],'Color','w','LineWidth',.01,'FaceColor','none');drawnow;
stem=fullfile(outputRoot,'Spatial_Stiffness');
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
print(f,[stem '.svg'],'-dsvg','-painters');print(f,[stem '.emf'],'-dmeta','-painters');
print(f,[stem '.png'],'-dpng','-r200');close(f);
end
