function plot_exchange(pathRoot,angleRoot,outputRoot,crossingRoot)
if nargin<4,crossingRoot=pathRoot;end
C=readtable(fullfile(crossingRoot,'critical_load_effects.csv'),'TextType','string');
assert(height(C)==6);
H=readtable(fullfile(crossingRoot,'channel_exchange.csv'),'TextType','string');
H=H(H.Scale=="Design" & H.Adjacent=="Xplus+Yplus" & H.Opposite=="Xplus+Xminus",:);
assert(height(H)==1 && H.Member==147 && H.End==2 && H.Phi==331.25 && H.Theta==120 && H.Load==1.0756);
if ~isfolder(outputRoot),mkdir(outputRoot);end
T=readtable(fullfile(pathRoot,'contrast_paths.csv'),'TextType','string');
P=readtable(fullfile(pathRoot,'threshold_paths.csv'),'TextType','string');
U=readtable(fullfile(angleRoot,'angle_enclosures.csv'));
assert(height(T)==438 && height(P)==318 && U.Remaining(end)==0);
upper=U.GlobalAcceptedBound(end);
code=["Adjacent","Opposite"];blue=[0 114 178]/255;orange=[213 94 0]/255;
ink=[32 37 43]/255;gray=[127 143 155]/255;light=[209 216 221]/255;
fw=510.24;row=109;offset=128+row;fh=317+offset;fn='Times New Roman';
f=figure('Visible','off','Color','w','Units','points','Position',[70 70 fw fh],'Renderer','painters');
set(f,'defaultAxesFontName',fn,'defaultTextFontName',fn,'defaultAxesFontSize',8.85,...
'defaultTextFontSize',8.85,'defaultTextColor',ink,'defaultAxesXColor',ink,'defaultAxesYColor',ink,...
'defaultAxesLineWidth',.72,'defaultAxesTickDir','out','defaultAxesLabelFontSizeMultiplier',1.12);
boxes=[46 186 199 107;300 186 199 107;46 32 199 101;300 32 199 101];
boxes(:,2)=boxes(:,2)+offset;
a=gobjects(6,1);
for j=1:4
 a(j)=axes(f,'Units','points','Position',boxes(j,:),'Box','off','Tag',char(96+j));hold(a(j),'on');
 a(j).GridColor=light;a(j).GridAlpha=1;a(j).GridLineWidth=.33;
 a(j).Layer='bottom';a(j).YGrid='on';a(j).YAxis.Exponent=0;a(j).XAxis.Exponent=0;
end
clr={orange,blue};
for j=1:2
 ax=a(j);r=T(T.Class==code(j) & abs(T.Contrast)<=.500001,:);z=r.Contrast;
 m=[129,130,135,136,141,142,147,148];v=r{:,5:12};
 assert(max(abs(v(z==0,:)-r.Maximum(z==0)))<1e-10)
 base=r.Maximum(z==0);v=1e4*(v-base);J=1e4*(r.Maximum-base);
 assert(max(abs(max(v,[],2)-J))<1e-10);
 if j==1
  reps=[1,3,4,5];pair=[2,8,7,6];ln={'135, 148','136, 147'};
 else
  reps=[1,2];pair=[4,3];ln={'129, 136, 141, 148','130, 135, 142, 147'};
 end
 assert(max(abs(v(:,reps)-v(:,pair)),[],'all')<1e-7)
 line(ax,[0 0],[-1.55 1.95],'Color',light,'LineWidth',.55);
 line(ax,[-.5 .5],[0 0],'Color',gray,'LineWidth',.56);
 for k=reps
  plot(ax,z,v(:,k),'-','Color',gray,'LineWidth',.83,'Tag',['Member ' num2str(m(k))]);
 end
 plot(ax,z,J,'-','Color',clr{j},'LineWidth',1.6,'Tag','Governing member');
 ix=find(abs(10*z-round(10*z))<1e-8);
 mk={'s','o'};plot(ax,z(ix),J(ix),mk{j},'Color',clr{j},'LineWidth',.9,'MarkerSize',3.3,'MarkerFaceColor','w');
 text(ax,-.475,1.69,ln{1},'Color',ink,'FontSize',8.65,'HorizontalAlignment','left');
 text(ax,.475,1.69,ln{2},'Color',ink,'FontSize',8.65,'HorizontalAlignment','right');
 xlim(ax,[-.515 .515]);ylim(ax,[-1.5 1.95]);xticks(ax,-.5:.25:.5);
 xticklabels(ax,{'−0.50','−0.25','0','0.25','0.50'});yticks(ax,-1.5:.5:1.5);
 yticklabels(ax,{'−1.5','−1','−0.5','0','0.5','1','1.5'});
 xlabel(ax,'Signed stiffness contrast');ylabel(ax,'Member index change (×10⁻⁴)','Interpreter','none');
end
ax=a(3);
xlim(ax,[1.07545 1.07575]);ylim(ax,[-6.8 6.8]);yticks(ax,-6:3:6);
yticklabels(ax,{'−6','−3','0','3','6'});xticks(ax,[1.0755,1.0756,1.0757]);xtickformat(ax,'%.4f');
line(ax,[1.07545,1.07575],[0 0],'Color',ink,'LineWidth',.9);
line(ax,[1.0756 1.0756],[-6.8 6.8],'Color',gray,'LineStyle',':','LineWidth',.87);
for j=1:2
 w=P(P.Class==code(j),:);
 ls={'-','--'};mk={'s','o'};
 plot(ax,w.Load,w.Margin*1e4,ls{j},'Color',clr{j},'LineWidth',1.42,'Tag',char(code(j)));
 ind=abs(w.Load-1.0756)<1e-9;assert(sum(ind)==1);
 plot(ax,w.Load(ind),w.Margin(ind)*1e4,mk{j},'Color',clr{j},'LineWidth',1.2,'MarkerSize',4.4,'MarkerFaceColor','w');
end
ax=a(4);
xlim(ax,[1.07568 1.07622]);ylim(ax,[-20 20]);yticks(ax,-20:10:20);
yticklabels(ax,{'−20','−10','0','10','20'});xticks(ax,[1.0757,1.0760,1.0762]);xtickformat(ax,'%.4f');
line(ax,[1.07568,1.07622],[0 0],'Color',ink,'LineWidth',.9);
w=P(P.Class=="Uniform" & P.Load>=1.0757-1e-9 & P.Load<=1.0762+1e-9,:);
x=w.Load;upperCurve=1e4*(upper*(x/1.0762).^3-.8);lowerCurve=1e4*w.Margin;
assert(all(lowerCurve<=upperCurve) && max(upperCurve)<0);
patch(ax,[x;flip(x)],[upperCurve;flip(lowerCurve)],[.88 .91 .93],'EdgeColor','none','Tag','Interval for uniform maximum');
plot(ax,x,lowerCurve,':','Color',ink,'LineWidth',1.07,'Tag','Attained at uniform 0.1');
plot(ax,x,upperCurve,'-','Color',ink,'LineWidth',1.25,'Tag','Uniform bound');
w=P(P.Class=="Opposite" & P.Load>=1.0757-1e-9 & P.Load<=1.0762+1e-9,:);
y=w.Margin*1e4;assert(min(y)>0 && max(abs(x-w.Load))<1e-9)
plot(ax,x,y,'--','Color',blue,'LineWidth',1.42,'Tag','Opposite lower witness');
for j=3:4
 xlabel(a(j),'Load multiplier');ylabel(a(j),'Margin above threshold (×10⁻⁴)','Interpreter','none');
end
a(5)=axes(f,'Units','points','Position',[54,30+row,445,77],'Box','off','Tag','e');
ax=a(5);hold(ax,'on');
xlim(ax,[75.53,76.33]);ylim(ax,[.50,3.5]);yticks(ax,1:3);
yticklabels(ax,{'A20','A24','Design'});xticks(ax,75.6:.1:76.3);xtickformat(ax,'%.1f');
ax.GridColor=light;ax.GridAlpha=1;ax.GridLineWidth=.33;ax.Layer='bottom';ax.XGrid='on';
pairs=["A20MATCH","A24","Design"];
for j=1:3
    v=C(C.Scale==pairs(j),:);
    assert(height(v)==2 && max(v.UniformUpper-v.UniformLower)<1e-8 && max(v.MixedUpper-v.MixedLower)<1e-8)
    adj=v.Class=="Adjacent";opp=v.Class=="Opposite";
    h=@(l,u)1e3*((l+u)/2-1);
    z=[h(v.MixedLower(adj),v.MixedUpper(adj)),h(v.MixedLower(opp),v.MixedUpper(opp)),h(v.UniformLower(1),v.UniformUpper(1))];
    assert(all(z>75.53&z<76.33));
    plot(ax,[min(z),max(z)],[j j],'-','Color',gray,'LineWidth',.88,'Tag',char(pairs(j)));
    symbols={'s','o','^'};colors={orange,blue,ink};
    for w=1:3
        plot(ax,z(w),j,symbols{w},'Color',colors{w},'MarkerFaceColor','w','MarkerSize',4.8,'LineWidth',1.20);
    end
end
xlabel(ax,'Critical load increment (×10⁻³)','Interpreter','none');
ylabel(ax,'Stiffness pair');
a(6)=axes(f,'Units','points','Position',[54,30,445,58],'Box','off','Tag','f');
ax=a(6);hold(ax,'on');xlim(ax,[-2.5,.75]);ylim(ax,[.45,2.55]);yticks(ax,[1 2]);
yticklabels(ax,{'Opposite','Adjacent'});xticks(ax,-2.5:.5:.5);
xticklabels(ax,{'−2.5','−2.0','−1.5','−1.0','−0.5','0','0.5'});
ax.GridColor=light;ax.GridAlpha=1;ax.GridLineWidth=.33;ax.Layer='bottom';ax.XGrid='on';
line(ax,[0 0],[.45 2.55],'Color',ink,'LineStyle',':','LineWidth',1.08);
z=[H.AdjacentDz,H.OppositeDz];
total=z+[H.AdjacentDy,H.OppositeDy];
for j=1:2
    xpos=1e4*([z(j) total(j)]-.8);
    yval=3-j;
    plot(ax,xpos,[yval yval],'-','Color',clr{j},'LineWidth',1.48,'Tag',char(code(j)));
    plot(ax,xpos(1),yval,mk{j},'Color',clr{j},'MarkerSize',5.9,'LineWidth',1.20,'MarkerFaceColor','w');
    plot(ax,xpos(2),yval,mk{j},'Color',clr{j},'MarkerSize',5.9,'LineWidth',1.20,'MarkerFaceColor',clr{j});
end
xlabel(ax,'Margin above threshold (×10⁻⁴)','Interpreter','none');
drawnow;
for j=1:6
 ax=a(j);ax.YLabel.Units='points';h=ax.YLabel.Position;h(1)=-24.6;if j==5,h(1)=-35;end;ax.YLabel.Position=h;
 ax.XLabel.Units='points';h=ax.XLabel.Position;h(2)=-15.8;ax.XLabel.Position=h;
end
ov=axes(f,'Units','points','Position',[0 0 fw fh],'Color','none','Visible','off','Tag','keys');
hold(ov,'on');xlim(ov,[0 fw]);ylim(ov,[0 fh]);axis(ov,'off');
for j=1:4
 x=5+254*mod(j-1,2);y=boxes(j,2)+boxes(j,4)+12;
 text(ov,x,y,['(' char(96+j) ')'],'FontSize',12.15,'FontWeight','bold','VerticalAlignment','middle','Tag','panel');
end
for j=1:2
 tag={'Adjacent','Opposite'};x=48+(j-1)*254;
 key(ov,x,305+offset,gray,'-','Members');
 key(ov,x+83,305+offset,clr{j},'-',[tag{j} ' maximum']);
end
key(ov,48,145+offset,orange,'-','Adjacent');key(ov,135,145+offset,blue,'--','Opposite');
key(ov,292,145+offset,blue,'--','Opposite');key(ov,361,145+offset,ink,'-','Upper bound');key(ov,445,145+offset,ink,':','Uniform 0.1');
text(ov,5,119+row,'(e)','FontSize',12.15,'FontWeight','bold','VerticalAlignment','middle','Tag','panel');
xs=[81,226,371];labs={'Adjacent lines','Opposite lines','Uniform minimum'};
for j=1:3
 plot(ov,xs(j),119+row,symbols{j},'Color',colors{j},'MarkerFaceColor','w','MarkerSize',4.8,'LineWidth',1.2);
 text(ov,xs(j)+8,119+row,labs{j},'VerticalAlignment','middle','FontSize',8.85);
end
text(ov,5,99,'(f)','FontSize',12.15,'FontWeight','bold','VerticalAlignment','middle','Tag','panel');
labels={'Vertical-axis moment only','Both channels'};
for j=1:2
    keyx=111+(j-1)*188;fill={'w',ink};
    plot(ov,keyx,99,'s','Color',ink,'MarkerSize',4.9,'LineWidth',1,'MarkerFaceColor',fill{j});
    plot(ov,keyx+10,99,'o','Color',ink,'MarkerSize',4.9,'LineWidth',1,'MarkerFaceColor',fill{j});
    text(ov,keyx+19,99,labels{j},'FontSize',8.85,'VerticalAlignment','middle');
end
set(f,'PaperUnits','points','PaperPosition',[0,0,fw,fh],'PaperSize',[fw,fh]);
annotation(f,'rectangle',[0 0 1 1],'Color','w','LineWidth',.01,'FaceColor','none');drawnow;
stem=fullfile(outputRoot,'Joint_Placement');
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
close(f);
end
function key(ov,x,y,col,ls,str)
plot(ov,[x x+15],[y y],ls,'Color',col,'LineWidth',1.18);
text(ov,x+18,y,str,'VerticalAlignment','middle','FontSize',8.85);
end
