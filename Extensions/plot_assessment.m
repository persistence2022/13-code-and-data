function plot_assessment(dest,part,root)
if nargin<3,root=fileparts(mfilename('fullpath'));end
if nargin<1||isempty(dest),dest=fullfile(tempdir,'assessment_figures');end
if nargin<2,part="all";end
if ~exist(dest,'dir'),mkdir(dest);end
blue=[0 114 178]/255;orange=[213 94 0]/255;teal=[0 158 115]/255;
gray=[115 115 115]/255; purple=[167 72 131]/255;dark=[34 34 34]/255;
font='Times New Roman';
if any(part==["all","budgets"])
 F=loadt('Budgets','Fixed_budgets.csv');T=loadt('Budgets','Budget_details.csv');
 O=loadt('Budgets','By_operator.csv');G=F(F.policy=="goal",:);
 f=canvas(); a=panel(1,'Queries per path','Paths certified');
 stairs(a,G.queries,G.global_pass,'--','color',blue,'linewidth',1.35);
 stairs(a,G.queries,G.hybrid_pass,'-','color',teal,'linewidth',1.35);
 plot(a,G.queries(1:4:end),G.global_pass(1:4:end),'s','Color',blue,'MarkerSize',4,'MarkerFaceColor','w');
 plot(a,G.queries(1:4:end),G.hybrid_pass(1:4:end),'o','Color',teal,'MarkerSize',4,'MarkerFaceColor',teal);
 axis(a,[0 32 0 76]);a.XTick=0:8:32;a.YTick=0:18:72; key(a,{'Global','Hybrid'},'northwest')
 a=panel(2,'Queries saved per path','Paths');
 I=T.w==.1&T.r==.05&T.policy=="goal";
 g=T(I&T.test=="global_same_order",:);h=T(I&T.test=="hybrid",:);
 assert(isequal(g.path_id,h.path_id));
 v=g.joint-h.joint;assert(sum(v)==696&&all(v>=0))
 bar(a,0:22,histcounts(v,-.5:1:22.5),.83,'FaceColor',teal,'EdgeColor','none');
 xlim(a,[-1 23]);a.XTick=[0 5 10 15 20]; ylim(a,[0 max(12,ceil(max(histcounts(v,-.5:1:22.5))/4)*4)]);
 a=panel(3,'Structural operator','Total queries');
 for j=1:6
  plot(a,[j j],[O.hybrid(j) O.global_same_order(j)],'-','color',[.73 .76 .77],'LineWidth',1.2,'HandleVisibility','off')
 end
 plot(a,1:6,O.global_same_order,'s','Color',blue,'MarkerFaceColor','w','MarkerSize',5,'LineWidth',1);
 plot(a,1:6,O.hybrid,'o','Color',teal,'MarkerFaceColor',teal,'MarkerSize',5)
 axis(a,[.5 6.5 105 405]);a.YTick=150:50:400;a.XTick=1:6;a.XTickLabel=cellstr(O.operator);
 key(a,{'Global','Hybrid'},'south',2)
 a=panel(4,'Query order','Total queries');
 t=zeros(3,2);names=["uniform","residual","goal"];
 for j=1:3
  I=T.w==.1&T.r==.05&T.policy==names(j);
  t(j,:)=[sum(T.joint(I&T.test=="global_same_order")),sum(T.joint(I&T.test=="hybrid"))];
 end
 b=bar(a,t,.84,'EdgeColor','none');b(1).FaceColor=blue;b(2).FaceColor=teal;
 a.XTick=1:3;a.XTickLabel={'Uniform','Residual','Goal'};a.YTick=0:600:2400;axis(a,[.45 3.55 0 3150]);key(a,{'Global','Hybrid'},'north',2);
 saveart(f,'Figure_19')
end
if any(part==["all","mesh"])
 M=loadt('Mesh','Mesh_Summary.csv');H=M(M.family=="phase_coupled",:);
 T=H(H.recovery=="interior"|H.recovery=="right_top",:);assert(height(T)==17);
 f=canvas(); a=panel(1,'Elements along the strip','Demand  (10^{-5})');
 plot(a,T.nx,T.peak_D5*1e5,'-o','Color',blue,'MarkerSize',3.7,'MarkerFaceColor','w','LineWidth',1.05);
 plot(a,T.nx,T.peak_D5.*T.coarse_retention*1e5,'--s','Color',orange,'MarkerSize',3.7,'MarkerFaceColor','w','LineWidth',1.05);
 axis(a,[20 396 0 1.6]);a.YTick=0:.4:1.6;a.XTick=[32 96 192 288 384];key(a,{'Peak','Site 86'},'south',2)
 a=panel(2,'Elements along the strip','Demand retained (%)');
 plot(a,T.nx,T.coarse_retention*100,':','color',[.65 .65 .65],'LineWidth',.9,'HandleVisibility','off')
 k=ismember(T.nx,[64 192 320]); n=ismember(T.nx,[128 256 384]); i=~k&~n;
 plot(a,T.nx(i),T.coarse_retention(i)*100,'o','color',blue,'MarkerSize',4.5,'LineWidth',1.1)
 plot(a,T.nx(k),T.coarse_retention(k)*100,'s','color',teal,'MarkerFaceColor',teal,'MarkerSize',5)
 plot(a,T.nx(n),T.coarse_retention(n)*100,'^','color',orange,'MarkerFaceColor',orange,'MarkerSize',5)
 axis(a,[20 396 30 106]);a.XTick=[32 96 192 288 384];a.YTick=40:20:100;key(a,{'Interior','Centre','Node'},'northeast')
 a=panel(3,'Stress recovery at nodes','Demand retained (%)');
 rr=["right_top","left_top","right_bottom","left_bottom","average"];nx=[128 256 384];
 v=zeros(5,3);s=v;
 for i=1:5,for j=1:3
 t=H(H.nx==nx(j)&H.recovery==rr(i),:);
 v(i,j)=100*t.coarse_retention;s(i,j)=t.peak_D5*1e5;
 end,end
 for j=1:3
  cols=[blue;orange;teal];symbols='os^';
  plot(a,(1:5)+(j-2)*.19,v(:,j),symbols(j),'MarkerFaceColor',cols(j,:),'Color',cols(j,:),'MarkerSize',5);
 end
 a.XTick=1:5;a.XTickLabel={'UR','UL','LR','LL','Mean'}; axis(a,[.5 5.5 0 122]);a.YTick=0:25:100;key(a,{'128','256','384'},'north',3);
 a=panel(4,'Elements along the strip','Demand  (10^{-5})');
 idx=ismember(T.nx,[32 64 96 192 320]); Z=T(idx,:);
 b=bar(a,[Z.coarse85_ratio Z.coarse86_ratio Z.bolt95_ratio].*Z.peak_D5*1e5,.85,'EdgeColor','none');
 b(1).FaceColor=purple;b(2).FaceColor=orange;b(3).FaceColor=blue;
 a.XTick=1:5;a.XTickLabel=string(Z.nx);axis(a,[.45 5.55 0 1.85]);a.YTick=0:.4:1.6;key(a,{'85','86','95'},'north',3)
 saveart(f,'Figure_S11')
end
if any(part==["all","scale"])
 A=loadt('Scale','Summary.csv'); C=loadt('Scale','Combined.csv');
 names={'Direct','Uniform','Residual','Goal'};ff=["results","path_B","path_C"];
 col=[dark;gray;blue;orange];lc=[blue;orange;teal];sym='os^';pol=["direct","uniform","residual","goal"];
 f=canvas();a=panel(1,'Loading path','Predictions retained');
 G=reshape(64-A.queries,4,[])';
 h=bar(a,G(:,3),'FaceColor',blue,'EdgeColor','none','BarWidth',.45);hold(a,'on');
 plot(a,1:3,G(:,4),'^','LineWidth',1.05,'MarkerFaceColor','w','color',orange,'MarkerSize',6);
 a.XTick=1:3;a.XTickLabel={'A','B','C'};axis(a,[.5 3.5 -.3 7]);a.YTick=0:5;key(a,{'Residual','Goal'},'north',2)
 a=panel(2,'Goal-aware queries','Relative width');
 a.YScale='log';a.YMinorGrid='off';
 for i=1:3
 t=loadt('Scale',char(ff(i)),'Trajectory.csv');t=t(t.policy=="goal"&t.budget>=54,:);
 plot(a,t.budget,t.width,'-','LineWidth',1,'color',lc(i,:),'Marker',sym(i),'MarkerFaceColor','w','MarkerSize',4);
 end
 plot(a,[54 64],[.1 .1],'--','color',gray)
 axis(a,[53.6 64.4 1e-9 10]);a.YTick=10.^(-8:2:0);a.XTick=54:2:64;key(a,{'A','B','C'},'southwest')
 a=panel(3,'Evaluation method','Online time (s)');
 times=zeros(3,4);
 for i=1:3
   t=loadt('Scale',char(ff(i)),'Timing.csv');
   for j=1:4,times(:,j)=times(:,j)+t.online_s(t.policy==pol(j));end
 end
 for j=1:4
   plot(a,[j-.23 j+.23],[1 1]*C.mean_s(j),'-','color',col(j,:),'linewidth',1.5)
   plot(a,j+[-.14 0 .14],times(:,j),'o','MarkerSize',5,'Color',col(j,:),'MarkerFaceColor','w','LineWidth',1.15);
 end
 a.XTick=1:4;a.XTickLabel=names;axis(a,[.5 4.5 16 30]);a.YTick=16:3:30;
 a=panel(4,'Evaluation method','Mean time (s)');
 solve=sum(reshape(A.mean_solve_s,4,[]),2);
 res=sum(reshape(A.mean_residual_s,4,[]),2);
 v=bar(a,[solve res C.mean_s-solve-res C.mean_with_one_calibration_s-C.mean_s],'stacked','EdgeColor','none','BarWidth',.55);
 v(1).FaceColor=gray;v(2).FaceColor=[86 180 233]/255;v(3).FaceColor=dark;v(4).FaceColor=[230 159 0]/255;
 a.XTick=1:4;a.XTickLabel=names;axis(a,[.5 4.5 0 41]);a.YTick=0:10:30;
 key(a,{'Solves','Residuals','Other','Calibration'},'north',2)
 saveart(f,'Figure_S12')
end

if any(part==["all","exchange"])
 E=loadt('Exchange','Derived','Exchange_cases.csv'); T=E(E.transfer=="opposite",:);
 S=E(E.transfer=="matched_same",:); assert(height(S)==56&&height(T)==60)
 f=canvas();a=panel(1,'Distance from exchange','Location loss (%)');a.XScale='log';a.YScale='log';a.YMinorGrid='off';a.XMinorGrid='off';
 cc=[blue;orange];mm='os';ls={'-','--'};
 for i=1:2
   for side=[-1 1]
    j=T.exponent==(2*i+1)&T.side==side;
    if side<0,fc=cc(i,:);else,fc='w';end
    plot(a,T.offset(j),100*T.actual_loss(j),'Marker',mm(i),'LineStyle',ls{i},'LineWidth',1,'Color',cc(i,:),'MarkerFaceColor',fc,'MarkerSize',4,'HandleVisibility',vis(side));
   end
 end
 axis(a,[5e-8 1e-2 2e-5 10]);a.XTick=10.^(-7:2:-3);a.YTick=10.^(-4:1:1); key(a,{'Third power','Fifth power'},'northwest')
 a=panel(2,'Peak residual (N)','Location loss (%)');
 for i=1:2
   j=T.exponent==(2*i+1)&T.offset<=.002;
   plot(a,T.max_force_residual_N(j),100*T.actual_loss(j),mm(i),'Color',cc(i,:),'MarkerFaceColor','w','LineWidth',1.05,'MarkerSize',4)
 end
 plot(a,S.max_force_residual_N,S.actual_loss*100,'^','Color',teal,'MarkerFaceColor',teal,'MarkerSize',4);
 axis(a,[-15 600 -.12 2.6]);a.XTick=0:150:600; a.YTick=0:.5:2.5;
 key(a,{'Across, third','Across, fifth','Same side'},'northwest')
 a=panel(3,'Peak interval width (%)','Location loss (%)');a.XScale='log';a.YScale='log';a.YMinorGrid='off';a.XMinorGrid='off';
 for i=1:2
   j=T.exponent==(2*i+1);
   plot(a,T.width(j)*100,100*T.actual_loss(j),mm(i),'Color',cc(i,:),'MarkerFaceColor','w','MarkerSize',4,'LineWidth',1.05)
 end
 axis(a,[.0007 350 .00002 10]);a.XTick=10.^(-3:1:2);a.YTick=10.^(-4:1:1);
 plot(a,[10 10],ylim(a),':','Color',gray,'LineWidth',1.1);
 plot(a,xlim(a),[.01 .01],'--','Color',gray,'LineWidth',1.1);key(a,{'Third power','Fifth power'},'northwest')
 a=panel(4,'Acceptance rule','Transfers accepted');
 J=[T.width<=.10,T.width<=.10&T.loss<=.05,T.width<=.10&T.loss<=.0001];
 K=1e-4*ones(1,3);over=sum(J&(T.actual_loss>K),1);
 b=bar(a,[sum(J,1)-over;over]','stacked','BarWidth',.58,'EdgeColor','none');
 b(1).FaceColor=teal;b(2).FaceColor=orange;
 a.XTick=1:3;a.XTickLabel={'Width','Joint 5%','Joint 0.01%'};axis(a,[.45 3.55 0 56]);a.YTick=0:10:40;
 key(a,{'Within target','Above target'},'north',2)
 saveart(f,'Figure_20')
end
 function s=vis(v)
 if v<0,s='on';else,s='off';end
 end

 function t=loadt(varargin)
  t=readtable(fullfile(root,varargin{:}),'TextType','string','VariableNamingRule','preserve');
 end
 function h=canvas()
  h=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 16.89 11.45],'Renderer','painters','PaperUnits','centimeters','PaperSize',[16.89 11.45],'PaperPosition',[0 0 16.89 11.45]);
 end
 function ax=panel(k,x,y)
  left=.091+.5*mod(k-1,2);bottom=.593-.488*floor((k-1)/2);
  ax=axes(f,'Units','normalized','Position',[left bottom .384 .352],'FontName',font,'FontSize',9,'TickDir','out','Box','off','LineWidth',.7,'XColor',dark,'YColor',dark,'YGrid','on','GridColor',[.68 .71 .73],'GridAlpha',1,'GridLineStyle',':','Layer','bottom');
  hold(ax,'on'); xlabel(ax,x,'FontName',font,'FontSize',9);ylabel(ax,y,'FontName',font,'FontSize',9);
  annotation(f,'textbox',[left-.087 bottom+.326 .056 .066],'String',['(' char(96+k) ')'],'Margin',0,'EdgeColor','none','FontName',font,'FontSize',10,'FontWeight','bold','Color',dark,'HorizontalAlignment','center');
 end
 function key(ax,l,loc,n)
 if nargin<4,n=1;end
 h=legend(ax,l,'Location',loc,'FontSize',8.5,'FontName',font,'Box','off','NumColumns',n,'AutoUpdate','off');h.ItemTokenSize=[13 8];
 end
 function saveart(h,nm)
 drawnow; savefig(h,fullfile(dest,[nm '.fig']));
 print(h,fullfile(dest,[nm '.pdf']),'-dpdf','-painters');
 if ispc,print(h,fullfile(dest,[nm '.emf']),'-dmeta','-painters');end
 close(h)
 end
end




