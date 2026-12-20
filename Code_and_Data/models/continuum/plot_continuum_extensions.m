function plot_continuum_extensions(R,O)
if ~exist(O,'dir'),mkdir(O);end
C=jsondecode(fileread(fullfile(R,'results','control_plot_data.json')));T=jsondecode(fileread(fullfile(R,'results','thickness_plot_data.json')));G=jsondecode(fileread(fullfile(R,'results','geometry_plot_data.json')));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9.2,'defaultTextFontSize',9.2,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1,'defaultAxesGridAlpha',1,'defaultAxesMinorGridAlpha',1,'defaultAxesGridColor',[.85,.85,.85],'defaultAxesMinorGridColor',[.90,.90,.90],'defaultLineLineWidth',1.25,'defaultFigureColor','w');
blue=[0,.447,.741];orange=[.85,.325,.098];green=[.2,.6,.3];purple=[.49,.18,.56];
f=fignew; a=panel(1);hold(a,'on'); E=G.visible_exterior_mesh_edges;disp(size(E));
xx=[squeeze(E(:,1,1)),squeeze(E(:,2,1)),nan(size(E,1),1)]';yy=[squeeze(E(:,1,2)),squeeze(E(:,2,2)),nan(size(E,1),1)]';zz=[squeeze(E(:,1,3)),squeeze(E(:,2,3)),nan(size(E,1),1)]';
plot3(a,xx(:),yy(:),zz(:),'Color',[.45,.62,.72],'LineWidth',.25);
for j=1:2,b=squeeze(G.bolts(j,:,:));plot3(a,b(:,1),b(:,2),b(:,3),'-o','Color',orange,'LineWidth',2,'MarkerSize',3,'MarkerFaceColor',orange);end
for x=[-24,0,24],quiver3(a,x,-8,8,0,0,7,0,'Color',blue,'LineWidth',1.5,'MaxHeadSize',.7);end
axis(a,'equal');view(a,[-43,25]);grid(a,'on');xlabel(a,'x (mm)');ylabel(a,'y (mm)');zlabel(a,'z (mm)');title(a,'(a) Actual exterior mesh edges, h = 1 mm');
a=panel(2);axis(a,[0,1,0,1]);axis(a,'off');hold(a,'on');title(a,'(b) Actual pretension and locking sequence');
xs=[.16,.5,.84];labs={'Seat','Pretension','Lock + external path'};sub={'10 N / bolt','4000 N / bolt',sprintf('Fixed section\ndisplacement')};
for j=1:3
 x=xs(j);plot(a,[x-.09,x+.09],[.35,.35],'Color',[.3,.3,.3],'LineWidth',5);plot(a,[x-.09,x+.09],[.65,.65],'Color',[.3,.3,.3],'LineWidth',5);plot(a,[x,x],[.22,.78],'Color',orange,'LineWidth',3);plot(a,[x-.025,x+.025],[.49,.51],'w','LineWidth',3);
 if j<3,quiver(a,x,.71,0,.12,0,'Color',orange,'MaxHeadSize',1);quiver(a,x,.29,0,-.12,0,'Color',orange,'MaxHeadSize',1);else,plot(a,[x-.04,x+.04],[.48,.48],'k','LineWidth',2);plot(a,[x-.04,x+.04],[.52,.52],'k','LineWidth',2);end
 text(a,x,.93,labs{j},'HorizontalAlignment','center','FontSize',9);text(a,x,.08,sub{j},'HorizontalAlignment','center','FontSize',8.2);
end
for x=[.31,.65],quiver(a,x,.51,.065,0,0,'Color',blue,'MaxHeadSize',1);end
a=panel(3);hold(a,'on');rectangle(a,'Position',[-32,-16,64,32],'EdgeColor','k');
for c=[-16,16],rectangle(a,'Position',[c-8,-8,16,16],'EdgeColor',[.5,.5,.5],'LineStyle','--');rectangle(a,'Position',[c-4,-4,8,8],'EdgeColor',orange,'FaceColor',[1,1,1],'LineWidth',1.3);end
scatter(a,G.xy(:,1),G.xy(:,2),16,blue,'filled');[~,cu]=max(C.nosep_h1_n65_surface.unilateral.D);[~,cn]=max(C.nosep_h1_n65_surface.nosep.D);xu=C.nosep_h1_n65_surface.unilateral.coords(cu,:);xn=C.nosep_h1_n65_surface.nosep.coords(cn,:);plot(a,xu(1),xu(2),'p','MarkerSize',11,'MarkerFaceColor',orange,'MarkerEdgeColor','k');plot(a,xn(1),xn(2),'s','MarkerSize',7,'MarkerFaceColor',green,'MarkerEdgeColor','k');axis(a,'equal');xlim(a,[-35,35]);ylim(a,[-19,19]);xlabel(a,'x (mm)');ylabel(a,'y (mm)');title(a,'(c) The same 45 physical x-y sites');
a=panel(4);hold(a,'on');axis(a,[0,1,-1,9]);
for z=G.native_z',plot(a,[.12,.45],[z,z],'-','Color',[.65,.65,.65]);plot(a,.28,z,'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4);end
for z=G.common_z',plot(a,[.6,.9],[z,z],'Color',[.65,.65,.65]);plot(a,.75,z,'s','Color',orange,'MarkerFaceColor',orange,'MarkerSize',5);end

set(a,'XTick',[.28,.75],'XTickLabel',{'9 native layers','5 common layers'});ylabel(a,'Upper-plate z (mm)');title(a,'(d) Native sampling and common layers');box(a,'on');
emit(f,O,'continuum_structure_and_observation');
f=fignew; A=readtable(fullfile(R,'results','formal_h1_n65_control_state_metrics.csv'));B=readtable(fullfile(R,'results','nosep_h1_n65_control_state_metrics.csv'));A=A(A.path_index>=0,:);B=B(B.path_index>=0,:);t=(0:64)'/64;
for i=1:2,a=panel(i);hold(a,'on');if i==1,V=A;lab='(a) Separation permitted';else,V=B;lab='(b) Normal separation prevented';end
 plot(a,t,V.Fz_N/1000,'k--');plot(a,t,V.contact_Fz_N/1000,'Color',blue);plot(a,t,(V.bolt1_N+V.bolt2_N)/1000,'Color',orange);yline(a,0,':','Alpha',1,'HandleVisibility','off');xlabel(a,'Path coordinate t');ylabel(a,'Signed vertical force (kN)');title(a,lab);grid(a,'on');legend(a,{'External','Interface normal','Sum of bolt axial'},'Location','northoutside','FontSize',8);ylim(a,[-2,13]);end
a=panel(3);hold(a,'on');plot(a,t,A.CPRESS_max_MPa,'Color',blue);plot(a,t,A.CPRESS_min_MPa,'--','Color',blue);plot(a,t,B.CPRESS_max_MPa,'Color',orange);plot(a,t,B.CPRESS_min_MPa,'--','Color',orange);yline(a,0,':','Alpha',1,'HandleVisibility','off');xlabel(a,'Path coordinate t');ylabel(a,'Signed contact pressure (MPa)');title(a,'(c) Tensile traction is part of the control');grid(a,'on');legend(a,{'Permitted, max','Permitted, min','Prevented, max','Prevented, min'},'Location','northoutside','FontSize',8);
a=panel(4);semilogy(a,t,max(A.COPEN_max_mm,1e-8),'Color',blue);hold(a,'on');semilogy(a,t,max(B.COPEN_max_mm,1e-8),'Color',orange);xlabel(a,'Path coordinate t');ylabel(a,'Largest positive COPEN (mm)');title(a,'(d) Opening and finite constraint compliance');grid(a,'on');legend(a,{'Separation permitted','Normal separation prevented'},'Location','south','FontSize',8);ylim(a,[1e-8,.1]);
emit(f,O,'normal_constraint_load_transfer');
f=fignew;Us=C.nosep_h1_n65_surface.unilateral;Ns=C.nosep_h1_n65_surface.nosep;Um=C.nosep_h1_n65_mid.unilateral;Nm=C.nosep_h1_n65_mid.nosep;
a=panel(1);loglog(a,Ns.D,Us.D,'o','Color',orange,'MarkerSize',4);hold(a,'on');loglog(a,Nm.D,Um.D,'s','Color',blue,'MarkerSize',4);xx=[min([Ns.D(:);Nm.D(:)])/2,max([Us.D(:);Um.D(:)])*2];loglog(a,xx,xx,'k:');xlim(a,[10^floor(log10(xx(1))) 10^ceil(log10(xx(2)))]);ylim(a,[10^floor(log10(xx(1))) 10^ceil(log10(xx(2)))]);xlabel(a,'D_5 (normal separation prevented)');ylabel(a,'D_5 (separation permitted)');title(a,'(a) All matched fixed material sites');grid(a,'on');legend(a,{'Exterior','Mid-plane','Equality'},'Location','southeast','FontSize',8);
a=panel(2);vals=[max(range(Us.S,1)),max(range(Ns.S,1));max(range(Um.S,1)),max(range(Nm.S,1))];bb=bar(a,vals);bb(1).FaceColor=blue;bb(2).FaceColor=orange;set(a,'YScale','log','XTickLabel',{'Exterior','Mid-plane'});ylim(a,[.03 100]);ylabel(a,'Largest fixed-site stress range (MPa)');title(a,'(b) Absolute ranges before the fifth power');grid(a,'on');legend(a,{'Separation permitted','Normal separation prevented'},'Location','northoutside','FontSize',8);
a=panel(3);[~,iu]=max(Us.prefix,[],2);[~,in]=max(Ns.prefix,[],2);stairs(a,t(2:end),iu(2:end),'Color',blue);hold(a,'on');stairs(a,t(2:end),in(2:end),'Color',orange);xlabel(a,'Observed path prefix t');ylabel(a,'Canonical x-y site index');title(a,'(c) Exterior control-location changes persist');grid(a,'on');ylim(a,[0,46]);legend(a,{'Separation permitted','Normal separation prevented'},'Location','northoutside','FontSize',8);
a=panel(4);eu=sqrt(sum((Us.delta-Us.linear_fit).^2,1)./sum(Us.delta.^2,1));en=sqrt(sum((Ns.delta-Ns.linear_fit).^2,1)./sum(Ns.delta.^2,1));semilogy(a,1:45,eu,'-o','Color',blue,'MarkerSize',3);hold(a,'on');semilogy(a,1:45,en,'-s','Color',orange,'MarkerSize',3);xlabel(a,'Canonical x-y site index');ylabel(a,'Relative history-fit L_2 residual');title(a,'(d) Departure from linear load superposition');grid(a,'on');legend(a,{'Separation permitted','Normal separation prevented'},'Location','northoutside','FontSize',8);
emit(f,O,'fixed_material_counterfactual');
f=fignew;P=T.formal_h1_n65;P2=T.formal_h2_n65;P4=T.formal_h4_n65;P43=T.formal_h4d3_n65;N=T.nosep_h1_n65;j=P.surface_critical_index_1based;[~,k]=min(P.S(:,j,end));
a=panel(1);s=squeeze(P.S(k,j,:)-P.S(1,j,:));sl=squeeze(P.linear(k,j,:)-P.linear(1,j,:));plot(a,s,P.z,'o-','Color',blue);hold(a,'on');plot(a,sl,P.z,'--','Color',orange);xline(a,0,':','Alpha',1,'HandleVisibility','off');yline(a,4,':','Alpha',1,'HandleVisibility','off');ylim(a,[-.3,8.3]);xlabel(a,'Load-induced S_{11} (MPa)');ylabel(a,'z (mm)');title(a,sprintf('(a) Native profile at (8, 8), t = %.3f',P.t(k)));grid(a,'on');legend(a,{'Native nodal profile','Mean + linear bending'},'Location','northoutside','FontSize',8);
a=panel(2);hold(a,'on');Ps={P4,P2,P43,P};cols={[.5,.5,.5],orange,green,blue};labs={'h = 4 mm','h = 2 mm','h = 4/3 mm','h = 1 mm'};
for q=1:4,V=Ps{q};ji=find(V.xy(:,1)==8 & V.xy(:,2)==8);v=squeeze(range(V.S(:,ji,:),1));plot(a,v,V.z,'-o','Color',cols{q},'MarkerSize',4);end
ylim(a,[-.3,8.3]);xlabel(a,'Fixed-history S_{11} range (MPa)');ylabel(a,'z (mm)');title(a,'(b) Attenuation near the middle plane');grid(a,'on');legend(a,labs,'Location','northoutside','FontSize',8);
a=panel(3);hold(a,'on');for q=1:4,V=Ps{q};ji=find(V.xy(:,1)==8 & V.xy(:,2)==8);semilogx(a,V.native_D5(ji,:),V.z,'-o','Color',cols{q},'MarkerSize',4);end
set(a,'XScale','log');ylim(a,[-.3,8.3]);xlim(a,[1e-12,.01]);xlabel(a,'Fixed-site D_5 at (8, 8)');ylabel(a,'z (mm)');title(a,'(c) Component attenuation and demand sensitivity');grid(a,'on');legend(a,labs,'Location','northoutside','FontSize',8);
[xyP,orderP]=sortrows(P.xy,[1 2]);[xyN,orderN]=sortrows(N.xy,[1 2]);assert(isequal(xyP,xyN));
profileDisplay=struct('ordering','ascending x, then ascending y','xy_mm',xyP,...
    'unilateral_original_row',orderP,'noseparation_original_row',orderN,...
    'unilateral_profile_relative_residual',P.profile_relative_residual(orderP),...
    'noseparation_profile_relative_residual',N.profile_relative_residual(orderN));
fid=fopen(fullfile(O,'thickness_profile_display_data.json'),'w','n','UTF-8');fwrite(fid,jsonencode(profileDisplay,PrettyPrint=true),'char');fclose(fid);
a=panel(4);plot(a,1:45,profileDisplay.unilateral_profile_relative_residual,'-o','Color',blue,'MarkerSize',3);hold(a,'on');plot(a,1:45,profileDisplay.noseparation_profile_relative_residual,'-s','Color',orange,'MarkerSize',3);xlabel(a,'Canonical x-y site index');ylabel(a,'Incremental thickness-profile L_2 residual');title(a,'(d) Measured departure from a linear profile');grid(a,'on');legend(a,{'Separation permitted','Normal separation prevented'},'Location','northoutside','FontSize',8);
emit(f,O,'thickness_resolved_mechanics');
maxdiff=0;count=0;keys=fieldnames(C);
for i=1:numel(keys)
 if contains(keys{i},'_state'),continue;end
 for model={'unilateral','nosep'},V=C.(keys{i}).(model{1});for j=1:size(V.S,2),rf=rainflow(V.S(:,j));d=sum(rf(:,1).*(rf(:,2)/100).^5);maxdiff=max(maxdiff,abs(d-V.D(j)));count=count+1;end,end
end
r=struct('histories',count,'maximum_absolute_D5_difference',maxdiff,'passed',maxdiff<1e-12);fid=fopen(fullfile(O,'rainflow_comparison.json'),'w');fwrite(fid,jsonencode(r,PrettyPrint=true));fclose(fid);disp(r)
end
function f=fignew
f=figure('Visible','off','Units','centimeters','Position',[2,2,18.3,16.8],'PaperUnits','centimeters','PaperSize',[18.3,16.8],'PaperPosition',[0,0,18.3,16.8],'Renderer','painters');
end
function a=panel(n)
positions=[.10,.58,.35,.32;.60,.58,.35,.32;.10,.10,.35,.32;.60,.10,.35,.32];a=axes('Position',positions(n,:));box(a,'on');
end
function emit(f,O,name)
publication_figure(f,'style');savefig(f,fullfile(O,[name,'.fig']));publication_figure(f,'pdf',fullfile(O,[name,'.pdf']));print(f,fullfile(O,[name,'.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(O,[name,'.png']),'Resolution',160);close(f);
end




