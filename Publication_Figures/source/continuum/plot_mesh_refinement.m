function plot_mesh_refinement(root,output)
if ~isfolder(output),mkdir(output);end
P=jsondecode(fileread(fullfile(root,'results','mesh_refinement_plot_data.json')));
R=jsondecode(fileread(fullfile(root,'results','mesh_refinement_summary.json')));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9.2,'defaultTextFontSize',9.2,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1,'defaultLineLineWidth',1.2);
col=[0 .447 .698;.835 .369 0];
names={{'formal_h4_n65','formal_h2_n65','formal_h4d3_n65','formal_h1_n65'},{'nosep_h2_n65','nosep_h4d3_n65','nosep_h1_n65'}};
hs={[4 2 4/3 1],[2 4/3 1]};
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.3 16.8],'PaperUnits','centimeters','PaperPosition',[0 0 18.3 16.8],'PaperSize',[18.3 16.8],'Renderer','painters');
pos=[.11 .60 .34 .30;.60 .60 .34 .30;.11 .13 .34 .30;.60 .13 .34 .30];
panelAxes=gobjects(4,1);
for k=1:2
 ax=axes(f,'Position',pos(k,:));hold(ax,'on');
 panelAxes(k)=ax;
 if k==1,layer='exterior';lab='(a) Exterior demand';else,layer='midplane';lab='(b) Middle-layer demand';end
 allValues=[];
 for law=1:2
  v=zeros(size(hs{law}));
  for j=1:numel(v),v(j)=max(P.(names{law}{j}).(layer).D);end
  allValues=[allValues v];
  if law==1,lineStyle='-o';else,lineStyle='--s';end
  semilogy(ax,hs{law},v,lineStyle,'Color',col(law,:),'MarkerSize',4);
 end
 set(ax,'XDir','reverse','YScale','log');xlim(ax,[.85 4.15]);ylim(ax,[10^(floor(log10(min(allValues)))-1) 10^ceil(log10(max(allValues)))]);xlabel(ax,'Element edge h (mm)');ylabel(ax,'Maximum fixed-site D_5');title(ax,lab,'FontWeight','normal');box(ax,'on');grid(ax,'on');ax.GridAlpha=.13;
 if k==1,yticks(ax,10.^[-12 -9 -6 -3]);else,yticks(ax,10.^[-15 -13 -11 -9]);end
 if k==1,legendTop=legend(ax,{'Separation permitted','Separation prevented'},'Location','northoutside','FontSize',8,'Box','off');end
end
ax=axes(f,'Position',pos(3,:));hold(ax,'on');
panelAxes(3)=ax;
for law=1:2
 for iz=1:2
  if iz==1,layer='exterior';style='-o';else,layer='midplane';style='--s';end
  v=zeros(size(hs{law}));for j=1:numel(v),v(j)=max(range(P.(names{law}{j}).(layer).S,1));end
  semilogy(ax,hs{law},v,style,'Color',col(law,:),'MarkerSize',4);
 end
end
set(ax,'XDir','reverse','YScale','log');xlim(ax,[.85 4.15]);ylim(ax,[.07 100]);xlabel(ax,'Element edge h (mm)');ylabel(ax,'Largest fixed-site range (MPa)');title(ax,'(c) Stress scale before the fifth power','FontWeight','normal');box(ax,'on');grid(ax,'on');ax.GridAlpha=.13;
legendLeft=legend(ax,{'Permitted exterior','Permitted middle','Prevented exterior','Prevented middle'},'Location','northoutside','FontSize',7.6,'Box','off','NumColumns',2);
ax=axes(f,'Position',pos(4,:));hold(ax,'on');
panelAxes(4)=ax;
terms=zeros(4,2);row=0;
for law=1:2
 for iz=1:2
  if iz==1,z=8;else,z=4;end
  mask=arrayfun(@(v)strcmp(v.coarse,names{law}{end-1})&&strcmp(v.fine,names{law}{end})&&v.z_mm==z,R.comparisons);
  q=R.comparisons(mask);assert(numel(q)==1&&q.log_decomposition_absolute_error<1e-12);row=row+1;
  terms(row,:)=[q.range_log_contribution,q.spectrum_log_contribution];
 end
end
bars=bar(ax,terms);bars(1).FaceColor=[.2 .6 .3];bars(2).FaceColor=[.49 .18 .56];yline(ax,0,'k:','HandleVisibility','off');set(ax,'XTick',1:4,'XTickLabel',{'U ext.','U mid.','N ext.','N mid.'});ylabel(ax,'Contribution to ln(D_{5,f} / D_{5,c})');title(ax,'(d) Demand-change decomposition','FontWeight','normal');legendRight=legend(ax,{'5 ln({\it R}_{span,f} / {\it R}_{span,c})','ln({\it ζ}_{5,f} / {\it ζ}_{5,c})'},'Location','northoutside','FontSize',8,'Box','off');grid(ax,'on');box(ax,'on');ax.GridAlpha=.13;
ylim(ax,[-1 .2]);
for j=1:4
 exponent=floor(log10(abs(terms(j,2))));coefficient=terms(j,2)/10^exponent;
 label={sprintf('%+.4f',coefficient),sprintf('× 10^{%d}',exponent)};
 text(ax,j,.12,label,'Color',[.49 .18 .56],'HorizontalAlignment','center','FontSize',7.7);
end
drawnow;
for k=1:4,panelAxes(k).Units='normalized';panelAxes(k).Position=pos(k,:);end
legendTop.Units='normalized';legendTop.Position=[.17 .945 .25 .045];
legendLeft.Units='normalized';legendLeft.Position=[.10 .49 .36 .05];
legendRight.Units='normalized';legendRight.Position=[.65 .49 .28 .05];
publication_figure(f,'style');savefig(f,fullfile(output,'continuum_mesh_refinement.fig'));publication_figure(f,'pdf',fullfile(output,'continuum_mesh_refinement.pdf'));print(f,fullfile(output,'continuum_mesh_refinement.emf'),'-dmeta','-painters');exportgraphics(f,fullfile(output,'continuum_mesh_refinement.png'),'Resolution',180);close(f);
checks=0;err=0;relativeError=0;keys=fieldnames(P);
for i=1:numel(keys)
 for layer={'midplane','exterior'}
  V=P.(keys{i}).(layer{1});
  for j=1:size(V.S,2)
   rf=rainflow(V.S(:,j));d=sum(rf(:,1).*(rf(:,2)/100).^5);err=max(err,abs(d-V.D(j)));relativeError=max(relativeError,abs(d-V.D(j))/max(realmin,abs(V.D(j))));checks=checks+1;
  end
 end
end
receipt=struct('histories',checks,'maximum_absolute_D5_difference',err,'maximum_relative_D5_difference',relativeError,'passed',err<1e-12&&relativeError<1e-8,'MATLAB',version,'exponent',5,'reference_stress_MPa',100);assert(receipt.passed);
fid=fopen(fullfile(output,'rainflow_verification.json'),'w','n','UTF-8');fwrite(fid,jsonencode(receipt,PrettyPrint=true),'char');fclose(fid);disp(receipt);
save(fullfile(output,'continuum_mesh_refinement_data.mat'),'P','R');
end
