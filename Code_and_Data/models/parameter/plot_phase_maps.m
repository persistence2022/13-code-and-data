function plot_phase_maps(sourceRoot,outputRoot)
if nargin<1,sourceRoot=fullfile(fileparts(mfilename('fullpath')),'figures');end
if nargin<2,outputRoot=sourceRoot;end
addpath(fullfile(fileparts(mfilename('fullpath')),'code'));
data=jsondecode(fileread(fullfile(sourceRoot,'phase_maps_data.json')));
table=readmatrix(fullfile(fileparts(mfilename('fullpath')),'batlow_RGB.txt'));seq=table(round(linspace(1,size(table,1),64)),:);
shared=zeros(6,2);
for kk=[1,3,4,5,6]
 allv=[];for oo=1:numel(data.maps),rr=data.maps(oo);vv={rr.released_fraction,rr.bolt5,log10(rr.D5max),log10(rr.D5max./rr.closed_D5max),rr.closed_selected_regret5,rr.m3_selected_m5_regret};allv=[allv;vv{kk}(:)];end
 shared(kk,:)=[min(allv),max(allv)];if ismember(kk,[1,5,6]),shared(kk,1)=0;end
end
boltc=[.0,.45,.70;.9,.62,.0;.0,.62,.45;.8,.4,.0;.8,.6,.7;.35,.7,.9;.55,.34,.65;.3,.3,.3];
for oi=1:numel(data.maps)
 r=data.maps(oi);fig=figure('Color','w','Units','centimeters','Position',[2,2,18.3,21.0],'Renderer','painters');
 names={'(a) Released contact fraction','(b) Critical bolt, m = 5','(c) Absolute cyclic demand, m = 5','(d) Unilateral / closed demand','(e) Closed-selected material loss','(f) m = 3 selection under m = 5'};
 values={r.released_fraction,r.bolt5,log10(r.D5max),log10(r.D5max./r.closed_D5max),r.closed_selected_regret5,r.m3_selected_m5_regret};
 labels={'fraction','bolt','log_{10} D','log_{10} ratio','regret','regret'};
 for k=1:6
  row=ceil(k/2);col=mod(k-1,2)+1;x=.074+(col-1)*.5;y=.715-(row-1)*.29;h=.215;
  ax=axes(fig,'Position',[x,y,.34,h]);hold(ax,'on');v=values{k};
  if k==2,cmap=boltc;limits=[.5,8.5];ticks=1:8;else,cmap=seq;limits=shared(k,:);if limits(2)<=limits(1)+1e-12,limits(2)=limits(1)+1;end;ticks=linspace(limits(1),limits(2),4);end
  patchmap(ax,r.phase_degrees,r.amplitude,v,cmap,limits);
  plot(ax,r.phase_degrees,r.first_release,'k-','LineWidth',.8);
  xlim(ax,[0,360]);ylim(ax,[.01,1.2]);xticks(ax,0:90:360);yticks(ax,[.2,.4,.6,.8,1,1.2]);xlabel(ax,'Phase, φ (degrees)');ylabel(ax,'Load amplitude, a');title(ax,names{k},'FontWeight','normal');
  set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',.6,'Box','on','TickDir','out','Layer','top');
  cb=axes(fig,'Position',[x+.357,y,.014,h]);hold(cb,'on');n=size(cmap,1);for c=1:n,lo=limits(1)+(c-1)/n*diff(limits)-.001*diff(limits);hi=limits(1)+c/n*diff(limits)+.001*diff(limits);patch(cb,[0,1,1,0],[lo,lo,hi,hi],cmap(c,:),'EdgeColor','none');end
  set(cb,'XTick',[],'YTick',ticks,'YAxisLocation','right','FontName','Times New Roman','FontSize',8,'TickDir','out','Box','on','LineWidth',.5);ylim(cb,limits);xlim(cb,[0,1]);if k~=2,yticklabels(cb,arrayfun(@(z)sprintf('%.2g',z),ticks,'UniformOutput',false));end;title(cb,labels{k},'FontName','Times New Roman','FontWeight','normal','FontSize',8);
 end
 annotation(fig,'textbox',[.07,.015,.88,.035],'String',[r.operator_id,': solid line = first-release amplitude at sampled phases. Cells = computed grid values'], 'EdgeColor','none','FontName','Times New Roman','FontSize',9,'HorizontalAlignment','center');
 set(fig,'PaperUnits','centimeters','PaperPosition',[0,0,18.3,21.0],'PaperSize',[18.3,21.0]);name=fullfile(outputRoot,['phase_amplitude_',r.operator_id]);setappdata(fig,'PublicationFigureID',num2str(6+strcmp(r.operator_id,'O4')));publication_figure(fig,'style');savefig(fig,[name,'.fig']);publication_figure(fig,'pdf',[name,'.pdf']);print(fig,[name,'.emf'],'-dmeta','-painters');print(fig,[name,'.png'],'-dpng','-r160');close(fig);
end
end
function patchmap(ax,x,y,V,cmap,limits)
x=x(:);y=y(:);xe=[x(1);(x(1:end-1)+x(2:end))/2;x(end)];ye=[y(1);(y(1:end-1)+y(2:end))/2;y(end)];
idx=max(1,min(size(cmap,1),1+floor((V-limits(1))/diff(limits)*size(cmap,1))));
paint_vector_cells(ax,xe,ye,idx,cmap,false);
end
