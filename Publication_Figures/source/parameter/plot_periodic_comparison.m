function plot_periodic_comparison(sourceRoot,outputRoot)
if nargin<1,sourceRoot=fullfile(fileparts(mfilename('fullpath')),'figures');end
if nargin<2,outputRoot=sourceRoot;end
addpath(fullfile(fileparts(mfilename('fullpath')),'code'));
data=jsondecode(fileread(fullfile(sourceRoot,'periodic_comparison_data.json')));
original=jsondecode(fileread(fullfile(sourceRoot,'phase_maps_data.json')));
seq=interp1([0,.25,.5,.75,1],[.97,.97,.91;.65,.79,.70;.3,.56,.48;.12,.35,.45;.05,.14,.28],linspace(0,1,64));
div=interp1([0,.5,1],[.0,.35,.6;.97,.97,.94;.8,.3,.0],linspace(0,1,65));
cat=[.92,.92,.89;.9,.62,.0;.0,.45,.7];
f=figure('Color','w','Units','centimeters','Position',[2,2,18.3,21],'Renderer','painters');
for oi=1:2
 r=data.maps(oi);j=5;
 change=double(r.controller_sets_disjoint(:,:,2));change(r.periodic_bolt(:,:,2)~=r.finite_bolt(:,:,2))=2;
 values={r.periodic_to_finite_ratio(:,:,2),change,r.periodic_closed_selected_regret(:,:,2)-r.finite_closed_selected_regret(:,:,2)};
 labels={'D ratio','location','regret change'};
 for row=1:3
  x=.074+(oi-1)*.5;y=.715-(row-1)*.29;h=.215;ax=axes(f,'Position',[x,y,.34,h]);hold(ax,'on');
  if row==1,cmap=seq;limits=[1,1.9];ticks=[1,1.3,1.6,1.9];ttl='Periodic / finite demand';elseif row==2,cmap=cat;limits=[-.5,2.5];ticks=[0,1,2];ttl='Change in critical identity';else,cmap=div;limits=[-1,1];ticks=[-1,-.5,0,.5,1];ttl='Change in selection loss';end
  patchmap(ax,r.phase_degrees,r.amplitude,values{row},cmap,limits);plot(ax,r.phase_degrees,original.maps(oi).first_release,'k-','LineWidth',.8);
  xlim(ax,[0,360]);ylim(ax,[.01,1.2]);xticks(ax,0:90:360);yticks(ax,[.2,.4,.6,.8,1,1.2]);xlabel(ax,'Phase, φ (degrees)');ylabel(ax,'Load amplitude, a');title(ax,sprintf('(%c) %s: %s','a'+(row-1)*2+oi-1,r.operator_id,ttl),'FontWeight','normal');style(ax);
  cb=axes(f,'Position',[x+.357,y,.014,h]);hold(cb,'on');n=size(cmap,1);for c=1:n,lo=limits(1)+(c-1)/n*diff(limits)-.001*diff(limits);hi=limits(1)+c/n*diff(limits)+.001*diff(limits);patch(cb,[0,1,1,0],[lo,lo,hi,hi],cmap(c,:),'EdgeColor','none');end
  set(cb,'XTick',[],'YTick',ticks,'YAxisLocation','right');ylim(cb,limits);xlim(cb,[0,1]);style(cb);set(cb,'FontSize',8);title(cb,labels{row},'FontWeight','normal','FontSize',8);
 end
end
annotation(f,'textbox',[.06,.01,.89,.05],'String',{'m = 5. Periodic = extremum-start counting of the same closed stress cycle','Location: 0 = common controller. 1 = different point, same bolt. 2 = different bolt'},'EdgeColor','none','FontName','Times New Roman','FontSize',9,'HorizontalAlignment','center');
set(f,'PaperUnits','centimeters','PaperPosition',[0,0,18.3,21],'PaperSize',[18.3,21]);name=fullfile(outputRoot,'finite_periodic_comparison');setappdata(f,'PublicationFigureID','8');publication_figure(f,'style');savefig(f,[name,'.fig']);publication_figure(f,'pdf',[name,'.pdf']);print(f,[name,'.emf'],'-dmeta','-painters');print(f,[name,'.png'],'-dpng','-r160');close(f);
end
function patchmap(ax,x,y,V,cmap,limits)
x=x(:);y=y(:);xe=[x(1);(x(1:end-1)+x(2:end))/2;x(end)];ye=[y(1);(y(1:end-1)+y(2:end))/2;y(end)];idx=max(1,min(size(cmap,1),1+floor((V-limits(1))/diff(limits)*size(cmap,1))));
paint_vector_cells(ax,xe,ye,idx,cmap,false);
end
function style(ax)
set(ax,'FontName','Times New Roman','FontSize',9,'TickDir','out','Box','on','LineWidth',.6,'Layer','top');
end
