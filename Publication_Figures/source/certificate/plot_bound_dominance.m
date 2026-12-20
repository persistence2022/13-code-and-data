function plot_bound_dominance(sourceRoot,outputRoot)
if nargin<1,sourceRoot=fullfile(fileparts(mfilename('fullpath')),'figures');end
if nargin<2,outputRoot=sourceRoot;end
addpath(fullfile(fileparts(mfilename('fullpath')),'code'));
data=jsondecode(fileread(fullfile(sourceRoot,'dominance_data.json')));ex=data.local_example;
cmap=interp1([0,.25,.5,.75,1],[.05,.14,.28;.12,.35,.45;.3,.56,.48;.65,.72,.38;.99,.9,.52],linspace(0,1,64));
f=figure('Color','w','Units','centimeters','Position',[2,2,18.3,14.8],'Renderer','painters');
for k=1:2
 r=data.maps(k);x=.085+(k-1)*.5;ax=axes(f,'Position',[x,.61,.32,.30]);hold(ax,'on');z=r.z(:);v=r.v(:);V=log10(r.root_over_integral_width);ze=[z(1);(z(1:end-1)+z(2:end))/2;z(end)];ve=[v(1);sqrt(v(1:end-1).*v(2:end));v(end)];idx=max(1,min(64,1+floor((V+1.3)/1.3*64)));
 paint_vector_cells(ax,ze,ve,idx,cmap,true);
 set(ax,'YScale','log');xlim(ax,[z(1),1]);ylim(ax,[1e-4,1]);xlabel(ax,'Normalized root demand, z');ylabel(ax,'Relative stress radius, v');title(ax,sprintf('(%c) Root / integral width, m = %d','a'+k-1,r.m),'FontWeight','normal');style(ax);
 cb=axes(f,'Position',[x+.336,.61,.015,.30]);hold(cb,'on');for j=1:64,lo=-1.3+(j-1)*1.3/64-.0013;hi=-1.3+j*1.3/64+.0013;patch(cb,[0,1,1,0],[lo,lo,hi,hi],cmap(j,:),'EdgeColor','none');end;set(cb,'XTick',[],'YTick',[-1.2,-.8,-.4,0],'YAxisLocation','right');ylim(cb,[-1.3,0]);style(cb);title(cb,'log_{10} ratio','FontSize',8,'FontWeight','normal');
end
ax=axes(f,'Position',[.12,.16,.32,.29]);hold(ax,'on');colors=[.55,.55,.55;.0,.45,.7;.8,.25,.1];lo=[ex.integral_lower,ex.root_lower,ex.hybrid_lower]/ex.Dref;hi=[ex.integral_upper,ex.root_upper,ex.hybrid_upper]/ex.Dref;
for j=1:3,plot(ax,[lo(j),hi(j)],[4-j,4-j],'-','Color',colors(j,:),'LineWidth',3);plot(ax,[lo(j),hi(j)],[4-j,4-j],'|','Color',colors(j,:),'MarkerSize',8);end
xline(ax,1,'k:');yticks(ax,1:3);yticklabels(ax,{'Hybrid','Root','Integral'});ylim(ax,[.5,3.5]);xlabel(ax,'Demand interval / reference demand');title(ax,'(c) Certified demand intervals','FontWeight','normal');style(ax);
ax=axes(f,'Position',[.6,.16,.32,.29]);hold(ax,'on');ee=ex.stress_radius_MPa+1e-8;plot(ax,1:numel(ee),ee,'-','Color',[.0,.45,.7],'LineWidth',1.1);pairs=ex.strict_pairs;ids=unique(pairs(:,1:2));plot(ax,ids,ee(ids),'o','Color',[.8,.25,.1],'MarkerFaceColor','w','MarkerSize',5);xlabel(ax,'Stored time index');ylabel(ax,'Stress-error radius (MPa)');title(ax,'(d) Locally paired endpoints','FontWeight','normal');xlim(ax,[1,33]);legend(ax,{'All times','Cycle endpoints'},'Box','off','Location','northwest');style(ax);
annotation(f,'textbox',[.12,.02,.8,.055],'String',sprintf('%s, %d queries, material %d, m = 5. Local information further contracts the root interval',ex.path_id,ex.queries,ex.material_point),'Interpreter','none','EdgeColor','none','FontName','Times New Roman','FontSize',9,'HorizontalAlignment','center');
set(f,'PaperUnits','centimeters','PaperPosition',[0,0,18.3,14.8],'PaperSize',[18.3,14.8]);name=fullfile(outputRoot,'global_bound_dominance');publication_figure(f,'style');savefig(f,[name,'.fig']);publication_figure(f,'pdf',[name,'.pdf']);print(f,[name,'.emf'],'-dmeta','-painters');print(f,[name,'.png'],'-dpng','-r160');close(f);
end
function style(ax)
set(ax,'FontName','Times New Roman','FontSize',9,'TickDir','out','Box','on','LineWidth',.6,'Layer','top');
end
