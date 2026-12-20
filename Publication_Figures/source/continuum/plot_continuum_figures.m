function plot_continuum_figures(root,outputRoot)
figdir=fullfile(outputRoot,'figures');if ~isfolder(figdir),mkdir(figdir);end
names={'formal_h4_n65','formal_h2_n65','formal_h2_n129','formal_h4d3_n65','formal_h1_n65'};data=cell(5,1);checks=0;maxdiff=0;
for k=1:5
    T=readtable(fullfile(root,'runs',names{k},'fixed_material_stress.csv'),'VariableNamingRule','preserve');T=T(T.path_index>=0,:);
    d=struct;d.name=names{k};d.t=unique(T.path_index);d.t=d.t/max(d.t);d.states=readtable(fullfile(root,'results',[names{k} '_state_metrics.csv']));d.states=d.states(d.states.path_index>=0,:);
    for z=[4 8]
        A=sortrows(T(T.z==z,:),{'path_index','material_id'});S=reshape(A.S11,45,[])';C=A(A.path_index==0,:);D=zeros(45,1);
        for j=1:45,c=rainflow(S(:,j));D(j)=sum(c(:,1).*(c(:,2)/100).^5);end
        if z==4,key='midplane';else,key='surface';end
        py=readtable(fullfile(root,'results',[names{k} '_' key '_material_demand.csv']));delta=max(abs(D-py.D5));assert(delta<1e-12*max(1,max(abs(D))));maxdiff=max(maxdiff,delta);checks=checks+45;
        d.(key)=struct('S',S,'D',D,'xyz',[C.x C.y C.z],'id',C.material_id);d.(key).identity=readtable(fullfile(root,'results',[names{k} '_' key '_identity_history.csv']));
    end
    data{k}=d;
end
writejson(fullfile(outputRoot,'numerical_consistency.json'),struct('status','PASS','histories_checked',checks,'maximum_absolute_demand_difference',maxdiff,'reference_MPa',100,'exponent',5,'tool','MATLAB rainflow with residual half cycles'));
d=data{5};blue=[0 .447 .698];orange=[.835 .369 0];green=[0 .55 .38];gray=[.35 .35 .35];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9.2,'defaultTextFontSize',9.2,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1);

f=newfig();tl=tiledlayout(f,2,2,'Padding','loose','TileSpacing','compact');
ax=nexttile(tl);hold(ax,'on');rectangle(ax,'Position',[-32 -16 64 32],'EdgeColor',gray,'LineWidth',1.2);
for x=[-16 16],rectangle(ax,'Position',[x-8 -8 16 16],'EdgeColor',blue,'LineStyle','--');rectangle(ax,'Position',[x-4 -4 8 8],'FaceColor','w','EdgeColor','k');plot(ax,x,0,'ko','MarkerSize',4,'MarkerFaceColor','k');end
plot(ax,d.surface.xyz(:,1),d.surface.xyz(:,2),'+','Color',orange,'MarkerSize',4);axis(ax,'equal');xlim(ax,[-36 36]);ylim(ax,[-22 22]);xlabel(ax,'x (mm)');ylabel(ax,'y (mm)');title(ax,'(a) Two-bolt idealized flange and fixed points','FontWeight','normal');box(ax,'on');
ax=nexttile(tl);hold(ax,'on');for z=[-8 0],for xx={[-32 -20],[-12 12],[20 32]},v=xx{1};patch(ax,[v(1) v(2) v(2) v(1)],[z z z+8 z+8],[.91 .94 .96],'EdgeColor','k');end;end
for x=[-16 16],patch(ax,x+[-4 4 4 -4],[-8 -8 8 8],'w','EdgeColor','none');plot(ax,[x x],[-9 9],'Color',blue,'LineWidth',2);plot(ax,x+[-8 8],[8 8],'k-','LineWidth',1.5);plot(ax,x+[-8 8],[-8 -8],'k-','LineWidth',1.5);end
plot(ax,[-32 32],[0 0],'-','Color',orange,'LineWidth',1.5);for x=-32:4:32,plot(ax,[x x-2],[-8 -10],'k-','LineWidth',.6);end
quiver(ax,[-26 0 26],[8 8 8],[0 0 0],[5 5 5],0,'Color',green,'LineWidth',1);text(ax,0,15,'Distributed F_z, M_x and M_y','HorizontalAlignment','center');text(ax,0,-14,'Seat 10 N  /  preload 4 kN  /  lock','HorizontalAlignment','center');axis(ax,'equal');xlim(ax,[-36 36]);ylim(ax,[-19 19]);xlabel(ax,'x (mm)');ylabel(ax,'z (mm)');title(ax,'(b) Preloaded section and separable interface','FontWeight','normal');box(ax,'on');
ax=nexttile(tl);plot(ax,d.t,[d.states.Fz_N/9000 d.states.Mx_Nmm/35000 d.states.My_Nmm/90000],'LineWidth',1.1);xlabel(ax,'Path coordinate t');ylabel(ax,'Normalized load component');title(ax,'(c) Prescribed nonproportional loading','FontWeight','normal');lg=legend(ax,{'F_z / 9 kN','M_x / 35 kN mm','M_y / 90 kN mm'},'Location','southoutside','Box','off','FontSize',8);setappdata(lg,'LoadPathAxes',ax);decorate(ax);
[~,ii]=min(d.states.contact_area_proxy_mm2);C=readtable(fullfile(root,'runs',d.name,'contact_field.csv'));C=C(C.path_index==ii-1,:);ax=nexttile(tl);hold(ax,'on');map=parula(6);edges=linspace(0,max(C.CPRESS)+eps,7);
for k=1:6,sel=C.CPRESS>=edges(k)&C.CPRESS<edges(k+1);plot(ax,C.x(sel),C.y(sel),'s','MarkerSize',2.6,'MarkerFaceColor',map(k,:),'MarkerEdgeColor','none');end
axis(ax,'equal');xlim(ax,[-35 35]);ylim(ax,[-19 19]);xlabel(ax,'x (mm)');ylabel(ax,'y (mm)');title(ax,sprintf('(d) Interface pressure at t = %.3f',d.t(ii)),'FontWeight','normal');colormap(ax,map);clim(ax,[0 max(C.CPRESS)]);addbar(ax,'C_{PRESS} (MPa)');box(ax,'on');saveplot(f,'fe_model_contact_field',data,outputRoot);

f=newfig();tl=tiledlayout(f,2,2,'Padding','loose','TileSpacing','compact');
ax=nexttile(tl);plot(ax,d.t,[d.states.Fz_N d.states.upper_contact_Fz_N d.states.bolt1_tension_N+d.states.bolt2_tension_N]/1000,'LineWidth',1.1);xlabel(ax,'Path coordinate t');ylabel(ax,'Force (kN)');title(ax,'(a) External load and interface force balance','FontWeight','normal');ylim(ax,[0 15]);legend(ax,{'Applied F_z','Contact normal force','Sum of bolt axial forces'},'Location','northwest','FontSize',8,'Box','off');decorate(ax);
ax=nexttile(tl);plot(ax,d.t,[d.states.bolt1_tension_N d.states.bolt2_tension_N]/1000,'LineWidth',1.1);hold(ax,'on');yline(ax,4,'k:','HandleVisibility','off');xlabel(ax,'Path coordinate t');ylabel(ax,'Bolt axial section force (kN)');title(ax,'(b) Load redistribution after locking','FontWeight','normal');ylim(ax,[3.5 8.2]);legend(ax,{'Bolt x = -16 mm','Bolt x = 16 mm'},'Location','northwest','FontSize',8,'Box','off');decorate(ax);
ax=nexttile(tl);yyaxis(ax,'left');plot(ax,d.t,d.states.contact_area_proxy_mm2,'Color',blue,'LineWidth',1.1);ylabel(ax,'Compressed nodal-area proxy (mm^2)');ax.YAxis(1).Color=blue;yyaxis(ax,'right');plot(ax,d.t,d.states.max_COPEN_mm,'Color',orange,'LineWidth',1.1);ylabel(ax,'Maximum contact gap (mm)');ax.YAxis(2).Color=orange;xlabel(ax,'Path coordinate t');title(ax,'(c) Opening and recovery along one path','FontWeight','normal');decorate(ax);
ax=nexttile(tl);plot(ax,d.t,[d.states.ALLSE d.states.ALLWK+d.states.ALLCCDW d.states.ALLCCE],'LineWidth',1.1);xlabel(ax,'Path coordinate t');ylabel(ax,'Energy (N mm)');title(ax,'(d) Mechanical and contact energy accounting','FontWeight','normal');ylim(ax,[0 145]);legend(ax,{'Elastic strain energy','Work + contact correction','Contact penalty energy'},'Location','northwest','FontSize',8,'Box','off');decorate(ax);saveplot(f,'fe_preload_contact_transfer',data,outputRoot);



d=canonicalobservations(data{5});
assert(isequal(d.surface.xyz(:,1:2),d.midplane.xyz(:,1:2)));
mapping=table((1:45)',d.surface.xyz(:,1),d.surface.xyz(:,2),d.midplane.id,d.surface.id,...
    'VariableNames',{'display_index','x_mm','y_mm','midplane_material_id','surface_material_id'});
writetable(mapping,fullfile(figdir,'fixed_material_coordinate_mapping.csv'));
writejson(fullfile(figdir,'fixed_material_coordinate_mapping.json'),struct('ordering','ascending x, then ascending y','index_base',1,'mapping',table2struct(mapping)));
fixedMaterialData=struct('ordering','ascending x, then ascending y','display_mapping',mapping,'observations',d);
f=newfig();tl=tiledlayout(f,2,2,'Padding','loose','TileSpacing','compact');[~,j]=max(d.surface.D);
ax=nexttile(tl);plot(ax,d.t,[d.surface.S(:,j) max(d.surface.S,[],2)],'LineWidth',1.2);xlabel(ax,'Path coordinate t');ylabel(ax,'S_{11} (MPa)');title(ax,'(a) Fixed exterior history and spatial envelope','FontWeight','normal');ylim(ax,[-50 12]);legend(ax,{sprintf('Fixed point (%.0f, %.0f, 8) mm',d.surface.xyz(j,1:2)),'Instantaneous maximum of 45 points'},'Location','southwest','FontSize',8,'Box','off');decorate(ax);
ax=nexttile(tl);semilogy(ax,1:45,d.surface.D,'-o','Color',orange,'MarkerSize',2.5,'LineWidth',1);hold(ax,'on');semilogy(ax,1:45,d.midplane.D,'-s','Color',blue,'MarkerSize',2.5,'LineWidth',1);xlabel(ax,'Canonical x-y site index');ylabel(ax,'D_5 with reference stress 100 MPa');title(ax,'(b) Exterior and mid-plane observations','FontWeight','normal');positive=[d.surface.D(:);d.midplane.D(:)];positive=positive(positive>0);low=10^floor(log10(min(positive)));high=10^ceil(log10(max(positive)));ylim(ax,[low high]);yticks(ax,10.^(2*ceil(log10(low)/2):2:log10(high)));lg=legend(ax,{'Exterior z = 8 mm','Mid-plane z = 4 mm'},'Location','none','FontSize',8,'Box','off');setappdata(lg,'GapAxes',ax);decorate(ax);
ax=nexttile(tl);hold(ax,'on');for k=1:45,v=d.surface.D(k)/max(d.surface.D);ix=max(1,min(6,1+floor(v*6)));plot(ax,d.surface.xyz(k,1),d.surface.xyz(k,2),'o','MarkerSize',5,'MarkerFaceColor',map(ix,:),'MarkerEdgeColor','none');end
plot(ax,d.surface.xyz(j,1),d.surface.xyz(j,2),'kp','MarkerSize',12);axis(ax,'equal');xlim(ax,[-33 33]);ylim(ax,[-17 17]);xlabel(ax,'x (mm)');ylabel(ax,'y (mm)');title(ax,'(c) Persistent exterior demand','FontWeight','normal');colormap(ax,map);clim(ax,[0 1000*max(d.surface.D)]);addbar(ax,'D_5 (10^{-3})');box(ax,'on');
ax=nexttile(tl);stairs(ax,d.t(2:end),d.surface.identity.prefix_critical_display_index(2:end),'LineWidth',1.1,'Color',orange);hold(ax,'on');stairs(ax,d.t(2:end),d.midplane.identity.prefix_critical_display_index(2:end),'LineWidth',1.1,'Color',blue);xlabel(ax,'Path prefix t');ylabel(ax,'Canonical x-y critical-site index');title(ax,'(d) Accumulating fixed-point demand maxima','FontWeight','normal');text(ax,.97,d.surface.identity.prefix_critical_display_index(end)-1.5,'Exterior','HorizontalAlignment','right','Color',orange,'FontSize',8);text(ax,.97,d.midplane.identity.prefix_critical_display_index(end)+1.5,'Mid-plane','HorizontalAlignment','right','Color',blue,'FontSize',8);decorate(ax);saveplot(f,'fe_fixed_material_demand',fixedMaterialData,outputRoot);
d=data{5};

f=newfig();tl=tiledlayout(f,2,2,'Padding','loose','TileSpacing','compact');order=[1 2 4 5];hs=[4 2 4/3 1];
ax=nexttile(tl);hold(ax,'on');for z={'midplane','surface'},v=cellfun(@(x)max(x.(z{1}).D),data(order));plot(ax,hs,v/v(end),'-o','LineWidth',1.1);end
yline(ax,1,'k:','HandleVisibility','off');xlabel(ax,'Element edge h (mm)');ylabel(ax,'D_{5,max} / finest-mesh value');title(ax,'(a) Mesh trend under the same 65 endpoints','FontWeight','normal');legend(ax,{'Mid-plane','Exterior'},'Location','best','FontSize',8,'Box','off');decorate(ax);set(ax,'XDir','reverse');xlim(ax,[.85 4.15]);
ax=nexttile(tl);hold(ax,'on');for z={'midplane','surface'},v=cellfun(@(x)max(range(x.(z{1}).S,1)),data(order));plot(ax,hs,v/v(end),'-o','LineWidth',1.1);end
yline(ax,1,'k:','HandleVisibility','off');xlabel(ax,'Element edge h (mm)');ylabel(ax,'Largest stress range / finest value');title(ax,'(b) Stress-range change before the fifth power','FontWeight','normal');legend(ax,{'Mid-plane','Exterior'},'Location','best','FontSize',8,'Box','off');decorate(ax);set(ax,'XDir','reverse');xlim(ax,[.85 4.15]);
ax=nexttile(tl);hold(ax,'on');for z={'midplane','surface'},v=[max(data{2}.(z{1}).D) max(data{3}.(z{1}).D)];plot(ax,[65 129],v/v(2),'-o','LineWidth',1.1);end
yline(ax,1,'k:','HandleVisibility','off');xlabel(ax,'Number of load endpoints');ylabel(ax,'D_{5,max} / 129-endpoint value');title(ax,'(c) Temporal sampling at h = 2 mm','FontWeight','normal');legend(ax,{'Mid-plane','Exterior'},'Location','southeast','FontSize',8,'Box','off');decorate(ax);xticks(ax,[65 129]);xlim(ax,[60 134]);ylim(ax,[.991 1.001]);
ax=nexttile(tl);hold(ax,'on');q1=1000*data{4}.surface.D;q2=1000*data{5}.surface.D;plot(ax,q2,q1,'o','MarkerSize',4,'Color',orange);q=max([q1;q2]);plot(ax,[0 q],[0 q],'k:');xlabel(ax,'D_5 (10^{-3}), h = 1 mm');ylabel(ax,'D_5 (10^{-3}), h = 4/3 mm');title(ax,'(d) All 45 matched exterior material sites','FontWeight','normal');xlim(ax,[-.1 q*1.1]);ylim(ax,[-.1 q*1.1]);decorate(ax);saveplot(f,'fe_discretization_evidence',data,outputRoot);
end
function f=newfig()
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.3 16.5],'PaperUnits','centimeters','PaperPosition',[0 0 18.3 16.5],'PaperSize',[18.3 16.5],'Renderer','painters');
end
function d=canonicalobservations(d)
for key={'surface','midplane'}
    z=key{1};v=d.(z);original=v;[~,order]=sortrows(v.xyz(:,1:2),[1 2]);
    v.S=v.S(:,order);v.D=v.D(order);v.xyz=v.xyz(order,:);v.id=v.id(order);
    v.display_index=(1:numel(order))';
    [found,prefix]=ismember(v.identity.prefix_critical_material,v.id);assert(all(found));
    v.identity.prefix_critical_display_index=prefix;
    [found,instant]=ismember(v.identity.instantaneous_max_material,v.id);assert(all(found));
    v.identity.instantaneous_max_display_index=instant;
    [found,inverse]=ismember(original.id,v.id);assert(all(found));
    assert(isequal(v.S(:,inverse),original.S)&&isequal(v.D(inverse),original.D)&&isequal(v.xyz(inverse,:),original.xyz));
    assert(isequal(v.id(v.identity.prefix_critical_display_index),original.identity.prefix_critical_material));
    d.(z)=v;
end
end
function decorate(ax),grid(ax,'on');ax.GridAlpha=.12;ax.XMinorGrid='off';ax.YMinorGrid='off';box(ax,'on');end
function saveplot(fig,name,data,root)
vectorbars(fig);positiongaplegends(fig);set(findall(fig,'-property','FontName'),'FontName','Times New Roman');drawnow;out=fullfile(root,'figures');publication_figure(fig,'style');savefig(fig,fullfile(out,[name '.fig']));publication_figure(fig,'pdf',fullfile(out,[name '.pdf']));print(fig,fullfile(out,[name '.emf']),'-dmeta','-painters');exportgraphics(fig,fullfile(out,[name '.png']),'Resolution',180);save(fullfile(out,[name '_data.mat']),'data');close(fig);
end
function writejson(path,value),fid=fopen(path,'w','n','UTF-8');clean=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(value,'PrettyPrint',true),'char');end
function addbar(ax,label)
cb=colorbar(ax);cb.Label.String=label;cb.FontSize=8;cb.Ticks=linspace(ax.CLim(1),ax.CLim(2),4);cb.TickLabels=compose('%.3g',cb.Ticks);setappdata(cb,'SourceAxes',ax);
end
function positiongaplegends(fig)
drawnow;ls=findall(fig,'Type','Legend');
for k=1:numel(ls)
 if isappdata(ls(k),'GapAxes'),ax=getappdata(ls(k),'GapAxes');ax.Units='normalized';p=ax.Position;ls(k).Units='normalized';ls(k).Position=[p(1)+.12*p(3) p(2)+.42*p(4) .84*p(3) .12*p(4)];end
 if isappdata(ls(k),'LoadPathAxes'),ax=getappdata(ls(k),'LoadPathAxes');ax.Units='normalized';p=ax.Position;ls(k).Units='normalized';ls(k).Position=[p(1) p(2)-.14 p(3) .085];end
end
end
function vectorbars(fig)
drawnow;bars=findall(fig,'Type','ColorBar');if isempty(bars),return;end
plots=findall(fig,'Type','Axes');positions=zeros(numel(plots),4);
for k=1:numel(plots),plots(k).Units='normalized';positions(k,:)=plots(k).Position;end
legends=findall(fig,'Type','Legend');lp=zeros(numel(legends),4);
for k=1:numel(legends),legends(k).Units='normalized';lp(k,:)=legends(k).Position;end
bp=zeros(numel(bars),4);for k=1:numel(bars),bars(k).Units='normalized';bp(k,:)=bars(k).Position;end
for k=1:numel(plots),plots(k).Parent=fig;plots(k).Units='normalized';plots(k).Position=positions(k,:);end
for k=1:numel(legends),legends(k).Units='normalized';legends(k).Position=lp(k,:);end
for k=1:numel(bars)
 cb=bars(k);source=getappdata(cb,'SourceAxes');limits=source.CLim;map=colormap(source);ticks=cb.Ticks;labels=cb.TickLabels;label=cb.Label.String;cb.Visible='off';cb.Label.Visible='off';
 ax=axes(fig,'Units','normalized','Position',bp(k,:),'FontName','Times New Roman','FontSize',8,'YAxisLocation','right','XTick',[],'YTick',ticks,'YTickLabel',labels,'Box','on');hold(ax,'on');edges=linspace(limits(1),limits(2),size(map,1)+1);
 for j=1:size(map,1),patch(ax,[0 1 1 0],[edges(j) edges(j) edges(j+1) edges(j+1)],map(j,:),'EdgeColor','none');end
 xlim(ax,[0 1]);ylim(ax,limits);ax.Layer='top';ylabel(ax,label,'FontSize',8);
end
end

