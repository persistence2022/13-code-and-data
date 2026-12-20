function plot_mechanism_figures(root,outputRoot)
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'code'),fullfile(here,'dependencies'));if ~isfolder(fullfile(outputRoot,'figures')),mkdir(fullfile(outputRoot,'figures'));end;maxNumCompThreads(2);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.2);
colors=[0,.447,.698;.835,.369,0;.0,.62,.45;.80,.47,.65];styles={'-','--','-.',':'};
r=getcase(root,'O4_P10');a=unique([linspace(.01,1.2,601),r.contact.events',r.strict_identity_events{1}(:,1)',r.strict_identity_events{2}(:,1)']);[D3,D5,ids3,ids5]=curves(r,a);[linearD,linearId]=linear_reference(r,5);minContact=zeros(size(a));maxContact=minContact;
for k=1:numel(a),c=find(a(k)<=r.contact.events(2:end),1);if isempty(c),c=numel(r.contact.events)-1;end;counts=sum(bitget(repmat(uint16(r.contact.masks(:,c)),1,8),repmat(1:8,size(r.Q,1),1)),2);minContact(k)=min(counts);maxContact(k)=max(counts);end
f=newfigure;tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;stairs(a,minContact,'Color',colors(1,:));hold on;stairs(a,maxContact,'--','Color',colors(2,:));xline(r.first_release,':','Color',[.3,.3,.3]);xlabel('Load amplitude, a');ylabel('Compressed channels');ylim([0,8.5]);xlim([.01,1.2]);legend({'Minimum over time','Maximum over time'},'Location','southwest','Box','off');title('(a) Contact changes precede location changes');
nexttile;plot(a,D5(129,:)./(a.^5*linearD),'Color',colors(1,:));hold on;plot(a,D5(177,:)./(a.^5*linearD),'--','Color',colors(2,:));plot(a,max(D5,[],1)./(a.^5*linearD),':k','LineWidth',1.6);xline(r.first_release,':','Color',[.4,.4,.4]);xlabel('Load amplitude, a');ylabel('D_5 / D_{5,closed}^{max}');xlim([.75,1.2]);legend({'Point 129','Point 177','384-point envelope'},'Location','northwest','Box','off');title('(b) Competing material demand branches');
nexttile;plot(a,(D3(129,:)-D3(177,:))./max(D3,[],1),'Color',colors(1,:));hold on;plot(a,(D5(129,:)-D5(177,:))./max(D5,[],1),'--','Color',colors(2,:));yline(0,':k');xline(r.first_release,':','Color',[.5,.5,.5]);for mi=1:2,xline(r.strict_identity_events{mi}(1,1),styles{mi},'Color',colors(mi,:));end;xlim([.84,.89]);ylim([-.3,.3]);xlabel('Load amplitude, a');ylabel('(D_{129}-D_{177}) / D^{max}');legend({'m = 3','m = 5'},'Location','southwest','Box','off');title('(c) Exponent-dependent polynomial intersections');
nexttile;e3=r.envelopes{1};e5=r.envelopes{2};stairs([e3(:,1);e3(end,2)],[e3(:,3);e3(end,3)],'Color',colors(1,:));hold on;stairs([e5(:,1);e5(end,2)],[e5(:,3);e5(end,3)],'--','Color',colors(2,:));xline(r.first_release,':','Color',[.5,.5,.5]);xlim([.84,.89]);ylim([120,185]);yticks([129,177]);xlabel('Load amplitude, a');ylabel('Controlling material point');legend({'m = 3','m = 5'},'Location','northwest','Box','off');title('(d) Distinct release and migration boundaries');
savefigure(f,outputRoot,'event_resolved_material_competition');writejson(fullfile(outputRoot,'figures','event_resolved_material_competition_data.json'),struct('a',a,'D3_129',D3(129,:),'D3_177',D3(177,:),'D5_129',D5(129,:),'D5_177',D5(177,:),'D3max',max(D3,[],1),'D5max',max(D5,[],1),'id3',ids3,'id5',ids5,'min_compressed',minContact,'max_compressed',maxContact,'first_release',r.first_release,'migration3',r.strict_identity_events{1},'migration5',r.strict_identity_events{2},'closed_D5max_amplitude1',linearD,'exact_envelope3',r.envelopes{1},'exact_envelope5',r.envelopes{2}));
old=cell(16,1);nc=zeros(16,1);nr=nc;ac=nc;am3=nan(16,1);am5=am3;gain=nc;regret=nc;names=cell(16,1);ix=0;
for op=1:4
    for p=[1,4,7,10]
        ix=ix+1;old{ix}=getcase(root,sprintf('O%d_P%02d',op,p));z=old{ix};names{ix}=sprintf('O%d-P%02d',op,p);nc(ix)=numel(z.contact.events)-1;nr(ix)=z.rainflow_diagnostics.material_rainflow_cells/(384*nc(ix));ac(ix)=z.first_release;
        if ~isempty(z.strict_identity_events{1}),am3(ix)=z.strict_identity_events{1}(1,1);end;if ~isempty(z.strict_identity_events{2}),am5(ix)=z.strict_identity_events{2}(1,1);end
        [closed,id]=linear_reference(z,5);D=material_demand_at(z.materials,1,5,z.options.demand_scale);gain(ix)=max(D)/closed;regret(ix)=1-D(id)/max(D);
    end
end
f=newfigure;tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');nexttile;bar(1:16,nc,'FaceColor',colors(1,:));ylabel('Contact intervals');title('(a) Contact event complexity');xticks(1:16);xticklabels(names);xtickangle(90);xlim([.3,16.7]);
nexttile;bar(1:16,nr-1,'FaceColor',colors(3,:));ylabel('Extra rainflow cells / (384 contact cells)');title('(b) Material-specific rainflow refinements');xticks(1:16);xticklabels(names);xtickangle(90);xlim([.3,16.7]);
nexttile;hold on;hh=gobjects(4,1);for op=1:4,idx=(op-1)*4+(1:4);hh(op)=scatter(ac(idx),am3(idx),32,colors(op,:),'o');scatter(ac(idx),am5(idx),32,colors(op,:),'x');end;legend(hh,{'O1','O2','O3','O4'},'Location','southeast','Box','off','AutoUpdate','off');plot([0,1.2],[0,1.2],':k');xlabel('First-release amplitude');ylabel('First strict migration amplitude');xlim([0,1.2]);ylim([0,1.2]);title('(c) Migration is a separate event');text(.04,1.12,'Circle: m=3. Cross: m=5','FontSize',8);
nexttile;yyaxis left;bar(1:16,gain,'FaceColor',colors(2,:));ylabel('D_5^{max} / D_{5,closed}^{max} at a=1');set(gca,'YScale','log');ax=gca;ax.YAxis(1).Color=colors(2,:);yyaxis right;plot(1:16,regret,'ko-','MarkerSize',3);ylabel('Closed-point selection regret');ax=gca;ax.YAxis(2).Color=[0,0,0];ylim([0,1]);xticks(1:16);xticklabels(names);xtickangle(90);xlim([.3,16.7]);title('(d) Demand amplification and location loss');
savefigure(f,outputRoot,'event_hierarchy_across_histories');writejson(fullfile(outputRoot,'figures','event_hierarchy_across_histories_data.json'),struct('case_ids',{names},'contact_cells',nc,'additional_RF_fraction',nr-1,'first_release',ac,'first_migration3',am3,'first_migration5',am5,'amplification5_amplitude1',gain,'closed_point_regret5_amplitude1',regret));
phase=[0,60,120,180];release=zeros(4);migration=nan(4);amplification=zeros(4);loss=zeros(4);location=zeros(4);
for op=1:4
    for ph=1:4
        z=getcase(root,sprintf('O%d_PH%d',op,ph));release(op,ph)=z.first_release;if ~isempty(z.strict_identity_events{2}),migration(op,ph)=z.strict_identity_events{2}(1,1);end
        [closed,id]=linear_reference(z,5);D=material_demand_at(z.materials,1,5,z.options.demand_scale);[top,location(op,ph)]=max(D);amplification(op,ph)=top/closed;loss(op,ph)=1-D(id)/top;
    end
end
f=newfigure;tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');arrays={release,migration,amplification,loss};labels={'First-release amplitude','First strict migration amplitude, m=5','D_5^{max} / D_{5,closed}^{max} at a=1','Closed-point selection regret at a=1'};titles={'(a) Phase shifts contact admissibility','(b) Phase shifts material competition','(c) Cyclic demand amplification','(d) Location consequences of a fixed choice'};
for panel=1:4,nexttile;hold on;for op=1:4,plot(phase,arrays{panel}(op,:),[styles{op},'o'],'Color',colors(op,:),'MarkerSize',4);end;xlabel('Second bending harmonic phase (degrees)');ylabel(labels{panel});title(titles{panel});if panel==3,set(gca,'YScale','log');end;xticks(phase);xlim([-5,185]);if panel==1,phaseLegend=legend({'O1','O2','O3','O4'},'Orientation','horizontal','Box','off');phaseLegend.Layout.Tile='north';end;end
savefigure(f,outputRoot,'phase_control_mechanism');writejson(fullfile(outputRoot,'figures','phase_control_mechanism_data.json'),struct('phase_degrees',phase,'first_release',release,'first_migration5',migration,'amplification5_amplitude1',amplification,'closed_point_regret5_amplitude1',loss,'controlling_material_at_amplitude1',location));
lambda=[.8,1,1.2];pre={getcase(root,'O4_PH2_PRE80'),getcase(root,'O4_PH2'),getcase(root,'O4_PH2_PRE120')};amp=linspace(.01,1.2,401);raw=zeros(3,numel(amp));ids=raw;boundaries=nan(3,3);
for k=1:3,z=pre{k};[~,D,~,id]=curves(z,amp);raw(k,:)=max(D,[],1);ids(k,:)=id;boundaries(k,1)=z.first_release;for j=1:min(2,size(z.strict_identity_events{2},1)),boundaries(k,j+1)=z.strict_identity_events{2}(j,1);end;end
reduced=linspace(.0125,1,121);collapse=zeros(3,numel(reduced));collapseId=collapse;uError=0;dError=0;
for k=1:3
    z=pre{k};for j=1:numel(reduced),D=material_demand_at(z.materials,lambda(k)*reduced(j),5,z.options.demand_scale);base=material_demand_at(pre{2}.materials,reduced(j),5,z.options.demand_scale);collapse(k,j)=max(D)/lambda(k)^5;[~,collapseId(k,j)]=max(D);dError=max(dError,max(abs(D/lambda(k)^5-base))/max(1,max(base)));end
end
f=newfigure;tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');nexttile;hold on;for k=1:3,plot(amp,raw(k,:),styles{k},'Color',colors(k,:));end;xlabel('Load amplitude, a');ylabel('Maximum cyclic demand, D_5^{max}');title('(a) Preload shifts the response curves');legend({'Preload factor 0.8','Preload factor 1.0','Preload factor 1.2'},'Location','northwest','Box','off');
nexttile;hold on;for k=1:3,plot(amp/lambda(k),raw(k,:)/lambda(k)^5,styles{k},'Color',colors(k,:));end;xlim([0,1.5]);xlabel('Reduced amplitude, a / λ');ylabel('D_5^{max} / λ^5');title('(b) Homogeneous demand collapse');
nexttile;hold on;for k=1:3,e=pre{k}.envelopes{2};stairs([e(:,1);e(end,2)]/lambda(k),[e(:,3);e(end,3)],styles{k},'Color',colors(k,:));end;xlim([.8,1.5]);yticks([81,273,369]);xlabel('Reduced amplitude, a / λ');ylabel('Controlling material point');title('(c) Common reduced location boundaries');
nexttile;hold on;for j=1:3,plot(lambda,boundaries(:,j),[styles{j},'o'],'Color',colors(j,:));end;plot(lambda,pre{2}.first_release*lambda,':k');xlabel('Preload factor, λ');ylabel('Event amplitude');legend({'First release','First migration','Second migration'},'Location','southeast','Box','off');title('(d) Linear scaling of event amplitudes');
savefigure(f,outputRoot,'preload_homogeneity_mechanism');writejson(fullfile(outputRoot,'figures','preload_homogeneity_mechanism_data.json'),struct('preload_factor',lambda,'a',amp,'raw_D5max',raw,'material_id',ids,'boundaries',boundaries,'common_reduced_amplitude',reduced,'collapsed_D5max',collapse,'collapsed_material_id',collapseId,'maximum_all_material_homogeneity_error',dError,'exact_envelopes5',{{pre{1}.envelopes{2},pre{2}.envelopes{2},pre{3}.envelopes{2}}}));
end
function r=getcase(root,name),s=load(fullfile(root,'results',[name,'.mat']),'result');r=s.result;end
function [D3,D5,id3,id5]=curves(r,a)
D3=zeros(384,numel(a));D5=D3;id3=zeros(size(a));id5=id3;for k=1:numel(a),D3(:,k)=material_demand_at(r.materials,a(k),3,r.options.demand_scale);D5(:,k)=material_demand_at(r.materials,a(k),5,r.options.demand_scale);[~,id3(k)]=max(D3(:,k));[~,id5(k)]=max(D5(:,k));end
end
function [top,id]=linear_reference(r,m)
U=((r.model.K+diag(r.model.kc))\(r.model.B*r.Q'))';S=U*r.model.C';D=zeros(size(S,2),1);for j=1:size(S,2),rf=rainflow(S(:,j));D(j)=sum(rf(:,1).*(rf(:,2)/r.options.demand_scale).^m);end;[top,id]=max(D);
end
function f=newfigure,f=figure('Visible','off','Color','w','Units','centimeters','Position',[1,1,18.3,14.4]);end
function savefigure(f,outputRoot,name)
annotation(f,'rectangle',[0,0,1,1],'Color','w','LineWidth',.1);set(f,'PaperUnits','centimeters','PaperSize',[18.3,14.4],'PaperPosition',[0,0,18.3,14.4]);drawnow;publication_figure(f,'style');savefig(f,fullfile(outputRoot,'figures',[name,'.fig']));publication_figure(f,'pdf',fullfile(outputRoot,'figures',[name,'.pdf']));print(f,fullfile(outputRoot,'figures',[name,'.emf']),'-dmeta');exportgraphics(f,fullfile(outputRoot,'figures',[name,'.png']),'Resolution',180);close(f);
end
function writejson(path,data),fid=fopen(path,'w');fwrite(fid,jsonencode(data,PrettyPrint=true));fclose(fid);end
