function plot_decision_figures(here,outputRoot)
out=fullfile(outputRoot,'figures');if ~isfolder(out),mkdir(out);end
T=readtable(fullfile(here,'path_metrics.csv'),'TextType','string');
training=readtable(fullfile(here,'training_metrics.csv'),'TextType','string');
names={'uniform','residual','goal'};label={'Uniform','Residual','Goal-aware'};
colors=[.45,.45,.45;.12,.38,.66;.78,.26,.12];Q=zeros(72,3);A=cell(1,3);
for p=1:3,A{p}=sortrows(T(T.policy==names{p},:),'path_id');Q(:,p)=A{p}.queries;end
assert(isequal(A{1}.path_id,A{2}.path_id)&&isequal(A{2}.path_id,A{3}.path_id));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1);
f=canvas(13.0);tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;hold on;plot([0,32],[0,32],'k:');scatter(Q(:,2),Q(:,3),23,colors(3,:),'filled');
xlim([0,33]);ylim([0,33]);axis square;xlabel('Residual stopping queries');ylabel('Goal-aware stopping queries');title('(a) Paired query counts');grid on;
nexttile;means=zeros(6,3);for op=1:6,ix=A{3}.operator_id==sprintf('N%d',op);means(op,:)=mean(Q(ix,:),1);end
b=bar(means,'grouped');for p=1:3,b(p).FaceColor=colors(p,:);end
xticks(1:6);xticklabels(compose('N%d',1:6));ylim([0,35]);ylabel('Mean stopping queries');title('(b) Separately calibrated operators');legend(label,'Location','southoutside','Orientation','horizontal','Box','off');
nexttile([1,2]);hold on;for p=1:3,y=arrayfun(@(b)mean(Q(:,p)<=b),0:32);stairs(0:32,y,'LineWidth',1.4,'Color',colors(p,:));end
xlim([0,32]);ylim([0,1.02]);xlabel('Available unique exact queries');ylabel('Fraction jointly certified');title('(c) Demand and location stopping');grid on;legend(label,'Location','northwest','Box','off');
savefigs(f,out,'certified_query_efficiency');
f=canvas(12.5);tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;hold on;for p=1:3,plot(1:72,A{p}.m5_width,'o','MarkerSize',3,'Color',colors(p,:));end
yline(.1,'k:');xlim([0,73]);ylim([0,.106]);xlabel('Path index (operator order)');ylabel('Certified relative demand width');title('(a) Every accepted path');
nexttile;hold on;for p=1:3,plot(1:72,A{p}.m5_regret_upper,'o','MarkerSize',3,'Color',colors(p,:));end
yline(.05,'k:');xlim([0,73]);ylim([0,.054]);xlabel('Path index (operator order)');ylabel('Certified loss bound');title('(b) Certified material loss');
nexttile;hold on;for p=1:3,[v,~]=sort(A{p}.m5_absolute_log_error);plot((1:72)/72,v,'LineWidth',1.3,'Color',colors(p,:));end
xlabel('Empirical cumulative fraction');ylabel('|log predicted/reference demand|');title('(c) Realized demand accuracy');grid on;
nexttile;hold on;for p=1:3,plot(1:72,A{p}.m5_actual_regret,'o','MarkerSize',3,'Color',colors(p,:));end
xlim([0,73]);ylim([-.002,.052]);yline(.05,'k:');xlabel('Path index (operator order)');ylabel('Realized material loss');title('(d) Reference location comparison');legend(label,'Location','northeast','Box','off');
savefigs(f,out,'certified_decision_quality');
plot_complete_ring_cost(here,out,fileparts(mfilename('fullpath')));
cost=jsondecode(fileread(fullfile(out,'F_COMPUTATIONAL_COST_data.json')));
counts=cost.exact_equilibrium_counts;res=cost.residual_state_counts(2:4);
tim=cost.online_components_seconds(2:4,:);repeatTotal=cost.online_repeat_totals_seconds(:,2:4);
f=canvas(13.5);tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;cells=unique(A{3}.design_cell,'stable');improve=zeros(4,1);
for c=1:4,ix=A{3}.design_cell==cells(c);improve(c)=100*(1-mean(Q(ix,3))/mean(Q(ix,2)));end
bar(improve,'FaceColor',colors(3,:));xticklabels({'Low P','Low NP','High P','High NP'});ylabel('Mean query reduction (%)');title('(a) Prescribed path classes');grid on;
nexttile;scatter(A{3}.distinct_contact_masks,Q(:,2)-Q(:,3),24,'filled','MarkerFaceColor',colors(3,:));yline(0,'k:');xlabel('Distinct contact masks in reference');ylabel('Residual minus goal-aware queries');title('(b) Contact-state heterogeneity');grid on;
ids={'N1_P10','N6_P10'};
for t=1:2
 nexttile;hold on;s=jsondecode(fileread(fullfile(here,'histories',[ids{t} '.json'])));
 for p=1:3
  h=s.policies(p).history;J=arrayfun(@(x)max(x.width(2)/.1,x.regret(2)/.05),h);plot([h.budget],J,'-o','MarkerSize',2,'LineWidth',1.1,'Color',colors(p,:));
 end
 yline(1,'k:');ylim([0,20.5]);xlim([0,32]);xlabel('Exact query budget');ylabel('Joint certificate ratio J');title(sprintf('(%c) Specified path %s',char('c'+t-1),strrep(ids{t},'_','\_')));grid on;
end
legend(label,'Location','southoutside','Orientation','horizontal','Box','off');savefigs(f,out,'contact_and_certificate_progress');
data=struct('path_id',{cellstr(A{3}.path_id)},'operator_id',{cellstr(A{3}.operator_id)},'cell',{cellstr(A{3}.design_cell)},'query_counts_uniform_residual_goal',Q,...
    'operator_mean_queries',means,'contact_masks',A{3}.distinct_contact_masks,'stratum_mean_reduction_percent',improve,'exact_solve_counts',counts,'residual_states',res,'online_seconds_components',tim,...
    'paired_online_seconds',repeatTotal,'calibration_states',sum(training.training_solves),'scope','All 72 prescribed paths.');
writejson(fullfile(out,'decision_plot_data.json'),data);
end
function f=canvas(height),f=figure('Color','w','Units','centimeters','Position',[2,2,18.3,height],'Visible','off');end
function savefigs(f,out,name)
set(f,'Renderer','painters');pos=get(f,'Position');set(f,'PaperUnits','centimeters','PaperSize',pos(3:4),'PaperPosition',[0,0,pos(3:4)]);publication_figure(f,'style');savefig(f,fullfile(out,[name '.fig']));publication_figure(f,'pdf',fullfile(out,[name '.pdf']));
print(f,fullfile(out,[name '.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(out,[name '.png']),'Resolution',180);close(f);
end
function writejson(p,v),f=fopen(p,'w','n','UTF-8');c=onCleanup(@()fclose(f));fwrite(f,jsonencode(v,'PrettyPrint',true),'char');end
