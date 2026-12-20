function plot_certificate_sensitivity(sourceRoot,outputRoot)
here=fileparts(mfilename('fullpath'));if nargin<1,sourceRoot=fullfile(here,'figures');end
if nargin<2,outputRoot=fullfile(here,'figures');end
if ~isfolder(outputRoot),mkdir(outputRoot);end
data=jsondecode(fileread(fullfile(sourceRoot,'certificate_sensitivity_data.json')));
colors=[.45 .45 .45;.12 .38 .66;.78 .26 .12];labels={'Uniform','Residual','Goal-aware'};
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultTextFontSize',9);
f=figure('Color','w','Units','centimeters','Position',[2,2,18.3,12.8],'Visible','off');tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;hold on;for k=1:3,bar(k,data.m3_joint_counts(k),'FaceColor',colors(k,:));end;ylim([0,80]);xticks(1:3);xticklabels(labels);ylabel('Jointly certified paths out of 72');title('(a) Exponent three at exponent-five stopping');
for i=1:3,text(i,data.m3_joint_counts(i)+2,sprintf('%d',data.m3_joint_counts(i)),'HorizontalAlignment','center');end
nexttile;hold on;bar(1,data.goal_global_joint_count,'FaceColor',[.32 .48 .64]);bar(2,data.goal_hybrid_joint_count,'FaceColor',[.78 .26 .12]);ylim([0,80]);xticks(1:2);xticklabels({'Global root','Hybrid'});ylabel('Jointly certified paths out of 72');title('(b) Same goal-aware terminal states');
text(1,data.goal_global_joint_count+2,sprintf('%d',data.goal_global_joint_count),'HorizontalAlignment','center');text(2,data.goal_hybrid_joint_count+2,sprintf('%d',data.goal_hybrid_joint_count),'HorizontalAlignment','center');
nexttile([1,2]);hold on;
for p=1:3,scatter(data.m3_width(p,:)/.10,data.m3_regret_bound(p,:)/.05,23,colors(p,:),'o');end
xline(1,'k:');yline(1,'k:');xlabel('Exponent-three demand width / 0.10');ylabel('Exponent-three regret bound / 0.05');title('(c) Exponent-three acceptance coordinates');grid on;
xlim([0,max(1.08,max(data.m3_width,[],'all')/.1*1.08)]);ylim([0,max(1.08,max(data.m3_regret_bound,[],'all')/.05*1.08)]);
legend(labels,'Location','northwest','Box','off');
name='exponent_and_bound_component_comparison';set(f,'Renderer','painters','PaperUnits','centimeters','PaperSize',[18.3,12.8],'PaperPosition',[0,0,18.3,12.8]);
publication_figure(f,'style');savefig(f,fullfile(outputRoot,[name '.fig']));publication_figure(f,'pdf',fullfile(outputRoot,[name '.pdf']));print(f,fullfile(outputRoot,[name '.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(outputRoot,[name '.png']),'Resolution',180);close(f);
end
