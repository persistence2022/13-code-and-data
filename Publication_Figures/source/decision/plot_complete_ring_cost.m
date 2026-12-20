function plot_complete_ring_cost(dataRoot,out,helperRoot)
addpath(helperRoot);if ~isfolder(out),mkdir(out);end
T=readtable(fullfile(dataRoot,'complete_cost_paths.csv'),'TextType','string');O=readtable(fullfile(dataRoot,'complete_cost_calibration.csv'),'TextType','string');
methods=["direct","uniform","residual","goal"];labels={'Direct','Uniform','Residual','Goal-aware'};
colors=[.42 .46 .48;.12 .40 .67;.84 .37 .11;.0 .48 .46];parts=zeros(4,6);totals=zeros(3,4);offline=zeros(3,2);counts=zeros(4,2);res=zeros(4,1);
for r=1:3
 a=O(O.repeat==r,:);offline(r,:)=[sum(a.calibration_seconds),sum(a.fitting_seconds)];
 for j=1:4
  a=T(T.repeat==r&T.method==methods(j),:);assert(height(a)==72);
  totals(r,j)=sum(a.online_seconds);
  parts(j,:)=parts(j,:)+[sum(a.solve_seconds),sum(a.residual_seconds),sum(a.rainflow_seconds),sum(a.certificate_seconds),sum(a.allocation_seconds),sum(a.online_seconds-a.solve_seconds-a.residual_seconds-a.rainflow_seconds-a.certificate_seconds-a.allocation_seconds)]/3;
  if r==1,counts(j,:)=[sum(a.unique_queries),162*(j>1)];res(j)=sum(a.residual_states);end
 end
end
assert(all(T.interval_violations==0)&&all(T.joint_accepted));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1);
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.3 15.2]);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
nexttile;bars=bar(counts,'stacked');bars(1).FaceColor=colors(2,:);bars(2).FaceColor=[.73 .77 .79];xticklabels(labels);xtickangle(15);ylabel('Equilibrium solves');title('(a) Load histories and calibration');legend({'History queries','Calibration'},'Location','northeast','Box','off','FontSize',8);ylim([0 2800]);grid on;box on;
nexttile;hold on;
fresh=totals;fresh(:,2:4)=fresh(:,2:4)+sum(offline,2);
for j=1:4
 plot(j+[-.08 0 .08],fresh(:,j),'o','Color',colors(j,:),'MarkerFaceColor','w','MarkerSize',4);
 plot([j-.18 j+.18],[mean(fresh(:,j)) mean(fresh(:,j))],'-','Color',colors(j,:),'LineWidth',1.7);
end
set(gca,'YScale','log');xticks(1:4);xticklabels(labels);xtickangle(15);xlim([.6 4.4]);ylim([.5 12]);yticks([.5 1 2 5 10]);yticklabels({'0.5','1','2','5','10'});ylabel('Complete 72-history time (s)');title('(b) Setup and complete online work');grid on;box on;
for j=1:4,text(j,mean(fresh(:,j))*1.12,sprintf('%.4f',mean(fresh(:,j))),'HorizontalAlignment','center','FontSize',8);end
nexttile;bars=bar(parts,'stacked');palette=[.24 .31 .36;.25 .58 .73;.0 .52 .44;.88 .58 .13;.57 .40 .65;.76 .79 .80];for k=1:6,bars(k).FaceColor=palette(k,:);end;xticklabels(labels);xtickangle(15);ylabel('Mean online time (s)');title('(c) Online cost components');grid on;box on;
lg=legend({'Nonlinear solves','Residuals','Rainflow','Certificates','Allocation','Other online'},'Location','southoutside','Box','off','FontSize',8,'NumColumns',2);
nexttile;hold on;ids=sort(unique(T.path));ratios=zeros(numel(ids),3);
for j=1:3
 for k=1:numel(ids)
  a=sortrows(T(T.path==ids(k)&T.method==methods(j+1),:),'repeat');b=sortrows(T(T.path==ids(k)&T.method=="direct",:),'repeat');ratios(k,j)=median(a.online_seconds./b.online_seconds);
 end
 values=sort(ratios(:,j));styles={'-','--',':'};stairs(values,(1:numel(ids))/numel(ids),styles{j},'Color',colors(j+1,:),'LineWidth',1.25);
end
set(gca,'XScale','log');xticks([2 5 10 20 40]);xticklabels({'2','5','10','20','40'});xlabel('Online time / direct time');ylabel('Fraction of 72 histories');title('(d) Pathwise paired cost ratios');legend(labels(2:4),'Location','southeast','Box','off','FontSize',8);ylim([0 1]);grid on;box on;
set(f,'Renderer','painters','PaperUnits','centimeters','PaperSize',[18.3 15.2],'PaperPosition',[0 0 18.3 15.2]);publication_figure(f,'style');name='F_COMPUTATIONAL_COST';savefig(f,fullfile(out,[name '.fig']));publication_figure(f,'pdf',fullfile(out,[name '.pdf']));print(f,fullfile(out,[name '.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(out,[name '.png']),'Resolution',180);close(f);
data=struct('methods',methods,'exact_equilibrium_counts',counts,'residual_state_counts',res,'online_components_seconds',parts,'online_repeat_totals_seconds',totals,'calibration_and_fit_seconds',offline,'complete_repeat_totals_seconds',fresh,'path_ids',ids,'path_median_online_ratios',ratios);
save(fullfile(out,[name '_data.mat']),'data','-v7');fid=fopen(fullfile(out,[name '_data.json']),'w','n','UTF-8');fwrite(fid,jsonencode(data,PrettyPrint=true),'char');fclose(fid);
end
