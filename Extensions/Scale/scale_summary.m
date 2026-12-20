function T=scale_summary(root)
if nargin<1,root=fileparts(mfilename('fullpath'));end
here=fileparts(mfilename('fullpath'));
M=readtable(fullfile(here,'..','Mesh','Fixed_Point_Demands.csv'),'TextType','string');
M=M(M.nx==192 & M.ny==24,:);
folders=["results","path_B","path_C"];
families=["phase_coupled","harmonic_mixture","biased_cycle"];
labels=["A","B","C"];
methods=["direct","uniform","residual","goal"];
times=zeros(3,4,3); setup=zeros(1,3); n=zeros(3,4);rows=struct([]);
for k=1:3
    d=fullfile(root,folders(k));
    s=readtable(fullfile(d,'Setup.csv'));
    assert(s.nx==192 && s.ny==24 && s.dofs==9649 && s.N==65 && s.calibration_states==27)
    setup(k)=s.training_s+s.fitting_s;
    v=readtable(fullfile(d,'Timing.csv'),'TextType','string');
    h=readtable(fullfile(d,'Demand.csv'),'TextType','string');
    q=readtable(fullfile(d,'Trajectory.csv'),'TextType','string');
    ref=sortrows(M(M.family==families(k),:),'site');
    assert(height(ref)==95 && isequal(ref.site,(1:95)'))
    for j=1:4
        p=methods(j); u=sortrows(v(v.policy==p,:),'repeat_id');
        assert(isequal(u.repeat_id,(1:3)') && numel(unique(u.queries))==1)
        assert(all(u.width<=.1 & u.loss_bound<=.05 & u.realized_loss<=u.loss_bound+1e-10))
        assert(all(u.stress_violations+u.violations_m3+u.violations_m5==0))
        if j>1
            idx=q(q.policy==p,:);
            assert(isequal(idx.budget,(0:u.queries(1))'))
            assert(isequal(find(idx.width<=.1 & idx.loss_bound<=.05),height(idx)))
        end
        site=sortrows(h(h.policy==p,:),'site');
        assert(isequal(site.site,ref.site))
        discrepancy=max(abs(site.reference_D5-ref.D5))/max(ref.D5);
        assert(discrepancy<1e-8)
        n(k,j)=u.queries(1);
        times(:,j,k)=u.online_s;
        row=struct('path',labels(k),'policy',p,'queries',u.queries(1),...
            'mean_s',mean(u.online_s),'min_s',min(u.online_s),'max_s',max(u.online_s),...
            'mean_with_calibration_s',mean(u.online_with_training_s),...
            'mean_solve_s',mean(u.solve_s),'mean_residual_s',mean(u.residual_s),...
            'mean_prediction_s',mean(u.prediction_s),'site',u.site(1),'width',u.width(1),...
            'loss_bound',u.loss_bound(1),'realized_loss',u.realized_loss(1),...
            'normalized_mesh_difference',discrepancy);
        if isempty(rows),rows=row;else, rows(end+1)=row; end
    end
end
T=struct2table(rows);writetable(T,fullfile(root,'Summary.csv'))
sums=sum(times,3);
aggregate=table(methods',sum(n,1)',mean(sums,1)',min(sums,[],1)',max(sums,[],1)',...
    mean(sums,1)'+mean(setup)*[0;1;1;1],...
    'VariableNames',{'policy','queries','mean_s','min_s','max_s','mean_with_one_calibration_s'});
writetable(aggregate,fullfile(root,'Combined.csv'))
end

