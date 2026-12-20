function [influence,cost] = policy_sensitivity(output)
root = fileparts(fileparts(mfilename('fullpath')));
if nargin<1, output=fullfile(pwd,'policy_sensitivity_results'); end
if ~isfolder(output), mkdir(output); end
D = fullfile(root,'Code_and_Data','reference_data','decision');
p = readtable(fullfile(root,'Data','S5_All_Terminal_Results.csv'),TextType="string");
T = readtable(fullfile(D,'complete_cost_paths.csv'),TextType="string");
C = readtable(fullfile(D,'complete_cost_calibration.csv'),TextType="string");
ids=unique(p.operator_id);
assert(numel(ids)==6 && height(p)==216 && all(p.accepted==1));
r=sortrows(p(p.policy=="residual",:),"path_id");
g=sortrows(p(p.policy=="goal",:),"path_id");
assert(height(r)==72 && all(r.path_id==g.path_id) && numel(unique(r.path_id))==72);
assert(all(r.operator_id==g.operator_id) && all(r.design_cell==g.design_cell));
a=zeros(numel(ids),6);
for k=1:numel(ids)
    I=r.operator_id==ids(k);
    assert(nnz(I)==12);
    a(k,:)=[counts(r.queries(I),g.queries(I)),counts(r.queries(~I),g.queries(~I))];
end
influence=[table(ids,VariableNames="operator"),array2table(a,VariableNames=["residual_queries","goal_queries","reduction_pct","other_residual_queries","other_goal_queries","other_reduction_pct"])];
rep=unique(T.repeat);
assert(numel(rep)==3);
b=zeros(numel(rep),5);
for k=1:numel(rep)
    c=C(C.repeat==rep(k),:);
    d=sortrows(T(T.repeat==rep(k) & T.method=="direct",:),"path");
    h=sortrows(T(T.repeat==rep(k) & T.method=="goal",:),"path");
    assert(height(c)==6 && all(sort(c.operator)==ids) && all(c.calibration_solves==27));
    assert(isequal(d.path,g.path_id) && isequal(h.path,g.path_id) && all(d.unique_queries==32) && all(h.unique_queries==g.queries));
    nd=sum(d.unique_queries);
    ng=sum(h.unique_queries)+sum(c.calibration_solves);
    td=sum(d.online_seconds);
    tg=sum(h.online_seconds)+sum(c.calibration_seconds+c.fitting_seconds);
    assert(nd>ng);
    b(k,:)=[nd,ng,td,tg,1000*(tg-td)/(nd-ng)];
end
cost=[table(rep,VariableNames="repeat"),array2table(b,VariableNames=["direct_solves","goal_with_calibration","direct_seconds","goal_with_fitting_seconds","extra_ms_per_solve_at_parity"])];
writetable(influence,fullfile(output,'Operator_Influence.csv'));
writetable(cost,fullfile(output,'Cost_Crossover.csv'));
end
function a=counts(r,g)
a=[sum(r),sum(g),100*sum(r-g)/sum(r)];
end
