function out=current_certificate(model,Q,U,cfg)
t=tic;[E,eta,R]=ring_residual_bounds(model,Q,U);residualSeconds=toc(t);
S=U*model.C'+model.S0';t=tic;D=count_current_demand(S,cfg.demand_reference_MPa);rainflowSeconds=toc(t);
t=tic;strict=certify_rainflow_intervals(S,E,[3,5],cfg.demand_reference_MPa,cfg.numeric_guard_MPa);
bound=certify_global_demands(S,E,D,strict,[3,5],cfg.demand_reference_MPa,cfg.numeric_guard_MPa);certSeconds=toc(t);
[~,j]=max(D,[],1);L=max(bound.hybrid_lower,[],1);H=max(bound.hybrid_upper,[],1);
width=zeros(1,2);regret=zeros(1,2);
for k=1:2
    if H(k)+L(k)>0,width(k)=2*(H(k)-L(k))/(H(k)+L(k));end
    if H(k)>0,regret(k)=max(0,1-bound.hybrid_lower(j(k),k)/H(k));end
end
out=struct('E',E,'eta',eta,'R',R,'S',S,'D',D,'bounds',bound,'strict_fraction',mean(strict.accepted),...
    'selected_point',j,'Lmax',L,'Umax',H,'width',width,'regret',regret,...
    'gate',width<=.10 & regret<=.05,'residual_seconds',residualSeconds,...
    'rainflow_seconds',rainflowSeconds,'certificate_seconds',certSeconds);
end
