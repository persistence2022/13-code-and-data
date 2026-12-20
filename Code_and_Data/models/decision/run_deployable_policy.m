function answer=run_deployable_policy(model,maps,Q,cfg,policy,alpha)
t0=tic;t=tic;Ubase=predict_map(maps,Q,'load_hinge');predictionSeconds=toc(t);
Ubase(end,:)=Ubase(1,:);U=Ubase;n=size(Q,1)-1;assert(n==32);
assert(isequal(Q(end,:),Q(1,:)),'The prescribed load history must include identical first and final endpoints.');
selected=[];correction=zeros(0,size(U,2));history=struct([]);
querySeconds=0;scoreSeconds=0;interpolationSeconds=0;residualSeconds=0;rainflowSeconds=0;certificateSeconds=0;
for b=0:n
    cur=current_certificate(model,Q,U,cfg);
    residualSeconds=residualSeconds+cur.residual_seconds;rainflowSeconds=rainflowSeconds+cur.rainflow_seconds;certificateSeconds=certificateSeconds+cur.certificate_seconds;
    snap=struct('budget',b,'Lmax',cur.Lmax,'Umax',cur.Umax,'width',cur.width,'regret',cur.regret,...
        'gate',cur.gate,'strict_fraction',cur.strict_fraction,'selected_point',cur.selected_point);
    if b==0,history=snap;else,history(b+1)=snap;end
    if cur.gate(2)||b==n
        answer=struct('policy',policy,'alpha',alpha,'queries',b,'selected_indices',selected,'U',U,'current',cur,'history',history,...
            'full_fallback',b==n,'accepted',cur.gate(2),'checkpoints',b+1,'residual_states',(b+1)*size(Q,1),...
            'prediction_seconds',predictionSeconds,'query_seconds',querySeconds,'score_seconds',scoreSeconds,...
            'interpolation_seconds',interpolationSeconds,'residual_seconds',residualSeconds,...
            'rainflow_seconds',rainflowSeconds,'certificate_seconds',certificateSeconds,'online_seconds',toc(t0));
        if answer.accepted,answer.stopping_reason='joint_certificate';else,answer.stopping_reason='full_budget_unresolved';end
        return
    end
    t=tic;chosen=choose_query(cur,selected,policy,alpha,model,cfg);scoreSeconds=scoreSeconds+toc(t);
    assert(~ismember(chosen,selected));t=tic;queried=solve_ring_equilibrium(model,Q(chosen,:));querySeconds=querySeconds+toc(t);
    selected(end+1)=chosen;correction(end+1,:)=queried-Ubase(chosen,:);
    t=tic;
    if numel(selected)==1,delta=repmat(correction,n+1,1);
    else,[points,order]=sort(selected(:));values=correction(order,:);delta=interp1([points-n;points;points+n],[values;values;values],(1:n+1)','linear');end
    U=Ubase+delta;U(end,:)=U(1,:);interpolationSeconds=interpolationSeconds+toc(t);
end
error('Policy did not terminate');
end
