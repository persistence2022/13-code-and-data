function result=run_engineering_study(mode)
if nargin<1,mode='pilot';end
root=fileparts(mfilename('fullpath'));addpath(root);cfg=jsondecode(fileread(fullfile(root,'engineering_protocol.json')));maxNumCompThreads(cfg.max_threads);
out=fullfile(root,'results');if ~isfolder(out),mkdir(out);end
key=source_hash(root);diary(fullfile(out,['console_' mode '.txt']));cleanup=onCleanup(@()diary('off'));
fprintf('MATLAB %s mode %s source %s\n',version,mode,key);
t=tic;model=assemble_model(cfg,cfg.mesh_elements(1),cfg.mesh_elements(2));assemblySeconds=toc(t);
t=tic;model.Kfactor=decomposition(model.K,'chol');dual=model.Kfactor\model.C';model.Cdual=sqrt(max(full(sum(model.C.*dual',2)),0));dualSeconds=toc(t);
verification=verify_model(model,cfg);writejson(fullfile(out,'module_verification.json'),verification);assert(verification.passed);
t=tic;model.preload=solve_states(model,[0,0,0],cfg);preloadSetupSeconds=toc(t);
if strcmp(mode,'pilot')
    Q=history_loads(2,17);[U,info]=solve_states(model,Q,cfg);[E,eta,R]=residual_bounds(model,Q,U);S=U*model.C';
    result=struct('dofs',size(model.K,1),'elements',model.nx*model.ny,'observations',size(model.C,1),'maximum_force_residual_N',max(abs(R),[],'all'),'maximum_exact_stress_bound_MPa',max(E,[],'all'),'minimum_contacts',min(sum(U(:,model.contact)<0,2)),'maximum_contacts',max(sum(U(:,model.contact)<0,2)),'maximum_iterations',max(info.iterations),'stress_range_MPa',max(max(S)-min(S)),'assembly_seconds',assemblySeconds,'dual_seconds',dualSeconds);
    writejson(fullfile(out,'pilot.json'),result);disp(result);return
end
if strcmp(mode,'mesh')
    result=mesh_study(cfg,out);return
end
trainingFile=fullfile(out,'training.mat');
if isfile(trainingFile)
    a=load(trainingFile);assert(strcmp(a.key,key),'Training source mismatch');maps=a.maps;training=a.training;
else
    [a,b,c]=ndgrid([-1,0,1]);Qtrain=[a(:),b(:),c(:)].*cfg.calibration_halfwidth_N';
    t=tic;[Utrain,trainInfo]=solve_states(model,Qtrain,cfg);trainingSeconds=toc(t);
    t=tic;maps=fit_maps(Qtrain,Utrain,cfg,repmat(.01,1,size(Utrain,2)));fitSeconds=toc(t);
    training=struct('calibration_solves',27,'calibration_seconds',trainingSeconds,'fit_seconds',fitSeconds,'ridge',maps.lambda,'maximum_residual_N',max(trainInfo.residual),'assembly_seconds',assemblySeconds,'dual_seconds',dualSeconds,'preload_setup_seconds',preloadSetupSeconds);
    save(trainingFile,'Qtrain','Utrain','maps','training','key','-v7.3');
end
writejson(fullfile(out,'training_metrics.json'),training);export_model(model,cfg,out);
if strcmp(mode,'ablation'),result=ablation_study(model,maps,cfg,key,out);return;end
if strcmp(mode,'timing'),result=timing_study(model,maps,cfg,key,out);return;end
assert(strcmp(mode,'formal'));
rows=struct([]);allResults=cell(3,2,3,3);paths=cfg.path_ids;thresholds=cfg.width_loss_thresholds;
for p=1:3
 for nn=1:numel(cfg.history_endpoints)
    N=cfg.history_endpoints(nn);Q=history_loads(p,N);f=fullfile(out,sprintf('history_%s_%d.mat',paths{p},N));
    if isfile(f)
        a=load(f);assert(strcmp(a.key,key),'History source mismatch');Uref=a.Uref;Dref=a.Dref;Sref=a.Sref;refInfo=a.refInfo;
    else
        [Uref,refInfo]=solve_states(model,Q(1:end-1,:),cfg);Uref=[Uref;Uref(1,:)];Sref=Uref*model.C';Dref=count_current_demand(Sref,cfg.demand_reference_MPa);save(f,'Q','Uref','Sref','Dref','refInfo','key','-v7.3');
    end
    for threshold=1:3
     for policy=1:3
        output=fullfile(out,sprintf('policy_%s_%d_%d_%s.mat',paths{p},N,threshold,cfg.policies{policy}));
        if isfile(output)
            a=load(output);assert(strcmp(a.key,key),'Policy source mismatch');answer=a.answer;
        else
            answer=run_policy(model,maps,Q,cfg,cfg.policies{policy},thresholds(threshold,:));save(output,'answer','key','-v7.3');
        end
        row=assess(answer,model,Q,Uref,Sref,Dref,cfg);row.path=paths{p};row.endpoints=N;row.width_tolerance=thresholds(threshold,1);row.loss_tolerance=thresholds(threshold,2);row.dofs=size(model.K,1);row.observations=size(model.C,1);
        if isempty(rows),rows=row;else,rows(end+1)=row;end
        allResults{p,nn,threshold,policy}=answer;
        writetable(struct2table(rows),fullfile(out,'policy_metrics.csv'));
        fprintf('%s N%d tol %.3f %s queries%d accepted%d width%.6g loss%.6g violations%d\n',paths{p},N,thresholds(threshold,1),cfg.policies{policy},answer.queries,answer.accepted,row.width_m5,row.actual_loss_m5,row.stress_violations+row.demand_violations_m5);
     end
    end
 end
end
result=struct('source_hash',key,'rows',rows,'training',training,'verification',verification);writejson(fullfile(out,'formal_summary.json'),result);
assert(all([rows.accepted])&&all([rows.stress_violations]==0)&&all([rows.demand_violations_m5]==0)&&all([rows.demand_violations_m3]==0));
end

function model=assemble_model(cfg,nx,ny)
L=cfg.geometry_mm.length;H=cfg.geometry_mm.height;b=cfg.geometry_mm.width;E=cfg.elasticity.E_MPa;nu=cfg.elasticity.poisson;
[X,Y]=ndgrid(linspace(-L/2,L/2,nx+1),linspace(0,H,ny+1));xy=[X(:),Y(:)];nodes=reshape(1:numel(X),nx+1,ny+1);nd=2*size(xy,1);ne=nx*ny;conn=zeros(ne,4);elementDofs=zeros(ne,8);
D=E/(1-nu^2)*[1,nu,0;nu,1,0;0,0,(1-nu)/2];ii=zeros(ne*64,1);jj=ii;vv=ii;e=0;
for j=1:ny
 for i=1:nx
    e=e+1;nn=[nodes(i,j),nodes(i+1,j),nodes(i+1,j+1),nodes(i,j+1)];conn(e,:)=nn;dofs=reshape([2*nn-1;2*nn],1,[]);elementDofs(e,:)=dofs;ke=zeros(8);
    for xi=[-1,1]/sqrt(3)
     for eta=[-1,1]/sqrt(3)
        [B,detJ]=q4_B(xy(nn,:),xi,eta);ke=ke+B'*D*B*detJ*b;
     end
    end
    [I,J]=ndgrid(dofs,dofs);r=(e-1)*64+(1:64);ii(r)=I(:);jj(r)=J(:);vv(r)=ke(:);
 end
end
Kelastic=sparse(ii,jj,vv,nd,nd);Kelastic=(Kelastic+Kelastic')/2;K=Kelastic;
bolts=zeros(2,1);fpre=zeros(nd,1);
for k=1:2
    [~,node]=min(sum((xy-[cfg.bolt_x_mm(k),H]).^2,2));assert(norm(xy(node,:)-[cfg.bolt_x_mm(k),H])<1e-9);bolts(k)=2*node;K(bolts(k),bolts(k))=K(bolts(k),bolts(k))+cfg.bolt_stiffness_N_per_mm;fpre(bolts(k))=-cfg.bolt_preload_N;
end
free=setdiff((1:nd)',2*nodes(1,1)-1);map=zeros(nd,1);map(free)=1:numel(free);contact=map(2*nodes(:,1));weight=ones(nx+1,1)*L/nx;weight([1,end])=weight([1,end])/2;kc=cfg.foundation_stiffness_N_per_mm3*b*weight;
top=2*nodes(:,end);x=xy(nodes(:,end),1);shape=[ones(nx+1,1),2*x/L,cos(2*pi*x/L)];shape(:,3)=shape(:,3)-sum(weight.*shape(:,3))/sum(weight);
shape=shape.*weight;shape=shape./sum(abs(shape),1);Bload=zeros(nd,3);Bload(top,:)=shape;
obs=[];C=zeros(numel(cfg.stress_x_mm)*numel(cfg.stress_y_mm)+2,nd);r=0;
for y=cfg.stress_y_mm'
 for x=cfg.stress_x_mm'
    r=r+1;i=min(nx,max(1,floor((x+L/2)/(L/nx))+1));j=min(ny,max(1,floor(y/(H/ny))+1));ee=(j-1)*nx+i;nn=conn(ee,:);xi=2*(x-xy(nn(1),1))/(L/nx)-1;eta=2*(y-xy(nn(1),2))/(H/ny)-1;B=q4_B(xy(nn,:),xi,eta);C(r,elementDofs(ee,:))=D(1,:)*B;obs=[obs;[x,y,1]];
 end
end
for k=1:2,r=r+1;C(r,bolts(k))=cfg.bolt_stiffness_N_per_mm/cfg.bolt_area_mm2;obs=[obs;cfg.bolt_x_mm(k),H,2];end
model=struct('K',K(free,free),'Kelastic',Kelastic,'G',sparse((1:numel(contact))',contact,1,numel(contact),numel(free)), 'contact',contact,'kc',kc,'B',Bload(free,:),'fpre',fpre(free),'C',sparse(C(:,free)),'xy',xy,'conn',conn,'elementDofs',elementDofs,'free',free,'D',D,'observations',obs,'nx',nx,'ny',ny,'boltDofs',map(bolts),'all_bolt_dofs',bolts,'loadResultant',sum(Bload(2:2:end,:),1),'loadMoment',xy(:,1)'*Bload(2:2:end,:));
end

function [B,detJ]=q4_B(xy,xi,eta)
d=[-(1-eta),(1-eta),(1+eta),-(1+eta);-(1-xi),-(1+xi),(1+xi),(1-xi)]/4;J=d*xy;detJ=det(J);assert(detJ>0);grad=J\d;B=zeros(3,8);B(1,1:2:8)=grad(1,:);B(2,2:2:8)=grad(2,:);B(3,1:2:8)=grad(2,:);B(3,2:2:8)=grad(1,:);
end

function [U,info]=solve_states(model,Q,cfg)
U=zeros(size(Q,1),size(model.K,1));iterations=zeros(size(Q,1),1);residual=iterations;
for t=1:size(Q,1)
    rhs=model.B*Q(t,:)'+model.fpre;u=zeros(size(rhs));
    for iter=1:80
        v=u(model.contact);active=v<0;r=model.K*u+model.G'*(model.kc.*min(v,0))-rhs;
        if max(abs(r))<=cfg.solver_residual_tolerance_N,break;end
        tangent=model.K+sparse(model.contact(active),model.contact(active),model.kc(active),numel(u),numel(u));step=-(tangent\r);
        energy=.5*u'*(model.K*u)+.5*sum(model.kc.*min(v,0).^2)-rhs'*u;derivative=r'*step;alpha=1;
        for line=1:40
            trial=u+alpha*step;energyTrial=.5*trial'*(model.K*trial)+.5*sum(model.kc.*min(trial(model.contact),0).^2)-rhs'*trial;
            if energyTrial<=energy+1e-4*alpha*derivative+eps(max(1,abs(energy)))*64,break;end
            alpha=alpha/2;
        end
        u=trial;
    end
    r=model.K*u+model.G'*(model.kc.*min(u(model.contact),0))-rhs;assert(max(abs(r))<=cfg.solver_residual_tolerance_N,sprintf('Equilibrium residual %.6g N',max(abs(r))));U(t,:)=u';iterations(t)=iter;residual(t)=max(abs(r));
end
info=struct('iterations',iterations,'residual',residual);
end

function [E,eta,R]=residual_bounds(model,Q,U)
R=U*model.K+min(U(:,model.contact),0).*model.kc'*model.G-Q*model.B'-model.fpre';Z=model.Kfactor\R';eta=sqrt(max(sum(R.*Z',2),0));E=eta*model.Cdual';
end

function current=certificate(model,Q,U,cfg,threshold)
t=tic;[E,eta,R]=residual_bounds(model,Q,U);residualSeconds=toc(t);S=U*model.C';t=tic;D=count_current_demand(S,cfg.demand_reference_MPa);rainflowSeconds=toc(t);
t=tic;strict=certify_rainflow_intervals(S,E,[3,5],cfg.demand_reference_MPa,cfg.numeric_guard_MPa);bounds=certify_global_demands(S,E,D,strict,[3,5],cfg.demand_reference_MPa,cfg.numeric_guard_MPa);certificateSeconds=toc(t);
[~,selected]=max(D,[],1);L=max(bounds.hybrid_lower,[],1);H=max(bounds.hybrid_upper,[],1);width=zeros(1,2);loss=width;
for k=1:2,if H(k)+L(k)>0,width(k)=2*(H(k)-L(k))/(H(k)+L(k));end;if H(k)>0,loss(k)=max(0,1-bounds.hybrid_lower(selected(k),k)/H(k));end;end
current=struct('E',E,'eta',eta,'R',R,'S',S,'D',D,'bounds',bounds,'strict_fraction',mean(strict.accepted),'selected_point',selected,'Lmax',L,'Umax',H,'width',width,'loss',loss,'gate',width<=threshold(1)&loss<=threshold(2),'residual_seconds',residualSeconds,'rainflow_seconds',rainflowSeconds,'certificate_seconds',certificateSeconds);
end

function a=run_policy(model,maps,Q,cfg,policy,threshold,predictor)
if nargin<7,predictor='learned_contact';end
t0=tic;[Ubase,prediction]=predict_states(model,maps,Q,cfg,predictor);predictionSeconds=prediction.total_seconds;n=size(Q,1)-1;Ubase(end,:)=Ubase(1,:);U=Ubase;selected=[];history=struct([]);querySeconds=0;scoreSeconds=0;interpolationSeconds=0;residualSeconds=0;rainflowSeconds=0;certificateSeconds=0;
for budget=0:n
    cur=certificate(model,Q,U,cfg,threshold);residualSeconds=residualSeconds+cur.residual_seconds;rainflowSeconds=rainflowSeconds+cur.rainflow_seconds;certificateSeconds=certificateSeconds+cur.certificate_seconds;
    snap=struct('budget',budget,'width',cur.width,'loss',cur.loss,'strict_fraction',cur.strict_fraction,'selected_point',cur.selected_point,'maximum_eta',max(cur.eta));if budget==0,history=snap;else,history(end+1)=snap;end
    if cur.gate(2)||budget==n
        a=struct('policy',policy,'predictor',predictor,'prediction',prediction,'queries',budget,'selected_indices',selected,'U',U,'Ubase',Ubase,'current',cur,'history',history,'accepted',cur.gate(2),'checkpoints',budget+1,'prediction_seconds',predictionSeconds,'query_seconds',querySeconds,'score_seconds',scoreSeconds,'interpolation_seconds',interpolationSeconds,'residual_seconds',residualSeconds,'rainflow_seconds',rainflowSeconds,'certificate_seconds',certificateSeconds,'online_seconds',toc(t0));return
    end
    t=tic;chosen=next_query(cur,selected,policy,model,cfg);scoreSeconds=scoreSeconds+toc(t);t=tic;queried=solve_states(model,Q(chosen,:),cfg);querySeconds=querySeconds+toc(t);selected(end+1)=chosen;
    t=tic;U(chosen,:)=queried;U(end,:)=U(1,:);interpolationSeconds=interpolationSeconds+toc(t);
end
end

function [U,detail]=predict_states(model,maps,Q,cfg,predictor)
t0=tic;n=size(Q,1)-1;hingeSeconds=0;if strcmp(predictor,'preload_contact'),raw=zeros(size(Q,1),size(model.K,1));else,t=tic;raw=predict_map(maps,Q,'load_hinge');hingeSeconds=toc(t);end;correctionSeconds=0;factorizations=0;linearStates=0;
if strcmp(predictor,'raw')
    U=raw;
else
    t=tic;
    if strcmp(predictor,'preload_contact')
        masks=repmat(model.preload(model.contact)<0,n,1);
    else
        masks=raw(1:n,model.contact)<0;
    end
    [uniqueMasks,~,group]=unique(masks,'rows');U=zeros(size(raw));
    for k=1:size(uniqueMasks,1)
        active=uniqueMasks(k,:)';H=model.K+sparse(model.contact(active),model.contact(active),model.kc(active),size(model.K,1),size(model.K,1));members=find(group==k);rhs=model.B*Q(members,:)'+model.fpre;U(members,:)=(H\rhs)';
    end
    U(end,:)=U(1,:);factorizations=size(uniqueMasks,1);linearStates=n;correctionSeconds=toc(t);
end
detail=struct('hinge_seconds',hingeSeconds,'linear_correction_seconds',correctionSeconds,'factorizations',factorizations,'linear_states',linearStates,'total_seconds',toc(t0));
end

function index=next_query(cur,selected,policy,model,cfg)
n=size(cur.S,1)-1;score=cur.eta(1:n);
if strcmp(policy,'uniform')
    order=1;level=2;while level<=n,order=[order,1+(1:2:level-1)*n/level];level=level*2;end;index=order(numel(selected)+1);return
elseif strcmp(policy,'goal')
    upper=cur.bounds.hybrid_upper(:,2);lower=cur.bounds.hybrid_lower(:,2);eligible=find(upper>=max(lower));[~,order]=sort(upper(eligible),'descend');materials=eligible(order(1:min(cfg.top_material_candidates,numel(order))));weights=zeros(n+1,1);
    for j=materials'
        rf=rainflow(cur.S(:,j));if isempty(rf),continue;end;derivative=rf(:,1).*5.*(rf(:,2)/cfg.demand_reference_MPa).^4;derivative=derivative*model.Cdual(j)*max(upper(j)-lower(j),0)/max(upper(j),realmin);
        for c=1:size(rf,1),a=round(rf(c,4));b=round(rf(c,5));weights(a)=weights(a)+derivative(c);weights(b)=weights(b)+derivative(c);end
    end
    weights(1)=weights(1)+weights(end);w=weights(1:n);w=w+.25*(circshift(w,1)+circshift(w,-1));if max(w)>0,w=w/max(w);end;score=score.*(1+cfg.selected_alpha*w);
end
score(selected)=-Inf;[~,index]=max(score);
end

function Q=history_loads(p,N)
t=linspace(0,1,N)';switch p
 case 1,Q=[2100*sin(2*pi*t),1000*sin(2*pi*t+.55),700*sin(4*pi*t+.20)];
 case 2,Q=[1700*sin(2*pi*t)+400*sin(4*pi*t),1250*cos(2*pi*t),1100*sin(6*pi*t+.45)];
 case 3,Q=[400+1700*sin(2*pi*t),1150*sin(2*pi*t+1.1),950*sin(4*pi*t-.65)];
end;Q(end,:)=Q(1,:);
end

function row=assess(a,model,Q,Uref,Sref,Dref,cfg)
cur=a.current;Dmax=max(Dref,[],1);actual=zeros(1,2);for k=1:2,actual(k)=max(0,1-Dref(cur.selected_point(k),k)/Dmax(k));end;tol=cfg.numeric_comparison_tolerance*max(1,Dmax);violations=sum(Dref<cur.bounds.hybrid_lower-tol|Dref>cur.bounds.hybrid_upper+tol,1);Eref=residual_bounds(model,Q,Uref);stressViolations=sum(abs(cur.S-Sref)>cur.E+Eref+cfg.numeric_guard_MPa,'all');
row=struct('policy',a.policy,'queries',a.queries,'checkpoints',a.checkpoints,'accepted',a.accepted,'width_m5',cur.width(2),'loss_bound_m5',cur.loss(2),'actual_loss_m5',actual(2),'Dmax_reference_m5',Dmax(2),'Dmax_prediction_m5',max(cur.D(:,2)),'Dmax_lower_m5',cur.Lmax(2),'Dmax_upper_m5',cur.Umax(2),'demand_violations_m5',violations(2),'demand_violations_m3',violations(1),'stress_violations',stressViolations,'width_m3',cur.width(1),'loss_bound_m3',cur.loss(1),'actual_loss_m3',actual(1),'strict_fraction',cur.strict_fraction,'minimum_contacts',min(sum(Uref(:,model.contact)<0,2)),'maximum_contacts',max(sum(Uref(:,model.contact)<0,2)),'distinct_contact_masks',size(unique(Uref(:,model.contact)<0,'rows'),1),'maximum_stress_error_MPa',max(abs(cur.S-Sref),[],'all'),'maximum_stress_bound_MPa',max(cur.E,[],'all'),'online_seconds',a.online_seconds,'query_seconds',a.query_seconds,'residual_seconds',a.residual_seconds,'rainflow_seconds',a.rainflow_seconds,'certificate_seconds',a.certificate_seconds,'score_seconds',a.score_seconds,'interpolation_seconds',a.interpolation_seconds,'prediction_seconds',a.prediction_seconds);
row.predictor=a.predictor;row.linear_correction_seconds=a.prediction.linear_correction_seconds;row.correction_factorizations=a.prediction.factorizations;row.initial_maximum_stress_error_MPa=max(abs(a.Ubase*model.C'-Sref),[],'all');[~,eta,R]=residual_bounds(model,Q,a.Ubase);row.initial_maximum_eta=max(eta);row.initial_equilibrated_states=sum(max(abs(R(1:end-1,:)),[],2)<cfg.solver_residual_tolerance_N);row.initial_mask_mismatch_fraction=mean((a.Ubase(:,model.contact)<0)~=(Uref(:,model.contact)<0),'all');row.minimum_bolt_force_N=min(cfg.bolt_preload_N+cfg.bolt_stiffness_N_per_mm*Uref(:,model.boltDofs),[],'all');
end

function rows=ablation_study(model,maps,cfg,key,out)
rows=struct([]);names={'raw','preload_contact','learned_contact'};
for p=1:3
 for nn=1:2
    N=cfg.history_endpoints(nn);Q=history_loads(p,N);r=load(fullfile(out,sprintf('history_%s_%d.mat',cfg.path_ids{p},N)));
    for predictor=1:3
        name=names{predictor};file=fullfile(out,sprintf('ablation_%s_%d_%s.mat',cfg.path_ids{p},N,name));
        if isfile(file),a=load(file);assert(strcmp(a.key,key));answer=a.answer;else,answer=run_policy(model,maps,Q,cfg,'goal',cfg.primary_threshold',name);save(file,'answer','key','-v7.3');end
        row=assess(answer,model,Q,r.Uref,r.Sref,r.Dref,cfg);row.path=cfg.path_ids{p};row.endpoints=N;if isempty(rows),rows=row;else,rows(end+1)=row;end;writetable(struct2table(rows),fullfile(out,'ablation_metrics.csv'));fprintf('ABLATION %s N%d %s queries%d\n',cfg.path_ids{p},N,name,answer.queries);
    end
 end
end
end

function v=verify_model(model,cfg)
affine=[.002,.001;-.003,.004];displacement=(model.xy*affine')';u=displacement(:);exact=[affine(1,1);affine(2,2);affine(1,2)+affine(2,1)];err=0;
for e=1:size(model.conn,1)
 for xi=[-1,1]/sqrt(3)
  for eta=[-1,1]/sqrt(3),B=q4_B(model.xy(model.conn(e,:),:),xi,eta);err=max(err,max(abs(B*u(model.elementDofs(e,:))-exact)));end
 end
end
[~,cholFlag]=chol(model.K);symmetry=norm(model.K-model.K','fro')/norm(model.K,'fro');rigid=zeros(size(model.xy));rigid(:,1)=-model.xy(:,2);rigid(:,2)=model.xy(:,1);r=rigid';rigidEnergy=r(:)'*model.Kelastic*r(:);scale=norm(model.Kelastic,'fro')*norm(r(:))^2;
rng(37031,'twister');A=randn(7);K=A'*A+eye(7);G=randn(4,7);kc=[2;3;5;7];rhs=randn(7,1);solutions=[];
for mask=0:15
 active=logical(bitget(mask,1:4));H=K+G(active,:)'*diag(kc(active))*G(active,:);x=H\rhs;s=G*x;if all(s(active)<=1e-10)&&all(s(~active)>=-1e-10),solutions=[solutions,x];end
end
assert(size(solutions,2)==1);x=zeros(7,1);for k=1:50,s=G*x;active=s<0;H=K+G(active,:)'*diag(kc(active))*G(active,:);next=H\rhs;if norm(next-x)<1e-12,x=next;break;end;x=next;end;contactError=norm(x-solutions(:,1));
[pre,info]=solve_states(model,[0,0,0],cfg);v=struct('patch_maximum_strain_error',err,'stiffness_relative_asymmetry',symmetry,'cholesky_flag',cholFlag,'relative_rigid_rotation_energy',abs(rigidEnergy)/max(1,scale),'small_contact_exhaustive_displacement_error',contactError,'preload_equilibrium_maximum_residual_N',max(info.residual),'preload_contact_count',sum(pre(model.contact)<0),'passed',err<1e-12&&cholFlag==0&&symmetry<1e-14&&abs(rigidEnergy)/max(1,scale)<1e-14&&contactError<1e-10);
end

function result=mesh_study(cfg,out)
rows=struct([]);solutions=cell(3,3);meshes=cfg.mesh_comparison_elements;
for mesh=1:size(meshes,1)
    model=assemble_model(cfg,meshes(mesh,1),meshes(mesh,2));
    for p=1:3
        Q=history_loads(p,65);[U,info]=solve_states(model,Q,cfg);S=U*model.C';D=count_current_demand(S,cfg.demand_reference_MPa);[Dmax,index]=max(D(:,2));range=max(S)-min(S);row=struct('nx',model.nx,'ny',model.ny,'dofs',size(model.K,1),'path',cfg.path_ids{p},'Dmax_m5',Dmax,'governing_site',index,'governing_x_mm',model.observations(index,1),'governing_y_mm',model.observations(index,2),'governing_kind',model.observations(index,3),'governing_range_MPa',range(index),'maximum_residual_N',max(info.residual));if isempty(rows),rows=row;else,rows(end+1)=row;end;solutions{mesh,p}=struct('S',S,'D',D,'U',U,'Q',Q);fprintf('MESH %dx%d path%d D%.8g site%d\n',model.nx,model.ny,p,Dmax,index);
    end
end
for mesh=1:3
 for p=1:3
    ix=(mesh-1)*3+p;fine=solutions{3,p};cur=solutions{mesh,p};rows(ix).max_abs_stress_difference_MPa=max(abs(cur.S-fine.S),[],'all');rows(ix).relative_maximum_demand_difference=abs(max(cur.D(:,2))/max(fine.D(:,2))-1);
 end
end
writetable(struct2table(rows),fullfile(out,'mesh_metrics.csv'));save(fullfile(out,'mesh_solutions.mat'),'solutions','rows','-v7.3');result=rows;
end

function rows=timing_study(model,maps,cfg,key,out)
Q=history_loads(1,17);solve_states(model,Q,cfg);run_policy(model,maps,Q,cfg,'goal',cfg.primary_threshold');rows=struct([]);
for repeat=1:cfg.timing_repeats
 for p=1:3
  for nn=1:2
    N=cfg.history_endpoints(nn);Q=history_loads(p,N);
    t=tic;[U,~]=solve_states(model,Q(1:end-1,:),cfg);solveSeconds=toc(t);t=tic;U=[U;U(1,:)];D=count_current_demand(U*model.C',cfg.demand_reference_MPa);countSeconds=toc(t);baseline=solveSeconds+countSeconds;t=tic;directCertificate=certificate(model,Q,U,cfg,cfg.primary_threshold');certificateTotalSeconds=toc(t);assert(directCertificate.gate(2));certifiedBaseline=solveSeconds+certificateTotalSeconds;
    for order=1:3
        orders=cfg.timing_policy_order;if iscell(orders{1}),these=orders{repeat};policy=these{order};else,policy=orders{repeat,order};end;a=run_policy(model,maps,Q,cfg,policy,cfg.primary_threshold');row=struct('repeat',repeat,'path',cfg.path_ids{p},'endpoints',N,'policy',policy,'queries',a.queries,'online_seconds',a.online_seconds,'direct_seconds',baseline,'direct_certified_seconds',certifiedBaseline,'direct_terminal_certificate_seconds',certificateTotalSeconds,'direct_solve_seconds',solveSeconds,'direct_count_seconds',countSeconds,'query_seconds',a.query_seconds,'residual_seconds',a.residual_seconds,'rainflow_seconds',a.rainflow_seconds,'certificate_seconds',a.certificate_seconds,'score_seconds',a.score_seconds,'interpolation_seconds',a.interpolation_seconds,'prediction_seconds',a.prediction_seconds,'linear_correction_seconds',a.prediction.linear_correction_seconds,'correction_factorizations',a.prediction.factorizations,'direct_over_adaptive_ratio',baseline/a.online_seconds,'direct_certified_over_adaptive_ratio',certifiedBaseline/a.online_seconds);if isempty(rows),rows=row;else,rows(end+1)=row;end;writetable(struct2table(rows),fullfile(out,'timing_metrics.csv'));fprintf('TIMING repeat%d %s N%d %s online%.6g direct%.6g\n',repeat,cfg.path_ids{p},N,policy,a.online_seconds,baseline);
    end
  end
 end
end
writejson(fullfile(out,'timing_environment.json'),struct('matlab',version,'computer',computer,'max_threads',cfg.max_threads,'source_hash',key,'measurement','Wall time using tic/toc, warmup then cyclic policy order, primary joint threshold only'));
end

function export_model(model,cfg,out)
writetable(array2table(model.observations,'VariableNames',{'x_mm','y_mm','kind_1_plate_2_bolt'}),fullfile(out,'material_locations.csv'));[pre,~]=solve_states(model,[0,0,0],cfg);writejson(fullfile(out,'finite_element_model.json'),struct('nodes',size(model.xy,1),'elements',size(model.conn,1),'free_dofs',size(model.K,1),'contact_nodes',numel(model.contact),'stress_observations',size(model.C,1),'load_resultants',model.loadResultant,'load_moments_Nmm_per_N',model.loadMoment,'preload_displacement_minimum_mm',min(pre),'preload_displacement_maximum_mm',max(pre),'maximum_dual_stress_factor',max(model.Cdual)));K=model.K;G=model.G;C=model.C;B=model.B;fpre=model.fpre;kc=model.kc;xy=model.xy;conn=model.conn;free=model.free;observations=model.observations;save(fullfile(out,'finite_element_operators.mat'),'K','G','C','B','fpre','kc','xy','conn','free','observations','-v7.3');
end

function writejson(file,value)
f=fopen(file,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fwrite(f,jsonencode(value,'PrettyPrint',true),'char');
end

function key=source_hash(root)
files=dir(fullfile(root,'*.m'));files=[files;dir(fullfile(root,'engineering_protocol.json'))];[~,order]=sort({files.name});files=files(order);md=java.security.MessageDigest.getInstance('SHA-256');for i=1:numel(files),f=fopen(fullfile(root,files(i).name),'r');b=fread(f,Inf,'*uint8');fclose(f);md.update(uint8(files(i).name));md.update(b);end;key=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
