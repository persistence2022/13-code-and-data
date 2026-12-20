function results = run_scale(outputFolder,mode,pathId)
if nargin<1 || isempty(outputFolder), outputFolder=fullfile(pwd,'scale_output'); end
if nargin<2, mode='study'; end
if nargin<3, pathId=1; end
assert(ismember(pathId,1:3))
assert(ismember(mode,{'study','pilot'}))
if ~isfolder(outputFolder), mkdir(outputFolder); end
here=fileparts(mfilename('fullpath'));
source=fullfile(here,'..','..','Code_and_Data','models','engineering','models','contact');
savedPath=path; restorePath=onCleanup(@()path(savedPath)); addpath(source,'-begin')
cfg=jsondecode(fileread(fullfile(source,'engineering_protocol.json')));
oldThreads=maxNumCompThreads(cfg.max_threads); restoreThreads=onCleanup(@()maxNumCompThreads(oldThreads));
oldState=rng; restoreRng=onCleanup(@()rng(oldState));
nx=192; ny=24; N=65; repeats=3;
if strcmp(mode,'pilot'), nx=64; ny=8; N=17; repeats=1; end
tol=cfg.primary_threshold';
t0=tic;
model=assemble_model(cfg,nx,ny);
model.Kfactor=decomposition(model.K,'chol');
dual=model.Kfactor\model.C';
model.Cdual=sqrt(max(full(sum(model.C.*dual',2)),0));
assembly_s=toc(t0);
v=verify_model(model,cfg);
assert(v.passed)
assert(all(abs(mod(model.observations(1:93,1)*nx/cfg.geometry_mm.length,1)-.5)<1e-10))
assert(all(abs(mod(model.observations(1:93,2)*ny/cfg.geometry_mm.height,1)-.5)<1e-10))
[a,b,c]=ndgrid([-1,0,1]);Qtrain=[a(:),b(:),c(:)].*cfg.calibration_halfwidth_N';
t0=tic;[Y,trainInfo]=solve_states(model,Qtrain,cfg);training_s=toc(t0);
t0=tic;maps=fit_maps(Qtrain,Y,cfg,repmat(.01,1,size(Y,2)));fitting_s=toc(t0);
Q=history_loads(pathId,N);
assert(~any(ismember(Q,Qtrain,'rows')))
assert(size(unique(Q,'rows'),1)==N-1)
dofs=size(model.K,1); calibration_states=size(Y,1); ridge=maps.lambda;
max_train_residual_N=max(trainInfo.residual);
patch_error=v.patch_maximum_strain_error;
writetable(table(nx,ny,dofs,N,calibration_states,assembly_s,training_s,fitting_s,ridge,...
    max_train_residual_N,patch_error),fullfile(outputFolder,'Setup.csv'));
fprintf('Q4 %d by %d, dofs %d, training %.4f s\n',nx,ny,dofs,training_s);
policies={'direct','uniform','residual','goal'};
warm=history_loads(1,17);
for k=1:4
    z=measure(policies{k},model,maps,warm,cfg,tol);
    assert(z.accepted)
end
rows=struct([]); seq=[]; stages=[];
for r=1:repeats
    order=circshift(1:4,1-r);
    for j=1:4
        k=order(j);
        answer{k}=measure(policies{k},model,maps,Q,cfg,tol);
        fprintf('Set %d %s, %d queries, %.4f s\n',r,policies{k},answer{k}.queries,answer{k}.online_seconds);
    end
    ref=answer{1}; [~,site]=max(ref.current.D(:,2));
    for k=1:4
        z=answer{k}; cur=z.current; idx=cur.selected_point(2);
        delta=abs(cur.S-ref.current.S);
        sv=nnz(delta>cur.E+ref.current.E+cfg.numeric_guard_MPa);
        d=ref.current.D;
        violation=d<cur.bounds.hybrid_lower-cfg.numeric_comparison_tolerance | ...
                    d>cur.bounds.hybrid_upper+cfg.numeric_comparison_tolerance;
        actual=max(0,1-d(idx,2)/d(site,2));
        err=abs(max(cur.D(:,2))/d(site,2)-1);
        assert(z.accepted && ~sv && ~any(violation,'all') && actual<=cur.loss(2)+1e-10)
        row=struct('policy',string(policies{k}),'repeat_id',r,'position',find(order==k),...
            'queries',z.queries,'online_s',z.online_seconds,'solve_s',z.query_seconds,...
            'prediction_s',z.prediction_seconds,'residual_s',z.residual_seconds,...
            'count_s',z.rainflow_seconds,'enclosure_s',z.certificate_seconds,'score_s',z.score_seconds,...
            'width',cur.width(2),'loss_bound',cur.loss(2),'realized_loss',actual,'site',idx,...
            'reference_site',site,'D5_peak',max(cur.D(:,2)),'peak_relative_error',err,...
            'D5_lower',cur.Lmax(2),'D5_upper',cur.Umax(2),'width_m3',cur.width(1),...
            'loss_bound_m3',cur.loss(1),'stress_violations',sv,'violations_m3',nnz(violation(:,1)),...
            'violations_m5',nnz(violation(:,2)),'max_stress_error_MPa',max(delta,[],'all'),...
            'max_stress_radius_MPa',max(cur.E,[],'all'),'max_force_residual_N',max(abs(cur.R),[],'all'),...
            'factorizations_predictor',z.prediction.factorizations,...
            'online_with_training_s',z.online_seconds+(k>1)*(training_s+fitting_s));
        if isempty(rows),rows=row;else, rows(end+1)=row;end
        if r==1
            seq{k}=z.selected_indices;
            demands=table(repmat(row.policy,95,1),(1:95)',d(:,2),cur.D(:,2),cur.bounds.hybrid_lower(:,2),cur.bounds.hybrid_upper(:,2),...
                'VariableNames',{'policy','site','reference_D5','terminal_D5','lower_D5','upper_D5'});
            if k==1, stages=demands; else, stages=[stages;demands]; end
            if k>1
                n=z.queries;
                a=vertcat(z.history.width); b=vertcat(z.history.loss);
                q=table(repmat(row.policy,n+1,1),(0:n)',[0;z.selected_indices(:)],a(:,2),b(:,2),...
                    'VariableNames',{'policy','budget','query_index','width','loss_bound'});
                if k==2, steps=q;else, steps=[steps;q];end
            end
        else
            assert(isequal(z.selected_indices,seq{k}))
        end
    end
    results=struct2table(rows);
    writetable(results,fullfile(outputFolder,'Timing.csv'));
    if r==1
        writetable(stages,fullfile(outputFolder,'Demand.csv'));
        writetable(steps,fullfile(outputFolder,'Trajectory.csv'));
        writetable(array2table(Q,'VariableNames',{'q1_N','q2_N','q3_N'}),fullfile(outputFolder,'Loads.csv'))
    end
end
end

function a=measure(policy,model,maps,Q,cfg,tol)
if strcmp(policy,'direct')
    t=tic; U=solve_states(model,Q(1:end-1,:),cfg); solveTime=toc(t);
    U=[U;U(1,:)];c=certificate(model,Q,U,cfg,tol); total=toc(t);
    a=struct('current',c,'queries',size(Q,1)-1,'online_seconds',total,'accepted',c.gate(2),...
        'query_seconds',solveTime,'residual_seconds',c.residual_seconds,'rainflow_seconds',c.rainflow_seconds,...
        'certificate_seconds',c.certificate_seconds,'prediction_seconds',0,'score_seconds',0,...
        'prediction',struct('factorizations',0),'selected_indices',1:size(Q,1)-1);
else
    a=run_policy(model,maps,Q,cfg,policy,tol);
end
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
        derivative=r'*step; elastic=step'*(model.K*step);alpha=1;
        for line=1:40
            trial=u+alpha*step;
            dv=alpha*step(model.contact);
            remainder=min(v+dv,0).^2-min(v,0).^2-2*min(v,0).*dv;
            compressed=active & (v+dv<0);
            remainder(compressed)=dv(compressed).^2;
            change=alpha*derivative+.5*(alpha^2*elastic+model.kc'*remainder);
            if change<=1e-4*alpha*derivative,break;end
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




