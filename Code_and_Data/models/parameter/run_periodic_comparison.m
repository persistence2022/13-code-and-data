function run_periodic_comparison(mode,root)
if nargin<1,mode='full';end
codeRoot=fileparts(mfilename('fullpath'));if nargin<2,root=codeRoot;end;addpath(fullfile(codeRoot,'code'));maxNumCompThreads(2);
inp=jsondecode(fileread(fullfile(root,'inputs','phase_amplitude_inputs.json')));out=fullfile(root,'results',['periodic_',mode]);if ~isfolder(out),mkdir(out);end
records=struct([]);validationMax=0;validationHistories=0;start=tic;
for oi=1:2
 model=inp.operators(oi);ph=inp.phase_degrees(:)';if strcmp(mode,'subset'),ph=[0,90,180,270];else,assert(strcmp(mode,'full'));end
 for pi=1:numel(ph)
  z=load(fullfile(root,'results','full',sprintf('%s_phase%03d.mat',model.operator_id,ph(pi))),'record');r=z.record;
  if strcmp(mode,'subset'),indices=[1,31,61];else,indices=1:numel(r.amplitude);end
  V=(model.K+diag(model.kc))\(model.B*r.Q');Dc=periodic_demands(V'*model.C',inp.reference_stress_MPa);
  na=numel(indices);Dp=zeros(384,2,na);ratio=zeros(na,2);Dmax=ratio;closedDmax=ratio;point=ratio;bolt=ratio;regret=ratio;controllerDisjoint=false(na,2);finiteRegret=ratio;phaseMax=0;count=0;
  for k=1:na
   ai=indices(k);a=r.amplitude(ai);S=r.U(:,:,ai)*model.C'+model.S0';Dp(:,:,k)=periodic_demands(S,inp.reference_stress_MPa);
   for mi=1:2
    [Dmax(k,mi),point(k,mi)]=max(Dp(:,mi,k));bolt(k,mi)=model.identity(point(k,mi),1);ratio(k,mi)=Dmax(k,mi)/r.Dmax(ai,mi);[closedDmax(k,mi),jc]=max(a^inp.exponents(mi)*Dc(:,mi));regret(k,mi)=max(0,1-Dp(jc,mi,k)/Dmax(k,mi));finiteRegret(k,mi)=r.closed_selected_regret(ai,mi);
    set1=find(r.D(:,mi,ai)>=r.Dmax(ai,mi)*(1-inp.tie_relative_tolerance));set2=find(Dp(:,mi,k)>=Dmax(k,mi)*(1-inp.tie_relative_tolerance));controllerDisjoint(k,mi)=isempty(intersect(set1,set2));
   end
   if strcmp(mode,'subset')||ismember(ai,[1,31,61])
    for j=1:384
     x=S(1:32,j);[~,imin]=min(x);xm=[x(imin:end);x(1:imin-1);x(imin)];dm=one_demand(xm,inp.reference_stress_MPa);dp=Dp(j,:,k);prev=one_demand([x;x(1)],inp.reference_stress_MPa);
     phaseMax=max(phaseMax,max(abs(dm-dp)./max(1,abs(dp))));
     for repeats=2:4
      dr=one_demand([repmat(x,repeats,1);x(1)],inp.reference_stress_MPa);phaseMax=max(phaseMax,max(abs(dr-prev-dp)./max(1,abs(dp))));prev=dr;
     end
     count=count+1;
    end
   end
  end
  assert(phaseMax<1e-10,'Periodic convention check failed.');validationMax=max(validationMax,phaseMax);validationHistories=validationHistories+count;
  rec=struct('operator_id',model.operator_id,'phase_degrees',ph(pi),'amplitude',r.amplitude(indices),'periodic_D',Dp,'periodic_Dmax',Dmax,'finite_Dmax',r.Dmax(indices,:),'periodic_to_finite_ratio',ratio,'periodic_closed_Dmax',closedDmax,'periodic_point',point,'periodic_bolt',bolt,'finite_point',r.point(indices,:),'finite_bolt',r.bolt(indices,:),'periodic_closed_selected_regret',regret,'finite_closed_selected_regret',finiteRegret,'controller_sets_disjoint',controllerDisjoint,'validation_max_scaled_error',phaseMax,'validated_histories',count);
  save(fullfile(out,sprintf('%s_phase%03d.mat',model.operator_id,ph(pi))),'rec','-v7');small=rmfield(rec,'periodic_D');if isempty(records),records=small;else,records(end+1)=small;end 
  fprintf('Periodic %s phase %g: %d cells, convention error %.3g\n',model.operator_id,ph(pi),na,phaseMax);
 end
end
writejson(fullfile(out,'periodic_comparison.json'),struct('analysis_role','Result-informed secondary analysis; finite-history main results retained','definition','Rotate each 32-state material cycle to its first global maximum and append the first value; standard full/residual-half rainflow','independent_convention_checks','Global-minimum rotation; original-start two-, three-, and four-cycle demand increments','records',records));
writejson(fullfile(root,'checks',['periodic_',mode,'_verification.json']),struct('validated_histories',validationHistories,'maximum_scaled_difference',validationMax,'elapsed_seconds',toc(start),'status','PASS'));
end
function D=periodic_demands(S,scale)
D=zeros(size(S,2),2);for j=1:size(S,2),x=S(1:end-1,j);[~,i]=max(x);D(j,:)=one_demand([x(i:end);x(1:i-1);x(i)],scale);end
end
function d=one_demand(x,scale)
if max(x)==min(x),d=[0,0];else,rf=rainflow(x);d=sum(rf(:,1).*(rf(:,2)/scale).^[3,5],1);end
end
function writejson(path,obj)
f=fopen(path,'w');fwrite(f,jsonencode(obj,PrettyPrint=true));fclose(f);
end
