function run_phase_amplitude(mode,root)
if nargin<1,mode='full';end
codeRoot=fileparts(mfilename('fullpath'));if nargin<2,root=codeRoot;end;addpath(fullfile(codeRoot,'code'));maxNumCompThreads(2);
study=jsondecode(fileread(fullfile(root,'inputs','phase_amplitude_inputs.json')));
if strcmp(mode,'subset'),phases=[0,90,180,270];amplitudes=[.4,.8,1.2];else,assert(strcmp(mode,'full'));phases=study.phase_degrees(:)';amplitudes=study.amplitude(:)';end
out=fullfile(root,'results',mode);if ~isfolder(out),mkdir(out);end
started=tic; records=struct([]);
cacheKey=sha256([fileread(fullfile(root,'inputs','phase_amplitude_inputs.json')),fileread([mfilename('fullpath'),'.m']),fileread(fullfile(codeRoot,'code','solve_ring_equilibrium.m')),fileread(fullfile(codeRoot,'code','count_current_demand.m')),mode]);
for oi=1:numel(study.operators)
 model=study.operators(oi);t=study.time(:);scale=study.reference_stress_MPa;
 for phaseIndex=1:numel(phases)
  phi=phases(phaseIndex);target=fullfile(out,sprintf('%s_phase%03d.mat',model.operator_id,phi));
  useCache=false;if isfile(target),loaded=load(target,'record');useCache=isfield(loaded.record,'cache_key')&&strcmp(loaded.record.cache_key,cacheKey);end
  if useCache,record=loaded.record;fprintf('Reuse %s phase %g\n',model.operator_id,phi);else
   circlePi=acos(-1);Q=[80000+24000*cos(2*circlePi*t),135000*sin(2*circlePi*t),110000*sin(4*circlePi*t+deg2rad(phi))];Q(end,:)=Q(1,:);
   Uclosed=(model.K+diag(model.kc))\(model.B*Q');Dclosed=count_current_demand(Uclosed'*model.C',scale);
   valid=Uclosed>0;ratio=model.gap./Uclosed;ratio(~valid)=Inf;firstRelease=min(ratio,[],'all');
   na=numel(amplitudes);U=zeros(33,8,na);D=zeros(384,2,na);closedDmax=zeros(na,2);Dmax=zeros(na,2);point=zeros(na,2);bolt=zeros(na,2);closedRegret=zeros(na,2);tieCount=zeros(na,2);gapFraction=zeros(na,1);maxRelease=zeros(na,1);competitionGap=zeros(na,2);exponentDisjoint=false(na,1);maxResidual=0;
   ticphase=tic;
   for ai=1:na
    a=amplitudes(ai);[U(:,:,ai),stats]=solve_ring_equilibrium(model,a*Q);maxResidual=max(maxResidual,stats.max_residual_N);
    S=U(:,:,ai)*model.C'+model.S0';D(:,:,ai)=count_current_demand(S,scale);
    gaps=U(1:32,:,ai)-model.gap';released=gaps>1e-10;gapFraction(ai)=nnz(released)/numel(released);maxRelease(ai)=max(sum(released,2));
    sets=cell(2,1);
    for mi=1:2
     current=D(:,mi,ai);[Dmax(ai,mi),point(ai,mi)]=max(current);bolt(ai,mi)=model.identity(point(ai,mi),1);
     closed=a^study.exponents(mi)*Dclosed(:,mi);[closedDmax(ai,mi),jc]=max(closed);closedRegret(ai,mi)=1-current(jc)/Dmax(ai,mi);
     sets{mi}=find(current>=Dmax(ai,mi)*(1-study.tie_relative_tolerance));tieCount(ai,mi)=numel(sets{mi});
     ordered=sort(current,'descend');competitionGap(ai,mi)=(ordered(1)-ordered(2))/ordered(1);
    end
    exponentDisjoint(ai)=isempty(intersect(sets{1},sets{2}));
   end
   record=struct('operator_id',model.operator_id,'phase_degrees',phi,'amplitude',amplitudes,'Q',Q,'U',U,'D',D,'Dclosed_unit',Dclosed,'Dmax',Dmax,'closed_Dmax',closedDmax,'point',point,'bolt',bolt,'closed_selected_regret',closedRegret,'tie_count',tieCount,'released_fraction',gapFraction,'maximum_released_channels',maxRelease,'competition_gap',competitionGap,'exponent_controlling_sets_disjoint',exponentDisjoint,'first_release',firstRelease,'maximum_residual_N',maxResidual,'seconds',toc(ticphase));
   record.cache_key=cacheKey;temporary=[tempname(out),'.mat'];save(temporary,'record','-v7');movefile(temporary,target,'f');fprintf('%s phase %3g: %d amplitudes, %.2fs, residual %.3g N\n',model.operator_id,phi,na,record.seconds,maxResidual);
  end
  small=rmfield(record,{'Q','U','D','Dclosed_unit','cache_key'});if isempty(records),records=small;else,records(end+1)=small;end 
 end
end
function h=sha256(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(uint8(unicode2native(s,'UTF-8')));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
data=struct('kind','Exploratory sampled phase-amplitude map','exponents',study.exponents,'reference_stress_MPa',study.reference_stress_MPa,'phase_degrees',phases,'amplitude',amplitudes,'time_unique_count',32,'stored_endpoints',33,'material_points',384,'records',records);
fid=fopen(fullfile(out,'phase_amplitude_map.json'),'w');fwrite(fid,jsonencode(data,PrettyPrint=true));fclose(fid);
receipt=struct('mode',mode,'elapsed_seconds',toc(started),'new_or_cached_cells',numel(records)*numel(amplitudes),'states_including_duplicate_endpoint',numel(records)*numel(amplitudes)*33,'maximum_residual_N',max([records.maximum_residual_N]));
fid=fopen(fullfile(root,'checks',[mode,'_execution.json']),'w');fwrite(fid,jsonencode(receipt,PrettyPrint=true));fclose(fid);
end
