function report = benchmark_rainflow(codeRoot, outputRoot, varargin)







here=fileparts(mfilename('fullpath')); workspace=canonical(fileparts(here));
if nargin<1||isempty(codeRoot),codeRoot=fullfile(workspace,'Code_and_Data');end
if nargin<2||isempty(outputRoot),outputRoot=fullfile(workspace,'Benchmark_Output');end
args=inputParser;addParameter(args,'Smoke',false,@(x)islogical(x)&&isscalar(x));parse(args,varargin{:});smoke=args.Results.Smoke;
codeRoot=canonical(codeRoot);outputRoot=canonical(outputRoot);
assert(within(outputRoot,workspace),'Output must lie in the workspace containing Analysis_Code.');
assert(~within(outputRoot,codeRoot),'Output must be outside Code_and_Data.');
if ~isfolder(outputRoot),mkdir(outputRoot);end
work=canonical(tempname(outputRoot));assert(within(work,outputRoot));mkdir(work);
source=fullfile(codeRoot,'models','decision');assert(isfolder(source));
short=fullfile(work,'short');public=fullfile(work,'public');
copyfile(source,short);copyfile(source,public);
target=fullfile(public,'count_current_demand.m');original=fileread(target);
assert(count(original,'rainflow_short(')==1,'Expected a single demand-counting call.');
modified=strrep(original,'rainflow_short(','rainflow(');
fid=fopen(target,'w','n','UTF-8');assert(fid>0);fwrite(fid,modified,'char');fclose(fid);
assert(strcmp(strrep(fileread(target),'rainflow(','rainflow_short('),original));
inventory=dir(fullfile(source,'**','*.m'));same=0;
for k=1:numel(inventory)
    p=fullfile(inventory(k).folder,inventory(k).name);rel=extractAfter(p,[source,filesep]);
    assert(strcmp(filehash(p),filehash(fullfile(short,rel))));
    if ~strcmp(rel,'count_current_demand.m'),assert(strcmp(filehash(p),filehash(fullfile(public,rel))));same=same+1;end
end
suite=jsondecode(fileread(fullfile(codeRoot,'model_data','decision','study_inputs.json')));
cfg=jsondecode(fileread(fullfile(codeRoot,'model_data','decision','algorithm.json')));
oldPath=path;oldThreads=maxNumCompThreads;restore=onCleanup(@()restore_environment(oldPath,oldThreads));
maxNumCompThreads(2);assert(maxNumCompThreads==2);
addpath(short,fullfile(short,'dependencies'),'-begin');clear_model_functions;
validate_decision_contract(fullfile(codeRoot,'model_data','decision'));
assert(numel(suite.groups)==6&&all(arrayfun(@(g)numel(g.paths)==12,suite.groups)));
if smoke,ng=1;np=1;pairs=1;mode='smoke';else,ng=6;np=12;pairs=3;mode='full';end
trained=cell(ng,1);training=struct([]);
for gi=1:ng
    g=suite.groups(gi);tt=tic;U=solve_ring_equilibrium(g.operator,g.training_Q);solveSeconds=toc(tt);
    tt=tic;trained{gi}=fit_maps(g.training_Q,U,cfg,ones(1,8));fitSeconds=toc(tt);
    row=struct('operator_id',g.operator.operator_id,'calibration_states',size(g.training_Q,1), ...
        'calibration_seconds_excluded',solveSeconds,'fit_seconds_excluded',fitSeconds,'lambda',trained{gi}.lambda);
    training=[training,row];
end
rmpath(short,fullfile(short,'dependencies'));
orders={'public','short','short','public','public','short'};orders=orders(1:2*pairs);
policies={'uniform','residual','goal'};alphas=[0,0,cfg.selected_alpha];rows=struct([]);totals=struct([]);equalPairs=0;
for ri=1:numel(orders)
    name=orders{ri};models=fullfile(work,name);addpath(models,fullfile(models,'dependencies'),'-begin');clear_model_functions;
    assert(strcmp(canonical(which('count_current_demand')),canonical(fullfile(models,'count_current_demand.m'))));
    g=suite.groups(1);warm=run_deployable_policy(g.operator,trained{1},g.paths(1).Q,cfg,'goal',cfg.selected_alpha);
    warmup=warm.online_seconds;answers=cell(ng*np*3,1);sweepRows=struct([]);ix=0;
    for gi=1:ng
        g=suite.groups(gi);
        for pi=1:np
            q=g.paths(pi);
            for ki=1:3
                answ=run_deployable_policy(g.operator,trained{gi},q.Q,cfg,policies{ki},alphas(ki));ix=ix+1;answers{ix}=answ;
                row=struct('order',ri,'pair',ceil(ri/2),'implementation',name, ...
                    'path_id',q.id,'operator_id',g.operator.operator_id,'policy',policies{ki}, ...
                    'queries',answ.queries,'online_seconds',answ.online_seconds, ...
                    'rainflow_seconds',answ.rainflow_seconds,'certificate_seconds',answ.certificate_seconds, ...
                    'residual_seconds',answ.residual_seconds,'query_seconds',answ.query_seconds, ...
                    'score_seconds',answ.score_seconds,'interpolation_seconds',answ.interpolation_seconds);
                sweepRows=[sweepRows,row];
            end
        end
    end
    total=struct('order',ri,'pair',ceil(ri/2),'implementation',name,'path_policy_count',ix, ...
        'warmup_seconds_excluded',warmup,'sum_policy_online_seconds',sum([sweepRows.online_seconds]), ...
        'rainflow_seconds',sum([sweepRows.rainflow_seconds]),'certificate_seconds',sum([sweepRows.certificate_seconds]));
    rows=[rows,sweepRows];totals=[totals,total];
    fprintf('%s pair %d: %d policy runs, %.6f online seconds\n',name,ceil(ri/2),ix,total.sum_policy_online_seconds);

    for j=1:numel(answers),answers{j}=without_times(answers{j});end
    if mod(ri,2)==1,firstAnswers=answers;
    else
        assert(isequaln(firstAnswers,answers),'Scientific outputs differ in pair %d.',ceil(ri/2));
        equalPairs=equalPairs+1;clear firstAnswers;
    end
    clear answers;rmpath(models,fullfile(models,'dependencies'));
end
ratios=zeros(pairs,1);
for k=1:pairs
    a=totals([totals.pair]==k);ratios(k)=a(strcmp({a.implementation},'public')).sum_policy_online_seconds/a(strcmp({a.implementation},'short')).sum_policy_online_seconds;
end
assert(numel(rows)==2*pairs*ng*np*3);
report=struct('status','PASS','mode',mode,'full_cohort',~smoke,'operators',ng, ...
    'paths',ng*np,'policies',{policies},'pairs',pairs,'threads',2,'order',{orders}, ...
    'calibration_states_excluded',sum([training.calibration_states]), ...
    'training_and_fitting_excluded',true,'warmups_excluded',true,'file_operations_excluded',true, ...
    'total_path_policy_runs',numel(rows),'scientifically_equal_pairs',equalPairs, ...
    'online_time_definition','Sum of run_deployable_policy.online_seconds over the prescribed cohort', ...
    'public_over_short_ratios',ratios,'median_paired_ratio',median(ratios), ...
    'training',training,'totals',totals,'output_directory',work, ...
    'unchanged_model_files_per_copy',same,'single_modified_file','public/count_current_demand.m', ...
    'source_count_current_demand_sha256',filehash(fullfile(source,'count_current_demand.m')), ...
    'public_count_current_demand_sha256',filehash(target), ...
    'rainflow_short_sha256',filehash(fullfile(source,'rainflow_short.m')), ...
    'study_inputs_sha256',filehash(fullfile(codeRoot,'model_data','decision','study_inputs.json')), ...
    'algorithm_sha256',filehash(fullfile(codeRoot,'model_data','decision','algorithm.json')));
writetable(struct2table(rows),fullfile(work,'policy_timings.csv'));
writetable(struct2table(totals),fullfile(work,'paired_timings.csv'));
writetable(struct2table(training),fullfile(work,'calibration_costs.csv'));
writejson(fullfile(work,'benchmark_summary.json'),report);
disp(report);
end
function v=without_times(v)
if isstruct(v)
    names=fieldnames(v);timed=names(endsWith(names,'_seconds'));if ~isempty(timed),v=rmfield(v,timed);end
    names=fieldnames(v);for k=1:numel(v),for j=1:numel(names),v(k).(names{j})=without_times(v(k).(names{j}));end,end
elseif iscell(v),for k=1:numel(v),v{k}=without_times(v{k});end
end
end
function clear_model_functions
clear count_current_demand rainflow_short current_certificate run_deployable_policy choose_query solve_ring_equilibrium fit_maps predict_map ring_residual_bounds certify_rainflow_intervals certify_global_demands;
end
function restore_environment(oldPath,oldThreads),path(oldPath);maxNumCompThreads(oldThreads);end
function s=canonical(s),s=char(java.io.File(char(s)).getCanonicalPath());end
function yes=within(p,r),yes=strcmpi(p,r)||startsWith(lower(p),[lower(r),filesep]);end
function h=filehash(p)
f=fopen(p,'rb');assert(f>0);c=onCleanup(@()fclose(f));bytes=fread(f,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writejson(p,v)
f=fopen(p,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));
fwrite(f,jsonencode(v,'PrettyPrint',true),'char');
end
