function run_parameter_model(dataRoot,out,cacheKey,referenceRoot)
here=fileparts(mfilename('fullpath'));addpath(here,fullfile(here,'code'));maxNumCompThreads(2);
for name={'inputs','checks','samples','figures','results'},p=fullfile(out,name{1});if ~isfolder(p),mkdir(p);end;end
copyfile(fullfile(dataRoot,'phase_amplitude_inputs.json'),fullfile(out,'inputs','phase_amplitude_inputs.json'));
copyfile(fullfile(referenceRoot,'figures','local_interval_example.json'),fullfile(out,'figures','local_interval_example.json'));
run_phase_amplitude('full',out);export_phase_checks('full',out);prepare_phase_figures(out);
run_periodic_comparison('full',out);export_periodic_checks(out);
count=0;maximum=0;filesCompared=0;
for folder={'full','periodic_full'}
 files=dir(fullfile(referenceRoot,'results',folder{1},'*_phase*.mat'));
 for k=1:numel(files)
  expected=load(fullfile(files(k).folder,files(k).name));actual=load(fullfile(out,'results',folder{1},files(k).name));
  [n,d]=compare_values(expected,actual);count=count+n;maximum=max(maximum,d);filesCompared=filesCompared+1;
 end
end
value=struct('compared_numeric_values',count,'maximum_scaled_difference',maximum,'compared_array_files',filesCompared,'cache_key',cacheKey);
fid=fopen(fullfile(out,'array_comparison.json'),'w');fwrite(fid,jsonencode(value));fclose(fid);
end
function [n,d]=compare_values(a,b)
n=0;d=0;
if isstruct(a)
 names=fieldnames(a);for i=1:numel(a),for k=1:numel(names),name=names{k};if ismember(name,{'seconds','cache_key'}),continue;end;[ni,di]=compare_values(a(i).(name),b(i).(name));n=n+ni;d=max(d,di);end;end
elseif isnumeric(a)||islogical(a)
 assert(isequal(size(a),size(b)));assert(isequaln(a,b),'Parameter scientific array differs from its reference.');n=numel(a);
else,assert(isequaln(a,b));end
end
