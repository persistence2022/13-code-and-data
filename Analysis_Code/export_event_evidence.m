function export_event_evidence(resultsRoot,outputRoot)
packageRoot=fileparts(fileparts(mfilename('fullpath')));
if nargin<1 || isempty(resultsRoot),resultsRoot=fullfile(packageRoot,'Code_and_Data','reference_data','mechanism','results');end
if nargin<2 || isempty(outputRoot),outputRoot=fullfile(packageRoot,'Data');end
base=resultsRoot;
out=outputRoot;if ~exist(out,'dir'),mkdir(out);end
files=dir(fullfile(base,'*.mat'));families=cell(numel(files),1);tracks={};checks={};
for i=1:numel(files)
 loaded=load(fullfile(base,files(i).name),'result');r=loaded.result;
 id=r.case_info.case_id;
 f=struct('case_id',id,'case_info',r.case_info,'contact_intervals',numel(r.contact.events)-1,'material_counting_cells',r.rainflow_diagnostics.material_rainflow_cells,'counting_cuts',r.rainflow_diagnostics.adaptive_comparison_splits,'constant_comparison_ties',r.rainflow_diagnostics.exact_constant_comparison_ties,'first_release',r.first_release,'release_node',r.first_release_node,'release_time_index',r.first_release_time_index,'strict_events_m3',r.strict_identity_events{1},'strict_events_m5',r.strict_identity_events{2},'options',r.options,'contact_coverage_gap',r.contact.maximum_coverage_gap,'zero_width_mask_candidates',r.contact.zero_width_mask_candidates);
 families{i}=f;
 for k=1:2
  env=r.envelopes{k};ties=r.envelope_diagnostics{k}.persistent_cell_tie_sets;
  for z=1:size(env,1)
   tr=struct('case_id',id,'m',r.options.exponents(k),'left',env(z,1),'right',env(z,2),'representative',env(z,3),'numerical_controlling_set',ties{z},'source_envelope_interval',z);
   tracks{end+1}=tr;
  end
  checks{end+1}=struct('case_id',id,'m',r.options.exponents(k),'numerical_coefficient_coincidences',r.envelope_diagnostics{k}.numerically_identical_comparisons,'near_stationary_candidates',r.envelope_diagnostics{k}.near_zero_stationary_root_candidates,'polynomial_backsubstitution',r.envelope_diagnostics{k}.maximum_scaled_polynomial_backsubstitution,'envelope_tie_roots',r.envelope_diagnostics{k}.envelope_tie_roots);
 end
end
writejson(fullfile(out,'S2_Family_Events.json'),families);
writejson(fullfile(out,'S2_Controlling_Sets.json'),tracks);
writejson(fullfile(out,'S2_Envelope_Root_Diagnostics.json'),checks);
end
function writejson(path,value)
fid=fopen(path,'w');assert(fid>=0);closefile=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(value,'PrettyPrint',true),'char');
end

