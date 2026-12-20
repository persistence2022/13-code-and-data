function reproduce_figures(outputRoot,group)
here=fileparts(mfilename('fullpath'));
if nargin<1||isempty(outputRoot),outputRoot=fullfile(fileparts(here),'reproduced_figures');end
if nargin<2,group='all';end
spec=jsondecode(fileread(fullfile(here,'Dependencies.json')));
for k=1:numel(spec.input_files),assert(isfile(fullfile(here,spec.input_files{k})),spec.input_files{k});end
for k=1:numel(spec.source_files),assert(isfile(fullfile(here,spec.source_files{k})),spec.source_files{k});end
assert(ismember(group,{'all','certificate','mechanism','parameter','decision','engineering','continuum','assessment','check'}),'Unknown group');
if strcmp(group,'check'),fprintf('All plotting inputs and source files are present.\n');return;end
assert(~isfolder(outputRoot),'Choose a new output directory to preserve existing figures.');
mkdir(outputRoot);previousPath=path;previousThreads=maxNumCompThreads;
cleanup=onCleanup(@()restore_environment(previousPath,previousThreads));
maxNumCompThreads(2);
if ismember(group,{'all','certificate'})
    addpath(fullfile(here,'source','certificate'));
    dest=fullfile(outputRoot,'certificate');mkdir(dest);
    reset(groot);plot_bound_dominance(fullfile(here,'data','certificate'),dest);
end
if ismember(group,{'all','mechanism'})
    addpath(fullfile(here,'source','mechanism'));
    dest=fullfile(outputRoot,'mechanism');mkdir(dest);
    reset(groot);plot_mechanism_figures(fullfile(here,'..','Code_and_Data','reference_data','mechanism'),dest);
end
if ismember(group,{'all','parameter'})
    addpath(fullfile(here,'source','parameter'));
    dest=fullfile(outputRoot,'parameter');mkdir(dest);
    reset(groot);plot_phase_maps(fullfile(here,'..','Code_and_Data','reference_data','parameter','figures'),dest);
    reset(groot);plot_periodic_comparison(fullfile(here,'..','Code_and_Data','reference_data','parameter','figures'),dest);
end
if ismember(group,{'all','decision'})
    addpath(fullfile(here,'source','decision'));
    dest=fullfile(outputRoot,'decision');mkdir(dest);
    reset(groot);plot_decision_figures(fullfile(here,'..','Code_and_Data','reference_data','decision'),dest);
    reset(groot);plot_certificate_sensitivity(fullfile(here,'..','Code_and_Data','reference_data','decision'),fullfile(dest,'figures'));
    reset(groot);plot_computation_performance(fullfile(here,'..','Code_and_Data','reference_data','decision'),fullfile(dest,'figures'));
end
if ismember(group,{'all','continuum'})
    addpath(fullfile(here,'source','continuum'));
    dest=fullfile(outputRoot,'continuum');mkdir(dest);
    reset(groot);plot_continuum_figures(fullfile(here,'..','Code_and_Data','reference_data','continuum'),dest);
    reset(groot);plot_continuum_extensions(fullfile(here,'..','Code_and_Data','reference_data','continuum'),fullfile(dest,'figures'));
    reset(groot);plot_mesh_refinement(fullfile(here,'..','Code_and_Data','reference_data','continuum'),fullfile(dest,'figures'));
end
if ismember(group,{'all','engineering'})
    model=fullfile(here,'..','Code_and_Data','models','engineering');
    data=fullfile(here,'..','Code_and_Data','reference_data','engineering','contact','results');
    addpath(fullfile(model,'models','contact'),fullfile(model,'utilities'));
    dest=fullfile(outputRoot,'engineering','contact');mkdir(dest);mkdir(fullfile(dest,'results'));
    copyfile(fullfile(model,'models','contact','engineering_protocol.json'),fullfile(dest,'engineering_protocol.json'));
    inputs={'policy_metrics.csv','ablation_metrics.csv','mesh_material_demands.csv','mesh_controller_retention.csv','stopping_mechanism.csv','finite_element_operators.mat','timing_metrics.csv','setup_costs.json'};
    families={'phase_coupled','harmonic_mixture','biased_cycle'};
    for k=1:numel(families)
        inputs{end+1}=sprintf('history_%s_129.mat',families{k});
        inputs{end+1}=sprintf('policy_%s_129_2_goal.json',families{k});
    end
    for k=1:numel(inputs),copyfile(fullfile(data,inputs{k}),fullfile(dest,'results',inputs{k}));end
    reset(groot);plot_engineering_figures(dest);
end
if ismember(group,{'all','assessment'})
    addpath(fullfile(here,'..','Extensions'));
    plot_assessment(fullfile(outputRoot,'assessment'),"all");
end
end
function restore_environment(previousPath,previousThreads)
path(previousPath);maxNumCompThreads(previousThreads);
end
