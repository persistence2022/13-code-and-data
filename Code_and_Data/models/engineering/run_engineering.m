function result=run_engineering(mode,study,outputRoot)
if nargin<1||isempty(mode),mode='compute';end
if nargin<2||isempty(study),study='all';end
root=fileparts(mfilename('fullpath'));
if nargin<3||isempty(outputRoot),outputRoot=fullfile(root,'computed_results');end
assert(ismember(mode,{'pilot','compute','timing','figures'}),'Unknown finite element mode.');
assert(ismember(study,{'all','raw','contact'}),'Unknown finite element study.');
if strcmp(study,'all'),studies={'raw','contact'};else,studies={study};end
addpath(fullfile(root,'utilities'));result=struct();
for k=1:numel(studies)
    name=studies{k};source=fullfile(root,'models',name);work=fullfile(outputRoot,name);if ~isfolder(work),mkdir(work);end
    files=[dir(fullfile(source,'*.m'));dir(fullfile(source,'*.json'));dir(fullfile(source,'*.py'))];
    for j=1:numel(files)
        input=fullfile(source,files(j).name);target=fullfile(work,files(j).name);
        if isfile(target),assert(strcmp(hash_file(input),hash_file(target)),'Source differs from the output copy. Use an empty output directory.');else,copyfile(input,target);end
    end
    addpath(work);clear run_engineering_study;
    if strcmp(mode,'compute')
        result.(name)=run_engineering_study('formal');
        if strcmp(name,'contact'),run_engineering_study('ablation');end
        run_engineering_study('mesh');export_engineering_json(work);
        if strcmp(name,'contact'),derive_engineering_evidence(work);end
    elseif strcmp(mode,'figures')
        assert(strcmp(name,'contact'),'Figures use the contact prediction study.');plot_engineering_figures(work);
    else
        result.(name)=run_engineering_study(mode);
    end
    rmpath(work);clear run_engineering_study;
end
end
function key=hash_file(path)
f=fopen(path,'r');assert(f>0);c=onCleanup(@()fclose(f));bytes=fread(f,Inf,'*uint8');md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);key=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
