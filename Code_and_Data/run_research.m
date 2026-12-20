function result=run_research(mode,module)
root=fileparts(mfilename('fullpath'));cfg=jsondecode(fileread(fullfile(root,'research_config.json')));
if nargin<1||isempty(mode),mode=cfg.default_mode;end
if nargin<2||isempty(module),module='all';end
assert(ismember(mode,{'verify','compute','reproduce','figures','fe_compute','fe_inputs'}),'Unknown mode.');
assert(ismember(module,{'all','decision','mechanism','parameter','engineering','continuum'}),'Unknown scientific module.');
python=getenv('RESEARCH_PYTHON');if isempty(python),python=cfg.executables.python;end
matlabExecutable=getenv('RESEARCH_MATLAB');if isempty(matlabExecutable),matlabExecutable=cfg.executables.matlab;end
if isempty(matlabExecutable),if ispc,matlabExecutable=fullfile(matlabroot,'bin','matlab.exe');else,matlabExecutable=fullfile(matlabroot,'bin','matlab');end;end
out=getenv('RESEARCH_OUTPUT_ROOT');if isempty(out),out=fullfile(root,cfg.output_directory);end;if ~isfolder(out),mkdir(out);end
summary=[tempname(out),'.json'];args={python,'-X','utf8',fullfile(root,'scripts','research.py'),'--root',root,'--mode',mode,'--module',module,'--matlab',matlabExecutable,'--output',out,'--summary',summary};
command=strjoin(cellfun(@quote_argument,args,UniformOutput=false),' ');status=system(command,'-echo');
if isfile(summary),result=jsondecode(fileread(summary));else,result=struct('completed',false);end
assert(status==0,'Research computation stopped. Inspect the output directory.');
end
function text=quote_argument(value)
value=char(value);assert(~contains(value,'"')&&~contains(value,newline),'Unsupported command argument.');text=['"',value,'"'];
end
