function out=run_assessment(mode,out)
here=fileparts(mfilename('fullpath')); ext=fullfile(here,'Extensions');
if nargin<1, mode='verify';end
if nargin<2, out=tempname;end
mode=validatestring(mode,{'verify','figures','recompute','scale'});
if ~isfolder(out), mkdir(out);end
saved=path; cleanup=onCleanup(@()path(saved));
addpath(ext,fullfile(ext,'Budgets'),fullfile(ext,'Exchange'),fullfile(ext,'Scale'));
inputs=ext;
if strcmp(mode,'recompute')
 py=getenv('RESEARCH_PYTHON');if isempty(py),py='python';end
 inputs=out;
 budget_replay(fullfile(out,'Budgets'))
 system_py(py,fullfile(ext,'Budgets','analyze.py'),fullfile(out,'Budgets'))
 exchange_test(fullfile(out,'Exchange','Derived'))
 system_py(py,fullfile(ext,'Mesh','mesh_probe.py'),fullfile(out,'Mesh'))
end
if any(strcmp(mode,{'scale','recompute'}))
 p=fullfile(out,'Scale');
 run_scale(fullfile(p,'pilot'),'pilot');
 dirs={'results','path_B','path_C'};
 for i=1:3,run_scale(fullfile(p,dirs{i}),'study',i);end
 scale_summary(p);
 if strcmp(mode,'scale'),return;end
end
if ~strcmp(mode,'figures')
 b=readtable(fullfile(inputs,'Budgets','Budget_summary.csv'),'TextType','string');
 k=b.test=="hybrid"&b.w==.1&b.r==.05;
 assert(isequal(sort(b.total(k)),[1474;1720;2029]));
 assert(b.total(b.test=="global_same_order"&b.w==.1&b.r==.05&b.policy=="goal")==2170);
 t=readtable(fullfile(inputs,'Exchange','Derived','Exchange_cases.csv'),'TextType','string');
 assert(height(t)==176 && nnz(t.transfer=="opposite"&t.width<=.1&t.actual_loss>1e-4)==15);
 m=readtable(fullfile(inputs,'Mesh','Mesh_Summary.csv'),'TextType','string');
 assert(numel(unique(m.nx))==17 && max(m.equilibrium_inf_N)<1e-7)
 c=readtable(fullfile(inputs,'Scale','Combined.csv'),'TextType','string');
 assert(isequal(c.queries,[192;192;183;183]))
end
if any(strcmp(mode,{'figures','recompute'}))
 plot_assessment(fullfile(out,'Figures'),"all",inputs)
end
end
function system_py(py,script,folder)
assert(~any(contains({py,script,folder},'"')))
[status,msg]=system(sprintf('"%s" -B -X utf8 "%s" "%s"',py,script,folder));
assert(status==0,'%s',msg);
end
