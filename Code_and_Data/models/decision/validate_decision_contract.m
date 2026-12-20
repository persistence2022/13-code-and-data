function validate_decision_contract(dataRoot)
cfg=jsondecode(fileread(fullfile(dataRoot,'algorithm.json')));
assert(cfg.max_threads==2,'Decision contract requires two MATLAB computation threads.');
assert(cfg.path_endpoints==33,'Decision contract requires 33 endpoints.');
assert(isequal(cfg.demand_exponents(:)',[3 5]),'Decision contract requires demand exponents [3,5].');
assert(cfg.primary_exponent==5,'Decision contract requires exponent-five primary stopping.');
assert(cfg.solver_tolerance_N==1e-7,'Decision contract requires solver tolerance 1e-7 N.');
assert(isfield(cfg,'demand_width_tolerance')&&cfg.demand_width_tolerance==.1,'Decision contract requires relative demand-width threshold 0.10.');
assert(cfg.critical_regret_tolerance==.05,'Decision contract requires selection-regret threshold 0.05.');
assert(isequal(cfg.checkpoints(:)',0:32),'Decision contract requires every query checkpoint from zero through 32.');
suite=jsondecode(fileread(fullfile(dataRoot,'study_inputs.json')));
for i=1:numel(suite.groups)
 group=suite.groups(i);assert(isequal(size(group.training_Q),[27,3]),'Decision calibration requires 27 prescribed three-component load states.');
 for j=1:numel(group.paths),Q=group.paths(j).Q;assert(isequal(size(Q),[33,3])&&all(isfinite(Q),'all'),'Each decision path requires 33 finite three-component load states.');assert(isequal(Q(1,:),Q(end,:)),'The displacement-correction contract requires identical first and final loads.');end
end
end
