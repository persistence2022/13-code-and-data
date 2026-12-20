function budget_replay(outdir)
here = fileparts(mfilename('fullpath'));
if nargin == 0, outdir = here; end
if ~isfolder(outdir), mkdir(outdir); end
data = fullfile(here,'..','..','Code_and_Data');
src = fullfile(data,'models','decision');
initialPath = path;
restorePath = onCleanup(@() path(initialPath));
addpath(src,fullfile(src,'dependencies'));
previousThreads = maxNumCompThreads(2);
restoreThreads = onCleanup(@() maxNumCompThreads(previousThreads));
inputs = fullfile(data,'model_data','decision');
cfg = jsondecode(fileread(fullfile(inputs,'algorithm.json')));
suite = jsondecode(fileread(fullfile(inputs,'study_inputs.json')));
policies = {'uniform','residual','goal'};
alphas = [0,0,cfg.selected_alpha];
rows = cell(72*3*33,1);
components = cell(size(rows));
cnt = 0;
for op = 1:numel(suite.groups)
    if iscell(suite.groups)
        g = suite.groups{op};
    else
        g = suite.groups(op);
    end
    model = g.operator;
    training = solve_ring_equilibrium(model,g.training_Q);
    maps = fit_maps(g.training_Q,training,cfg,ones(1,8));
    for p = 1:numel(g.paths)
        item = g.paths(p);
        Q = item.Q;
        n = size(Q,1)-1;
        assert(n==32 && isequal(Q(1,:),Q(end,:)));
        U0 = predict_map(maps,Q,'load_hinge');
        U0(end,:) = U0(1,:);
        for k = 1:3
            U = U0;
            selected = [];
            corrections = zeros(0,size(U0,2));
            previous = 0;
            for b = 0:n
                cur = current_certificate(model,Q,U,cfg);
                j = cur.selected_point(2);
                L = cur.bounds.hybrid_lower(:,2);
                H = cur.bounds.hybrid_upper(:,2);
                rl = cur.bounds.root_lower(:,2);
                rh = cur.bounds.root_upper(:,2);
                assert(all(L>=rl-1e-16) && all(H<=rh+1e-16));
                H(j) = 0;
                other = max(H);
                rivalLoss = 0;
                if other>0, rivalLoss = max(0,1-L(j)/other); end
                a = max(rl);
                z = max(rh);
                rootWidth = 0;
                rootLoss = 0;
                if z>0
                    rootWidth = 2*(z-a)/(z+a);
                    rootLoss = max(0,1-rl(j)/z);
                end
                cnt = cnt+1;
                common = 2*cur.width(2)/(2+cur.width(2));
                location = 0;
                if cur.Umax(2)>0
                    location = (cur.Lmax(2)-L(j))/cur.Umax(2);
                end
                assert(location>=0 && abs(cur.regret(2)-common-location)<1e-12);
                components{cnt} = struct('path_id',string(item.id),...
                    'policy',string(policies{k}),'queries',b,...
                    'm5_maximum_lower',cur.Lmax(2),'m5_maximum_upper',cur.Umax(2),...
                    'common',common,'location',location);
                rows{cnt} = struct('path_id',string(item.id),...
                    'policy',string(policies{k}),'queries',b,...
                    'chosen',previous,'point',j,'width',cur.width(2),...
                    'loss',cur.regret(2),'competing',rivalLoss,...
                    'rootwidth',rootWidth,'rootloss',rootLoss,...
                    'lower',L(j),'competitor',other,'predicted',max(cur.D(:,2)));
                if b==n, break; end
                previous = choose_query(cur,selected,policies{k},alphas(k),model,cfg);
                assert(~ismember(previous,selected));
                selected(end+1) = previous;
                corrections(end+1,:) = solve_ring_equilibrium(model,Q(previous,:))-U0(previous,:);
                if b==0
                    delta = repmat(corrections,n+1,1);
                else
                    [x,I] = sort(selected(:));
                    v = corrections(I,:);
                    delta = interp1([x-n;x;x+n],[v;v;v],(1:n+1)','linear');
                end
                U = U0+delta;
                U(end,:) = U(1,:);
            end
        end
    end
end
assert(cnt==numel(rows));
writetable(struct2table(vertcat(rows{:})),fullfile(outdir,'All_budgets.csv'));
writetable(struct2table(vertcat(components{:})),fullfile(outdir,'Location_components.csv'));
end
