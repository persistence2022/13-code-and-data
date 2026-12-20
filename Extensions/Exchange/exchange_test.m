function [cases,summary] = exchange_test(out)
here = fileparts(mfilename('fullpath'));
if nargin==0, out=fullfile(here,'Derived'); end
root=fullfile(here,'..','..','Code_and_Data');
oldPath=path; restore=onCleanup(@()path(oldPath));
addpath(fullfile(root,'models','decision'),fullfile(root,'models','decision','dependencies'));
ops=jsondecode(fileread(fullfile(root,'model_data','mechanism','operators.json')));
suite=jsondecode(fileread(fullfile(root,'model_data','mechanism','cases.json')));
cfg=jsondecode(fileread(fullfile(root,'model_data','decision','algorithm.json')));
info=suite.cases(strcmp({suite.cases.case_id},'O4_P10'));
assert(isscalar(info) && info.preload_factor==1 && info.operator_index==4);
op=ops.groups(info.operator_index).operator;
Q=info.Q; sigma=cfg.demand_reference_MPa;
assert(isequal(size(Q),[33 3]) && size(op.C,1)==384)
source=jsondecode(fileread(fullfile(root,'reference_data','mechanism','cases','O4_P10.json')));
d=[reshape([1;2;5]*10.^(-7:-4),1,[]),.001,.002,.004];
families=["opposite","same","matched_same"];
multipliers=[-2 2 4];
lossLimit=[.05 .0001];
rows=cell(176,1); n=0;
slopes=cell(2,1);
matches=cell(56,1); pair=0;
for k=1:2
    m=2*k+1;
    event=source.strict_roots([source.strict_roots.m]==m);
    assert(isscalar(event) && event.point_left==129 && event.point_right==177);
    a0=event.amplitude;
    assert(a0-.008 > event.interval(1) && a0+.008 < event.interval(2))
    ab=bisectExchange(op,Q,m,sigma,a0);
    assert(abs(ab-a0)<1e-11)
    [slopes{k},active]=localSlope(event,op,Q,m,sigma);
    coeff=slopes{k}.loss_slope;
    for dist=d
        for side=[-1,1]
            a=a0+side*dist;
            [U,eq]=solve_ring_equilibrium(op,a*Q);
            assert(isequal(U<op.gap',active))
            S=U*op.C'+op.S0';
            ref=referenceDemand(S,m,sigma);
            efficient=count_current_demand(S,sigma);
            [sorted,order]=sort(ref,'descend');
            [peak,trueSite]=max(ref);
            assert(ismember(trueSite,[129 177]))
            countDiff=max(abs(ref-efficient(:,k)))/peak;
            assert(countDiff<1e-11)
            for j=1:3
                if j==3 && dist>.002, continue; end
                b=a0+side*dist*multipliers(j);
                [Ud,eqd]=solve_ring_equilibrium(op,b*Q);
                assert(isequal(Ud<op.gap',active))
                cert=current_certificate(op,a*Q,Ud,cfg);
                pred=cert.selected_point(k); predPeak=max(cert.D(:,k));
                L=cert.bounds.hybrid_lower(:,k); H=cert.bounds.hybrid_upper(:,k);
                maxE=max(abs(cert.S-S)-cert.E,[],'all');
                assert(maxE<=cfg.numeric_guard_MPa && all(ref>=L-1e-12*peak) && all(ref<=H+1e-12*peak));
                others=H; others(pred)=0; v=max(others);
                rComp=0; if v>0, rComp=max(0,1-L(pred)/v); end
                w=cert.width(k); r=cert.regret(k);
                rObs=1-ref(pred)/peak;
                magnitude=2*w/(2+w);
                excess=(max(L)-L(pred))/max(H);
                assert(abs(magnitude+excess-r)<1e-12);
                assert(rObs<=rComp+1e-12 && rComp<=r+1e-12)
                if j==1
                    opposite=cert;
                    oppositeLoss=rObs;
                elseif j==3
                    pair=pair+1;
                    diffR=max(vecnorm(opposite.R+cert.R,2,2));
                    diffS=max(abs((opposite.S-S)+(cert.S-S)),[],'all');
                    assert(diffR<1e-8 && diffS<1e-10);
                    matches{pair}=struct('exponent',m,'offset',dist,'side',side,...
                        'distance',3*dist,'target_amplitude',a,'target_site',trueSite,...
                        'opposite_site',opposite.selected_point(k),'same_site',pred,...
                        'opposite_loss',oppositeLoss,'same_loss',rObs,...
                        'opposite_width',opposite.width(k),'same_width',w,...
                        'max_residual_sum_N',diffR,'max_stress_error_sum_MPa',diffS);
                end
                linearLoss=coeff*dist*(j==1);
                n=n+1;
                rows{n}=struct('exponent',m,'exchange',a0,'offset',dist,'side',side,...
                    'transfer',families(j),'target_amplitude',a,'donor_amplitude',b,...
                    'target_site',trueSite,'runner_up',order(2),'selected_site',pred,...
                    'target_peak',peak,'selected_demand',ref(pred),'predicted_peak',predPeak,...
                    'margin',1-sorted(2)/peak,'peak_relative_error',abs(predPeak/peak-1),...
                    'width',w,'loss',r,'competitor_loss',rComp,'actual_loss',rObs,...
                    'linear_loss',linearLoss,'absolute_remainder',abs(linearLoss-rObs),...
                    'amplitude_component',magnitude,'selection_component',excess,...
                    'max_lower',max(L),'max_upper',max(H),'selected_lower',L(pred),...
                    'other_upper',v,'max_stress_error_MPa',max(abs(cert.S-S),[],'all'),...
                    'max_stress_bound_MPa',max(cert.E,[],'all')+cfg.numeric_guard_MPa,...
                    'max_force_residual_N',max(vecnorm(cert.R,2,2)),...
                    'equilibrium_residual_N',max(eq.max_residual_N,eqd.max_residual_N),...
                    'exchange_difference',abs(a0-ab),'count_difference',countDiff);
            end
        end
    end
end
assert(n==176 && pair==56);
cases=struct2table(vertcat(rows{:}));
groups=cell(12,1); n=0;
for m=[3 5]
    for family=families
        x=cases(cases.exponent==m & cases.transfer==family,:);
        for r=lossLimit
            w=x.width<=.1;
            l=x.loss<=r; c=x.competitor_loss<=r;
            ok=x.actual_loss<=r;
            n=n+1;
            groups{n}=struct('exponent',m,'transfer',family,'width_limit',.1,...
                'loss_limit',r,'cases',height(x),'changed_site',sum(x.selected_site~=x.target_site),...
                'width_pass',sum(w),'loss_pass',sum(l),'competing_pass',sum(c),...
                'joint_pass',sum(w&l),'competing_joint_pass',sum(w&c),...
                'width_pass_wrong_site',sum(w & x.selected_site~=x.target_site),...
                'width_pass_loss_above_limit',sum(w & ~ok),...
                'actual_loss_above_limit',sum(~ok),...
                'smaller_competing_bound',sum(x.competitor_loss<x.loss-1e-12),...
                'certified_zero_loss',sum(x.competitor_loss==0),...
                'max_actual_loss',max(x.actual_loss),'max_peak_error',max(x.peak_relative_error));
            assert(~any(c & ~ok));
        end
    end
end
summary=struct2table(vertcat(groups{:}));
if ~isfolder(out), mkdir(out); end
writetable(cases,fullfile(out,'Exchange_cases.csv'));
writetable(summary,fullfile(out,'Exchange_summary.csv'));
writetable(struct2table(vertcat(slopes{:})),fullfile(out,'Exchange_slopes.csv'));
writetable(struct2table(vertcat(matches{:})),fullfile(out,'Exchange_matched.csv'));
end

function [out,active]=localSlope(event,op,Q,m,sigma)
a0=event.amplitude; h=1e-6;
u=solve_ring_equilibrium(op,a0*Q);
active=u<op.gap';
d=referenceDemand(u*op.C'+op.S0',m,sigma);
pts=[129 177]; others=d; others(pts)=0;
Dstar=mean(d(pts));
assert(abs(d(129)-d(177))<1e-10*Dstar && max(others)<Dstar);
half=diff(event.interval)/2;
z=(a0-mean(event.interval))/half;
p=flipud(event.difference_coefficients(:))';
derivative=polyval(polyder(p),z)/half;
assert(abs(polyval(p,z))<1e-10*Dstar && derivative<0)
delta=zeros(2,1);
for j=1:2
    u=solve_ring_equilibrium(op,(a0+(2*j-3)*h)*Q);
    y=referenceDemand(u*op.C(pts,:)'+op.S0(pts)',m,sigma);
    delta(j)=y(1)-y(2);
end
dd=diff(delta)/(2*h);
assert(abs(dd/derivative-1)<1e-7);
out=struct('exponent',m,'exchange',a0,'demand_at_exchange',Dstar,...
    'next_site_gap',1-max(others)/Dstar,'derivative_129_minus_177',derivative,...
    'difference_step',h,'centred_derivative',dd,'loss_slope',abs(derivative)/Dstar);
end

function root=bisectExchange(op,Q,m,sigma,a0)
lo=a0-.008; hi=a0+.008;
for k=1:46
    if k==1, a=lo; elseif k==2, a=hi; else, a=(lo+hi)/2; end
    U=solve_ring_equilibrium(op,a*Q);
    C=op.C([129 177],:); S=U*C'+op.S0([129 177])';
    y=referenceDemand(S,m,sigma); shift=y(1)-y(2);
    if k==1, assert(shift>0); end
    if k==2, assert(shift<0); end
    if shift>0, lo=a; else, hi=a; end
end
root=(lo+hi)/2;
end

function D=referenceDemand(S,m,sigma)
D=zeros(size(S,2),1);
for j=1:size(S,2)
    if max(S(:,j))>min(S(:,j))
        rf=rainflow(S(:,j));
        D(j)=sum(rf(:,1).*(rf(:,2)./sigma).^m);
    end
end
end
