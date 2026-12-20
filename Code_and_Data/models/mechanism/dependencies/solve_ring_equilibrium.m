function [U,stats]=solve_ring_equilibrium(model,Q)
n=size(model.K,1); U=zeros(size(Q,1),n); maxResidual=0; maxIterations=0;
for k=1:size(Q,1)
    rhs=model.B*Q(k,:)'-model.p; u=zeros(n,1); solved=false;
    for it=1:40
        active=u<model.gap;
        candidate=(model.K+diag(model.kc.*active))\(rhs+model.kc.*active.*model.gap);
        r=model.K*candidate+model.kc.*min(candidate-model.gap,0)-rhs;
        if norm(r)<1e-7, u=candidate; solved=true; break; end
        u=candidate;
    end
    if ~solved
        for mask=0:2^n-1
            active=logical(bitget(mask,1:n))';
            candidate=(model.K+diag(model.kc.*active))\(rhs+model.kc.*active.*model.gap);
            r=model.K*candidate+model.kc.*min(candidate-model.gap,0)-rhs;
            if norm(r)<1e-7, u=candidate; solved=true; break; end
        end
    end
    assert(solved,'Equilibrium could not be solved within numerical tolerance.');
    U(k,:)=u'; maxResidual=max(maxResidual,norm(r)); maxIterations=max(maxIterations,it);
end
stats=struct('max_residual_N',maxResidual,'max_active_set_iterations',maxIterations,'number_of_equilibria',size(Q,1));
end
