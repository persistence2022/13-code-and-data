function [e,eta,R]=ring_residual_bounds(model,Q,U)
R=U*model.K'+min(U-model.gap',0).*model.kc'-Q*model.B'+model.p';
eta=sqrt(max(sum((R/model.K).*R,2),0));
e=eta*model.Cdual';
end
