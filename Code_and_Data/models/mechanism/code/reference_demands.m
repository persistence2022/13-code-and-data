function [D,U,stats]=reference_demands(model,Q,a,exponents,scale)
[U,stats]=solve_ring_equilibrium(model,a*Q);S=U*model.C';D=zeros(size(S,2),numel(exponents));
for j=1:size(S,2)
    rf=rainflow(S(:,j));
    for k=1:numel(exponents),D(j,k)=sum(rf(:,1).*(rf(:,2)/scale).^exponents(k));end
end
end
