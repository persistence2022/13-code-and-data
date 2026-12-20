function [index,detail]=choose_query(current,selected,policy,alpha,model,cfg)
n=size(current.S,1)-1; score=current.eta(1:n); weights=zeros(n+1,1);
if strcmp(policy,'uniform')
    order=1;level=2;
    while level<=n,order=[order,1+(1:2:level-1)*n/level];level=level*2;end
    index=order(numel(selected)+1);detail=struct('score',zeros(n,1),'endpoint_weight',weights,'materials',[]);return
elseif strcmp(policy,'goal')
    upper=current.bounds.hybrid_upper(:,2);lower=current.bounds.hybrid_lower(:,2);
    eligible=find(upper>=max(lower));
    [~,order]=sort(upper(eligible),'descend');
    materials=eligible(order(1:min(cfg.top_material_candidates,numel(order))));
    for j=materials'
        rf=rainflow(current.S(:,j));
        if isempty(rf),continue;end
        derivative=rf(:,1).*5.*(rf(:,2)/cfg.demand_reference_MPa).^4;
        uncertainty=max(upper(j)-lower(j),0);
        derivative=derivative*model.Cdual(j)*uncertainty/max(upper(j),realmin);
        for c=1:size(rf,1)
            a=round(rf(c,4));b=round(rf(c,5));
            weights(a)=weights(a)+derivative(c);weights(b)=weights(b)+derivative(c);
        end
    end
    weights(1)=weights(1)+weights(end);weights(end)=weights(1);
    w=weights(1:n);w=w+.25*(circshift(w,1)+circshift(w,-1));
    if max(w)>0,w=w/max(w);end
    score=score.*(1+alpha*w);
elseif ~strcmp(policy,'residual')
    error('Unknown policy');
else
    materials=[];
end
score(selected)=-Inf;[~,index]=max(score);
detail=struct('score',score,'endpoint_weight',weights,'materials',materials);
end
