function maps=fit_maps(Q,Y,cfg,outputScale)
assert(size(Q,2)==3 && size(Q,1)==27 && all(isfinite(Y),'all'));
n=size(Q,1); scores=zeros(numel(cfg.ridge_candidates),2);
for k=1:numel(cfg.ridge_candidates)
    lam=cfg.ridge_candidates(k); heldout=zeros(size(Y));
    for i=1:n
        train=setdiff(1:n,i); fold=fit_hinge_fixed(Q(train,:),Y(train,:),cfg,lam);
        heldout(i,:)=predict_map(fold,Q(i,:),'load_hinge');
    end
    scores(k,:)=[lam,mean(((Y-heldout)./outputScale).^2,'all')];
end
[~,best]=min(scores(:,2)); maps=fit_hinge_fixed(Q,Y,cfg,scores(best,1)); maps.cv=scores;
maps.Q=Q; maps.Y=Y; Z=(Q-maps.center)./maps.scale; A=[ones(n,1),Z];
maps.affine=A\Y;
maps.quadratic=[A,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)]\Y;
maps.grid={unique(Q(:,1)),unique(Q(:,2)),unique(Q(:,3))};
maps.gridValues=zeros(3,3,3,size(Y,2));
for i=1:n
    a=find(maps.grid{1}==Q(i,1)); b=find(maps.grid{2}==Q(i,2)); c=find(maps.grid{3}==Q(i,3));
    maps.gridValues(a,b,c,:)=Y(i,:);
end
maps.training_information='Explicit 27-fold LOO: all centers/scales/knots refitted on each 26-point training fold; outputScale fixed physically; no query truth.';
end
function maps=fit_hinge_fixed(Q,Y,cfg,lambda)
n=size(Q,1); maps.center=mean(Q,1); maps.scale=std(Q,0,1);
Z=(Q-maps.center)./maps.scale; A=[ones(n,1),Z];
theta=(0:7)'*pi/4; maps.B=[ones(8,1),2*sin(theta),-2*cos(theta)]/8;
S=Q*maps.B'; maps.sectorCenter=mean(S,1); maps.sectorScale=std(S,0,1);
S=(S-maps.sectorCenter)./maps.sectorScale; maps.knots=zeros(8,numel(cfg.hinge_quantiles));
for k=1:8
    vals=sort(S(:,k));
    for j=1:numel(cfg.hinge_quantiles)
        pos=1+(numel(vals)-1)*cfg.hinge_quantiles(j); lo=floor(pos); hi=ceil(pos);
        maps.knots(k,j)=vals(lo)+(pos-lo)*(vals(hi)-vals(lo));
    end
end
H=zeros(n,numel(maps.knots)); col=0;
for i=1:8
    for j=1:size(maps.knots,2), col=col+1; H(:,col)=max(S(:,i)-maps.knots(i,j),0); end
end
maps.hingeScale=max(std(H,0,1),1e-12); H=H./maps.hingeScale;
P=eye(n)-A*pinv(A); R=P*H; Yp=P*Y; G=R'*R;
maps.hingeCoeff=(G+lambda*eye(size(G)))\(R'*Yp);
maps.hingeAffine=A\(Y-H*maps.hingeCoeff); maps.lambda=lambda;
end
