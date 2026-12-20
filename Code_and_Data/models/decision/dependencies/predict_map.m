function Y=predict_map(maps,Q,method)
assert(size(Q,2)==3 && all(isfinite(Q),'all'));
Z=(Q-maps.center)./maps.scale; A=[ones(size(Q,1),1),Z];
switch method
    case 'affine', Y=A*maps.affine;
    case 'quadratic'
        Y=[A,Z.^2,Z(:,1).*Z(:,2),Z(:,1).*Z(:,3),Z(:,2).*Z(:,3)]*maps.quadratic;
    case 'load_hinge'
        S=(Q*maps.B'-maps.sectorCenter)./maps.sectorScale;
        H=zeros(size(Q,1),numel(maps.knots)); col=0;
        for i=1:8
            for j=1:size(maps.knots,2), col=col+1; H(:,col)=max(S(:,i)-maps.knots(i,j),0); end
        end
        Y=A*maps.hingeAffine+(H./maps.hingeScale)*maps.hingeCoeff;
    case 'trilinear'
        Y=zeros(size(Q,1),size(maps.Y,2));
        for j=1:size(Y,2)
            F=griddedInterpolant(maps.grid,maps.gridValues(:,:,:,j),'linear','none');
            Y(:,j)=F(Q);
        end
    otherwise, error('Unknown method');
end
assert(all(isfinite(Y),'all'),'Outside supported training box.');
end
