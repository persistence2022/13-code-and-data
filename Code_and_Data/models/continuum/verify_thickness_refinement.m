function result=verify_thickness_refinement(root,output)
P=jsondecode(fileread(fullfile(root,'results','thickness_plot_data.json')));keys=fieldnames(P);
maximumProjection=0;maximumRemainder=0;maximumDemand=0;maximumRelativeDemand=0;maximumInterpolation=0;nativeHistories=0;commonHistories=0;siteProfiles=0;
for c=1:numel(keys)
 V=P.(keys{c});S=V.S;z=V.z(:)';assert(abs(z(1))<1e-12&&abs(z(end)-8)<1e-10);dz=diff(z);inc=S-S(1,:,:);
 q1=zeros(size(S,1),size(S,2),numel(dz));q2=q1;x1=zeros(size(dz));x2=x1;
 for k=1:numel(dz)
  a=(1-1/sqrt(3))/2;b=(1+1/sqrt(3))/2;
  q1(:,:,k)=(1-a)*inc(:,:,k)+a*inc(:,:,k+1);q2(:,:,k)=(1-b)*inc(:,:,k)+b*inc(:,:,k+1);
  x1(k)=z(k)+a*dz(k)-4;x2(k)=z(k)+b*dz(k)-4;
 end
 weights=reshape(dz/2,1,1,[]);X1=reshape(x1,1,1,[]);X2=reshape(x2,1,1,[]);
 meanStress=sum(weights.*(q1+q2),3)/8;slope=sum(weights.*(q1.*X1+q2.*X2),3)/(8^3/12);
 expectedMean=V.membrane-V.membrane(1,:);expectedSlope=V.slope-V.slope(1,:);
 maximumProjection=max([maximumProjection,scaled(meanStress,expectedMean),scaled(slope,expectedSlope)]);
 r1=q1-meanStress-slope.*X1;r2=q2-meanStress-slope.*X2;
 numerator=sum(sum(weights.*(r1.^2+r2.^2),3),1);denominator=sum(sum(weights.*(q1.^2+q2.^2),3),1);
 assert(all(denominator>0));rho=sqrt(numerator./denominator);
 maximumRemainder=max(maximumRemainder,scaled(rho(:),V.profile_relative_residual(:)));siteProfiles=siteProfiles+size(S,2);
 for k=1:numel(z)
  for j=1:size(S,2)
   rf=rainflow(S(:,j,k));d=sum(rf(:,1).*(rf(:,2)/100).^5);maximumDemand=max(maximumDemand,abs(d-V.native_D5(j,k)));maximumRelativeDemand=max(maximumRelativeDemand,abs(d-V.native_D5(j,k))/max(realmin,abs(V.native_D5(j,k))));nativeHistories=nativeHistories+1;
  end
 end
 common=V.common_z(:)';query=min(max(common,z(1)),z(end));A=reshape(permute(S,[3 1 2]),numel(z),[]);B=interp1(z,A,query,'linear');C=permute(reshape(B,numel(common),size(S,1),size(S,2)),[2 3 1]);
 maximumInterpolation=max(maximumInterpolation,scaled(C,V.common_S));
 for k=1:numel(common)
  for j=1:size(C,2)
   rf=rainflow(C(:,j,k));d=sum(rf(:,1).*(rf(:,2)/100).^5);maximumDemand=max(maximumDemand,abs(d-V.common_D5(j,k)));maximumRelativeDemand=max(maximumRelativeDemand,abs(d-V.common_D5(j,k))/max(realmin,abs(V.common_D5(j,k))));commonHistories=commonHistories+1;
  end
 end
end
result=struct('passed',max([maximumProjection maximumRemainder maximumDemand maximumInterpolation])<1e-11&&maximumRelativeDemand<1e-8,'native_histories',nativeHistories,'common_layer_histories',commonHistories,'site_profiles',siteProfiles,'maximum_scaled_projection_difference',maximumProjection,'maximum_absolute_relative_remainder_difference',maximumRemainder,'maximum_absolute_D5_difference',maximumDemand,'maximum_relative_D5_difference',maximumRelativeDemand,'maximum_scaled_interpolation_difference',maximumInterpolation,'quadrature','Two-point Gaussian integration on each native linear segment','MATLAB',version);
assert(result.passed);fid=fopen(fullfile(output,'thickness_independent_verification.json'),'w','n','UTF-8');fwrite(fid,jsonencode(result,PrettyPrint=true),'char');fclose(fid);disp(result);
end
function value=scaled(a,b)
assert(isequal(size(a),size(b)));value=max(abs(a(:)-b(:))./max(1,abs(b(:))));
end
