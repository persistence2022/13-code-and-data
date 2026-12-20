function coefficients=demand_polynomial(cycles,interval,m,scale)
center=mean(interval);half=(interval(2)-interval(1))/2;coefficients=zeros(1,m+1);
if isempty(cycles),return;end
r0=(cycles(:,2)+cycles(:,3)*center)/scale;r1=cycles(:,3)*half/scale;
for k=0:m,coefficients(k+1)=nchoosek(m,k)*sum(cycles(:,1).*r0.^(m-k).*r1.^k);end
end
