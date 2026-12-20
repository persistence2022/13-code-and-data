function D=count_current_demand(S,scale)
D=zeros(size(S,2),2);
for j=1:size(S,2)
    if max(S(:,j))==min(S(:,j)),continue;end
    rf=rainflow_short(S(:,j)); D(j,:)=sum(rf(:,1).*(rf(:,2)/scale).^[3,5],1);
end
end
