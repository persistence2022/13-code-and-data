function [D,indices]=material_demand_at(materials,a,m,scale)
D=zeros(numel(materials),1);indices=zeros(numel(materials),1);
for j=1:numel(materials)
    pieces=materials{j};k=find(a<=[pieces.right],1);if isempty(k),k=numel(pieces);end
    cycles=pieces(k).cycles;D(j)=sum(cycles(:,1).*(max(0,cycles(:,2)+a*cycles(:,3))/scale).^m);indices(j)=k;
end
end
