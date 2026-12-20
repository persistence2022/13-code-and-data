function [materials,diagnostics]=build_material_partitions(model,contact,options)
np=size(model.C,1);materials=cell(np,1);nc=numel(contact.events)-1;
totalComparisons=0;totalTies=0;totalRoots=0;totalSegments=0;
for j=1:np
    pieces=struct('left',{},'right',{},'cycles',{});
    for k=1:nc
        s0=contact.U0(:,:,k)*model.C(j,:)';s1=contact.U1(:,:,k)*model.C(j,:)';
        [segments,d]=rf_affine_partition(s0,s1,contact.events(k:k+1)',options);
        pieces=[pieces,segments];totalComparisons=totalComparisons+d.comparisons;totalTies=totalTies+d.constant_comparison_ties;totalRoots=totalRoots+numel(d.comparison_events);
    end
    materials{j}=pieces;totalSegments=totalSegments+numel(pieces);
end
diagnostics=struct('materials',np,'contact_cells',nc,'material_rainflow_cells',totalSegments,'stack_comparisons',totalComparisons,'exact_constant_comparison_ties',totalTies,'adaptive_comparison_splits',totalRoots);
end
