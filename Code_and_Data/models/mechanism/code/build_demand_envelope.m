function [envelope,diagnostics]=build_demand_envelope(materials,m,scale,options)
initial=materials{1};envelope=zeros(numel(initial),4);
for k=1:numel(initial),envelope(k,:)=[initial(k).left,initial(k).right,1,k];end
rootRecords=zeros(0,6);comparisons=0;identicalComparisons=0;nearCritical=0;maxBacksub=0;
for point=2:numel(materials)
    candidate=materials{point};output=zeros(0,4);i=1;j=1;
    while i<=size(envelope,1)&&j<=numel(candidate)
        lo=max(envelope(i,1),candidate(j).left);hi=min(envelope(i,2),candidate(j).right);
        if hi-lo>options.event_tolerance
            priorPoint=envelope(i,3);priorSegment=envelope(i,4);old=materials{priorPoint}(priorSegment);new=candidate(j);
            p=demand_polynomial(old.cycles,[lo,hi],m,scale);q=demand_polynomial(new.cycles,[lo,hi],m,scale);difference=p-q;coefficientScale=max([abs(p),abs(q)]);
            comparisons=comparisons+1;
            if max(abs(difference))<=options.coefficient_tolerance*max(coefficientScale,realmin)
                roots=[];identicalComparisons=identicalComparisons+1;
            else
                [roots,d]=polynomial_real_events(difference,options);nearCritical=nearCritical+d.near_zero_critical;maxBacksub=max(maxBacksub,d.maximum_backsubstitution);
            end
            roots=roots(roots>-1+options.root_tolerance&roots<1-options.root_tolerance);amplitudes=mean([lo,hi])+(hi-lo)/2*roots(:);
            for rr=1:numel(amplitudes),rootRecords(end+1,:)=[amplitudes(rr),priorPoint,point,abs(polyval(fliplr(difference),roots(rr))),max(coefficientScale,realmin),m];end
            edges=[lo;amplitudes;hi];
            for k=1:numel(edges)-1
                mid=mean(edges(k:k+1));z=(mid-mean([lo,hi]))/((hi-lo)/2);
                if polyval(fliplr(difference),z)>=0,winner=priorPoint;seg=priorSegment;else,winner=point;seg=j;end
                if ~isempty(output)&&output(end,3)==winner&&output(end,4)==seg&&abs(output(end,2)-edges(k))<=options.event_tolerance
                    output(end,2)=edges(k+1);
                else,output(end+1,:)=[edges(k),edges(k+1),winner,seg];end
            end
        end
        if envelope(i,2)<=candidate(j).right+options.event_tolerance,i=i+1;else,j=j+1;end
    end
    envelope=output;
end
trueRoots=zeros(0,6);
for k=1:size(rootRecords,1)
    D=material_demand_at(materials,rootRecords(k,1),m,scale);maximum=max(D);pair=D(rootRecords(k,2:3));
    if max(abs(pair-maximum))<=options.identity_relative_tolerance*max(maximum,realmin),trueRoots(end+1,:)=rootRecords(k,:);end
end
ties=cell(size(envelope,1),1);
for k=1:size(envelope,1)
    D=material_demand_at(materials,mean(envelope(k,1:2)),m,scale);ties{k}=find(max(D)-D<=options.identity_relative_tolerance*max(max(D),realmin))';
end
diagnostics=struct('comparisons',comparisons,'numerically_identical_comparisons',identicalComparisons,'near_zero_stationary_root_candidates',nearCritical,'maximum_scaled_polynomial_backsubstitution',maxBacksub,'pair_roots_generated',size(rootRecords,1),'envelope_tie_roots',trueRoots,'persistent_cell_tie_sets',{ties});
end
