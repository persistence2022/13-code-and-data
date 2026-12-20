function [segments,diagnostics]=rf_affine_partition(s0,s1,limits,options)
s0=s0(:)-s0(1);s1=s1(:)-s1(1);d0=diff(s0);d1=diff(s1);roots=-d0(d1~=0)./d1(d1~=0);roots=roots(roots>limits(1)&roots<limits(2));
[events,clusters]=cluster_events(roots,limits,options.event_tolerance);queue=[events(1:end-1),events(2:end)];segments=struct('left',{},'right',{},'cycles',{});comparisons=0;constantTies=0;splitRoots=[];smallEvents=0;
while ~isempty(queue)
    interval=queue(1,:);queue(1,:)=[];mid=mean(interval);values=s0+s1*mid;
    keep=[true;diff(values)~=0];original=find(keep);v=values(keep);
    if numel(v)<2,indices=original;else,direction=sign(diff(v));indices=original([1;find(direction(1:end-1)~=direction(2:end))+1;numel(v)]);end
    stack=[];cycles=zeros(0,3);event=NaN;
    for ii=1:numel(indices)
        stack(end+1)=indices(ii);
        while numel(stack)>2
            i=stack(end-2);j=stack(end-1);k=stack(end);
            [X,event]=rangeaffine(i,j,s0,s1,interval,options);
            if isfinite(event),break;end
            [Y,event]=rangeaffine(j,k,s0,s1,interval,options);
            if isfinite(event),break;end
            difference=X-Y;comparisons=comparisons+1;
            root=affineroot(difference,interval,options);
            if isfinite(root),event=root;break;end
            if all(difference==0),constantTies=constantTies+1;end
            if difference(1)+difference(2)*mid>0,break;end
            if numel(stack)==3,cycles(end+1,:)=[.5,X];stack(1)=[];else,cycles(end+1,:)=[1,X];stack(end-2:end-1)=[];end
        end
        if isfinite(event),break;end
    end
    if ~isfinite(event)
        for ii=1:numel(stack)-1
            [range,event]=rangeaffine(stack(ii),stack(ii+1),s0,s1,interval,options);
            if isfinite(event),break;end
            cycles(end+1,:)=[.5,range];
        end
    end
    if isfinite(event)
        assert(event>interval(1)&&event<interval(2));queue=[interval(1),event;event,interval(2);queue];splitRoots(end+1,1)=event;
    else
        segments(end+1)=struct('left',interval(1),'right',interval(2),'cycles',cycles);
    end
    assert(numel(queue)+numel(segments)<=options.maximum_rf_cells,'Rainflow event-cell cap reached.');
end
[~,order]=sort([segments.left]);segments=segments(order);
diagnostics=struct('increment_event_clusters',clusters,'comparison_events',splitRoots,'comparisons',comparisons,'constant_comparison_ties',constantTies,'small_events',smallEvents,'cells',numel(segments));
end
function [range,event]=rangeaffine(i,j,s0,s1,interval,options)
delta=[s0(j)-s0(i),s1(j)-s1(i)];event=affineroot(delta,interval,options);mid=mean(interval);signValue=sign(delta(1)+delta(2)*mid);
if signValue==0,if delta(2)~=0,signValue=sign(delta(2));else,signValue=1;end;end
range=signValue*delta;
end
function root=affineroot(coefficients,interval,options)
root=NaN;if coefficients(2)==0,return;end
candidate=-coefficients(1)/coefficients(2);
if candidate>interval(1)+options.event_tolerance&&candidate<interval(2)-options.event_tolerance,root=candidate;end
end
