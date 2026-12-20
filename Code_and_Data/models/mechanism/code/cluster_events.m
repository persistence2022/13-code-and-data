function [events,clusters]=cluster_events(raw,limits,tolerance)
raw=sort(raw(:));raw=raw(raw>=limits(1)-tolerance & raw<=limits(2)+tolerance);raw=[limits(1);raw;limits(2)];raw=sort(raw);
events=[];clusters=zeros(0,3);i=1;
while i<=numel(raw)
    j=i;while j<numel(raw)&&raw(j+1)-raw(i)<=tolerance,j=j+1;end
    values=raw(i:j);center=median(values);if any(values==limits(1)),center=limits(1);elseif any(values==limits(2)),center=limits(2);end
    events(end+1,1)=center;clusters(end+1,:)=[min(values),max(values),numel(values)];i=j+1;
end
assert(events(1)==limits(1)&&events(end)==limits(2)&&all(diff(events)>0));
end
