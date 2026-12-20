function rf=rainflow_short(x)
if ~isvector(x)||~isa(x,'double')||~isreal(x)||issparse(x)||any(~isfinite(x),'all')||numel(x)<3
    rf=rainflow(x);return
end
x=x(:);n=numel(x);if any(diff(x)==0),rf=rainflow(x);return;end
change=diff(x);turn=[1;find(sign(change(1:end-1))~=sign(change(2:end)))+1;n];
stack=zeros(numel(turn),1);top=0;rf=zeros(numel(turn),5);count=0;
for next=turn'
    top=top+1;stack(top)=next;
    while top>=3
        left=stack(top-2);middle=stack(top-1);right=stack(top);
        older=abs(x(middle)-x(left));newer=abs(x(right)-x(middle));
        if older>newer,break;end
        if older>0
            count=count+1;weight=1;if top==3,weight=.5;end
            rf(count,:)=[weight,older,(x(left)+x(middle))/2,left,middle];
        end
        if top==3,stack(1:2)=stack(2:3);top=2;else,stack(top-2)=stack(top);top=top-2;end
    end
end
for k=1:top-1
    left=stack(k);right=stack(k+1);range=abs(x(left)-x(right));
    if range>0,count=count+1;rf(count,:)=[.5,range,(x(left)+x(right))/2,left,right];end
end
rf=rf(1:count,:);
end
