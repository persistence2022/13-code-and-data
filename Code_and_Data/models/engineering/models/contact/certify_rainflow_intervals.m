function cert=certify_rainflow_intervals(S,E,exponents,scale,guard)
assert(isequal(size(S),size(E)) && all(E>=0,'all'));
np=size(S,2); cert.accepted=false(np,1); cert.lower=nan(np,numel(exponents));
cert.upper=nan(np,numel(exponents)); cert.failure_code=zeros(np,1);
cert.pairs=cell(np,1); cert.predicted_from_pairs=nan(np,numel(exponents));
for j=1:np
    s=S(:,j); e=E(:,j)+guard; lo=s-e; hi=s+e;
    dlo=lo(2:end)-hi(1:end-1); dhi=hi(2:end)-lo(1:end-1);
    signs=zeros(numel(s)-1,1); signs(dlo>0)=1; signs(dhi<0)=-1;
    if any(signs==0), cert.failure_code(j)=1; continue; end
    turns=[1;find(signs(1:end-1)~=signs(2:end))+1;numel(s)];
    stack=[]; pairs=zeros(0,3); failed=false;
    for t=turns'
        stack(end+1)=t;
        while numel(stack)>=3
            a=stack(end-2); b=stack(end-1); c=stack(end);
            [xl,xu]=range_interval(a,b,lo,hi); [yl,yu]=range_interval(b,c,lo,hi);
            if xl>yu, break;
            elseif xu<yl
                if numel(stack)==3
                    pairs(end+1,:)=[a,b,.5]; stack(1)=[];
                else
                    pairs(end+1,:)=[a,b,1]; stack(end-2:end-1)=[];
                end
            else
                failed=true; break;
            end
        end
        if failed, break; end
    end
    if failed, cert.failure_code(j)=2; continue; end
    for k=1:numel(stack)-1, pairs(end+1,:)=[stack(k),stack(k+1),.5]; end
    lower=zeros(1,numel(exponents)); upper=lower; middle=lower;
    for k=1:size(pairs,1)
        a=pairs(k,1); b=pairs(k,2); w=pairs(k,3);
        [rl,ru]=range_interval(a,b,lo,hi);
        lower=lower+w*(rl/scale).^exponents; upper=upper+w*(ru/scale).^exponents;
        middle=middle+w*(abs(s(a)-s(b))/scale).^exponents;
    end
    cert.accepted(j)=true; cert.lower(j,:)=lower; cert.upper(j,:)=upper;
    cert.pairs{j}=pairs; cert.predicted_from_pairs(j,:)=middle;
end
end
function [lo,hi]=range_interval(a,b,L,U)
lo=max([0,L(a)-U(b),L(b)-U(a)]);
hi=max(abs([U(a)-L(b),U(b)-L(a)]));
end
