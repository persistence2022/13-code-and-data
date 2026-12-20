function [roots,diagnostics]=polynomial_real_events(coefficients,options)
scale=max(abs(coefficients));
if scale==0,roots=[];diagnostics=struct('identical',true,'near_zero_critical',0,'maximum_backsubstitution',0);return;end
p=coefficients/scale;while numel(p)>1&&abs(p(end))<=options.coefficient_tolerance,p(end)=[];end
[roots,near]=recursive(p,options);roots=sort(roots(:));
if ~isempty(roots),keep=[true;diff(roots)>options.root_tolerance];roots=roots(keep);residual=max(abs(polyval(fliplr(p),roots)));else,residual=0;end
diagnostics=struct('identical',false,'near_zero_critical',near,'maximum_backsubstitution',residual);
end
function [r,near]=recursive(p,options)
degree=numel(p)-1;r=[];near=0;
if degree==0,return;elseif degree==1,x=-p(1)/p(2);if x>=-1-options.root_tolerance&&x<=1+options.root_tolerance,r=min(1,max(-1,x));end;return;end
[critical,near]=recursive((1:degree).*p(2:end),options);critical=critical(critical>-1&critical<1);edges=sort([-1;critical(:);1]);v=polyval(fliplr(p),edges);tolerance=options.polynomial_value_tolerance*max(1,sum(abs(p)));
for k=1:numel(edges)
    if abs(v(k))<=tolerance,r(end+1,1)=edges(k);if k>1&&k<numel(edges),near=near+1;end;end
end
for k=1:numel(edges)-1
    if v(k)*v(k+1)<0
        lo=edges(k);hi=edges(k+1);flo=v(k);
        for iteration=1:100
            mid=(lo+hi)/2;fm=polyval(fliplr(p),mid);
            if fm==0,lo=mid;hi=mid;break;elseif flo*fm<0,hi=mid;else,lo=mid;flo=fm;end
            if hi-lo<=options.root_tolerance,break;end
        end
        r(end+1,1)=(lo+hi)/2;
    end
end
end
