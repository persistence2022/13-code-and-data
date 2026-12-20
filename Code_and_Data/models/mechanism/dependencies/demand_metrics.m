function [row,Dhat,Dref]=demand_metrics(Shat,Sref,exponents,scale)
assert(isequal(size(Shat),size(Sref)) && all(isfinite(Shat),'all'));
Dhat=demands(Shat,exponents,scale); Dref=demands(Sref,exponents,scale);
row=table;
for k=1:numel(exponents)
    [d,j]=max(Dhat(:,k)); truth=max(Dref(:,k));
    if truth==0
        if d==0, ratio=NaN; logError=0; regret=0;
        else, ratio=Inf; logError=Inf; regret=NaN; end
    else
        ratio=d/truth; logError=abs(log(ratio)); regret=1-Dref(j,k)/truth;
    end
    rr=max(Sref,[],1)-min(Sref,[],1); rh=max(Shat,[],1)-min(Shat,[],1);
    near=Dref(:,k)>=.98*truth; ph=Dhat(:,k)>=.98*d;
    t=table(exponents(k),d,truth,ratio,logError,regret,j,...
        sqrt(mean((Shat-Sref).^2,'all'))/scale,...
        max(abs(rr-rh)./max(rr,100/(pi*100))),sum(near&ph)/max(sum(near|ph),1),...
        'VariableNames',{'m','predicted_Dmax','reference_Dmax','Dmax_ratio','absolute_log_Dmax_ratio',...
        'fixed_location_regret','selected_point','normalized_waveform_RMSE','worst_range_error','nearcritical_Jaccard'});
    t.zero_reference_demand=truth==0; t.zero_prediction_demand=d==0;
    row=[row;t];
end
end
function D=demands(S,exponents,scale)
D=zeros(size(S,2),numel(exponents));
for j=1:size(S,2)
    if max(S(:,j))==min(S(:,j)), continue; end
    cycles=rainflow(S(:,j));
    D(j,:)=sum(cycles(:,1).*(cycles(:,2)/scale).^exponents,1);
end
end
