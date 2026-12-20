function partition=contact_affine_partition(model,Q,limits,options)
n=size(model.K,1);nt=size(Q,1);assert(n<=8 && min(eig(model.K))>0);allcells=cell(nt,1);raw=limits(:);coverageGap=0;overlap=0;degenerate=0;
for t=1:nt
    cells=struct('left',{},'right',{},'u0',{},'u1',{},'mask',{});rhs1=model.B*Q(t,:)';
    for bits=0:2^n-1
        active=logical(bitget(bits,1:n))';A=model.K+diag(model.kc.*active);u0=A\(-model.p+model.kc.*active.*model.gap);u1=A\rhs1;
        c0=(2*double(active)-1).*(model.gap-u0);c1=-(2*double(active)-1).*u1;
        left=limits(1);right=limits(2);valid=true;
        for j=1:n
            if c1(j)>0,left=max(left,-c0(j)/c1(j));elseif c1(j)<0,right=min(right,-c0(j)/c1(j));elseif c0(j)<-options.displacement_tolerance,valid=false;break;end
        end
        if valid&&right-left>options.event_tolerance
            cells(end+1)=struct('left',left,'right',right,'u0',u0,'u1',u1,'mask',bits);raw=[raw;left;right];
        elseif valid&&right>=left-options.event_tolerance&&right>=limits(1)&&left<=limits(2),degenerate=degenerate+1;end
    end
    assert(~isempty(cells));[~,order]=sort([cells.left]);cells=cells(order);right=limits(1);
    for j=1:numel(cells),coverageGap=max(coverageGap,cells(j).left-right);overlap=max(overlap,right-cells(j).left);right=max(right,cells(j).right);end
    coverageGap=max(coverageGap,limits(2)-right);allcells{t}=cells;
end
[events,clusters]=cluster_events(raw,limits,options.event_tolerance);assert(coverageGap<=options.event_tolerance);
U0=zeros(nt,n,numel(events)-1);U1=U0;mask=zeros(nt,numel(events)-1);
for k=1:numel(events)-1
    a=mean(events(k:k+1));
    for t=1:nt
        cells=allcells{t};indices=find([cells.left]<=a+options.event_tolerance & [cells.right]>=a-options.event_tolerance);assert(~isempty(indices));chosen=indices(1);
        U0(t,:,k)=cells(chosen).u0';U1(t,:,k)=cells(chosen).u1';mask(t,k)=cells(chosen).mask;
    end
end
if isequal(Q(1,:),Q(end,:)),U0(end,:,:)=U0(1,:,:);U1(end,:,:)=U1(1,:,:);mask(end,:)=mask(1,:);end
partition=struct('events',events,'clusters',clusters,'endpoint_cells',{allcells},'U0',U0,'U1',U1,'masks',mask,'maximum_coverage_gap',coverageGap,'maximum_overlap',overlap,'zero_width_mask_candidates',degenerate,'enumerated_masks',nt*2^n);
end
