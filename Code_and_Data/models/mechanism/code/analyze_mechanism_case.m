function result=analyze_mechanism_case(model,Q,caseInfo,options)
clockTotal=tic;clockStep=tic;contact=contact_affine_partition(model,Q,options.amplitude_limits,options);contactSeconds=toc(clockStep);
clockStep=tic;[materials,rfdiagnostics]=build_material_partitions(model,contact,options);rfSeconds=toc(clockStep);
envelopes=cell(numel(options.exponents),1);envelopeDiagnostics=envelopes;clockStep=tic;
for k=1:numel(options.exponents),[envelopes{k},envelopeDiagnostics{k}]=build_demand_envelope(materials,options.exponents(k),options.demand_scale,options);end
envelopeSeconds=toc(clockStep);clockStep=tic;
sampleA=unique([contact.events;(contact.events(1:end-1)+contact.events(2:end))/2]);maxUError=0;maxResidual=0;
for a=sampleA'
    c=find(a<=contact.events(2:end),1);if isempty(c),c=numel(contact.events)-1;end
    Uaff=contact.U0(:,:,c)+a*contact.U1(:,:,c);[U,stats]=solve_ring_equilibrium(model,a*Q);
    maxUError=max(maxUError,max(abs(Uaff-U),[],'all'));maxResidual=max(maxResidual,stats.max_residual_N);
end
maxRFError=zeros(size(options.exponents));maxContinuity=maxRFError;maxPolynomialError=maxRFError;rfSamples=0;boundaryComparisons=0;
for j=1:numel(materials)
    pieces=materials{j};
    for k=1:numel(pieces)
        piece=pieces(k);interval=[piece.left,piece.right];c=find(mean(interval)<contact.events(2:end),1);
        for fraction=[.211324865405187,.788675134594813]
            a=piece.left+fraction*(piece.right-piece.left);S=(contact.U0(:,:,c)+a*contact.U1(:,:,c))*model.C(j,:)';rf=rainflow(S);rfSamples=rfSamples+1;
            for mi=1:numel(options.exponents)
                m=options.exponents(mi);direct=sum(rf(:,1).*(rf(:,2)/options.demand_scale).^m);pred=sum(piece.cycles(:,1).*(max(0,piece.cycles(:,2)+a*piece.cycles(:,3))/options.demand_scale).^m);
                maxRFError(mi)=max(maxRFError(mi),abs(pred-direct)/max(1,abs(direct)));p=demand_polynomial(piece.cycles,interval,m,options.demand_scale);poly=polyval(fliplr(p),2*fraction-1);maxPolynomialError(mi)=max(maxPolynomialError(mi),abs(poly-pred)/max(1,abs(pred)));
            end
        end
        if k<numel(pieces)
            a=piece.right;next=pieces(k+1);boundaryComparisons=boundaryComparisons+1;
            for mi=1:numel(options.exponents)
                m=options.exponents(mi);left=sum(piece.cycles(:,1).*(max(0,piece.cycles(:,2)+a*piece.cycles(:,3))/options.demand_scale).^m);right=sum(next.cycles(:,1).*(max(0,next.cycles(:,2)+a*next.cycles(:,3))/options.demand_scale).^m);maxContinuity(mi)=max(maxContinuity(mi),abs(left-right)/max(1,max(left,right)));
            end
        end
    end
end
maxEnvelopeError=zeros(size(options.exponents));envelopeSamples=0;events=cell(numel(options.exponents),1);
for mi=1:numel(options.exponents)
    env=envelopes{mi};m=options.exponents(mi);rows=zeros(0,7);lastTies=[];
    for k=1:size(env,1)
        a=mean(env(k,1:2));[D,~]=material_demand_at(materials,a,m,options.demand_scale);winner=env(k,3);maxEnvelopeError(mi)=max(maxEnvelopeError(mi),(max(D)-D(winner))/max(1,max(D)));envelopeSamples=envelopeSamples+1;
        ties=envelopeDiagnostics{mi}.persistent_cell_tie_sets{k};
        if k>1&&isempty(intersect(lastTies,ties)),at=env(k,1);Dedge=material_demand_at(materials,at,m,options.demand_scale);rows(end+1,:)=[at,min(lastTies),min(ties),max(Dedge),Dedge(min(lastTies)),Dedge(min(ties)),m];end
        lastTies=ties;
    end
    events{mi}=rows;
end
verificationSeconds=toc(clockStep);
assert(maxUError<options.verification_relative_tolerance&&all(maxRFError<options.verification_relative_tolerance)&&all(maxContinuity<options.verification_relative_tolerance)&&all(maxEnvelopeError<options.verification_relative_tolerance));
Ulin=(model.K+diag(model.kc))\(model.B*Q');ratios=model.gap./Ulin;ratios(Ulin<=0)=Inf;[firstRelease,index]=min(ratios,[],'all','linear');[releaseNode,releaseTime]=ind2sub(size(Ulin),index);
verification=struct('maximum_displacement_absolute_error_mm',maxUError,'maximum_reference_residual_N',maxResidual,'maximum_rainflow_relative_error',maxRFError,'maximum_polynomial_relative_error',maxPolynomialError,'maximum_boundary_continuity_error',maxContinuity,'maximum_envelope_relative_error',maxEnvelopeError,'equilibrium_amplitudes',numel(sampleA),'equilibrium_states',numel(sampleA)*size(Q,1),'rainflow_interior_samples',rfSamples,'boundary_comparisons',boundaryComparisons,'envelope_interior_samples',envelopeSamples);
timing=struct('contact_seconds',contactSeconds,'rainflow_partition_seconds',rfSeconds,'envelope_seconds',envelopeSeconds,'verification_seconds',verificationSeconds,'total_seconds',toc(clockTotal));
result=struct('case_info',caseInfo,'model',model,'Q',Q,'options',options,'contact',contact,'materials',{materials},'rainflow_diagnostics',rfdiagnostics,'envelopes',{envelopes},'envelope_diagnostics',{envelopeDiagnostics},'strict_identity_events',{events},'first_release',firstRelease,'first_release_node',releaseNode,'first_release_time_index',releaseTime,'verification',verification,'timing',timing);
end
