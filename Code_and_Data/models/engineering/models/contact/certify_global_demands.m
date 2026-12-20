function cert=certify_global_demands(S,E,Dhat,strict,exponents,scale,guard)
n=size(S,1); weight=(n-1)/2; epsilon=max(E,[],1)'+guard;
range=(max(S,[],1)-min(S,[],1))'; exponents=reshape(exponents,1,[]);
assert(all(exponents>=1) && all(E>=0,'all') && size(Dhat,1)==size(S,2));
cert.root_lower=zeros(size(Dhat)); cert.root_upper=zeros(size(Dhat));
cert.integral_lower=zeros(size(Dhat)); cert.integral_upper=zeros(size(Dhat));
for k=1:numel(exponents)
    m=exponents(k); radius=2*weight^(1/m)*epsilon/scale; center=Dhat(:,k).^(1/m);
    cert.root_lower(:,k)=max(center-radius,0).^m; cert.root_upper(:,k)=(center+radius).^m;
    a=range/scale; d=2*epsilon/scale; difference=zeros(size(a));
    assert(m==floor(m),'The study uses integer exponents 3 and 5.');
    for power=1:m
        difference=difference+nchoosek(m,power)*a.^(m-power).*d.^power;
    end
    B=weight*difference;
    cert.integral_lower(:,k)=max(Dhat(:,k)-B,0); cert.integral_upper(:,k)=Dhat(:,k)+B;
end
cert.hybrid_lower=max(cert.root_lower,cert.integral_lower);
cert.hybrid_upper=min(cert.root_upper,cert.integral_upper);
valid=strict.accepted;
cert.hybrid_lower(valid,:)=max(cert.hybrid_lower(valid,:),strict.lower(valid,:));
cert.hybrid_upper(valid,:)=min(cert.hybrid_upper(valid,:),strict.upper(valid,:));
assert(all(cert.hybrid_lower<=cert.hybrid_upper,'all'),'Empty certificate intersection.');
cert.epsilon=epsilon; cert.range=range; cert.full_half_weight_bound=weight;
end
