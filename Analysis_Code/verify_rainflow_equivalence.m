function report = verify_rainflow_equivalence(codeRoot, outputRoot)





here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(codeRoot), codeRoot = fullfile(fileparts(here),'Code_and_Data'); end
if nargin < 2, outputRoot = ''; end
codeRoot = canonical(codeRoot);
models = fullfile(codeRoot,'models','decision');
assert(isfile(fullfile(models,'rainflow_short.m')),'Missing rainflow_short.m.');
oldPath = path; restore = onCleanup(@()path(oldPath));
addpath(models,'-begin'); clear rainflow_short;
assert(strcmp(canonical(which('rainflow_short')),canonical(fullfile(models,'rainflow_short.m'))));
assert(~isempty(which('rainflow')),'Signal Processing Toolbox rainflow is required.');
count = 0; fastCount = 0; fallbackCount = 0; timer = tic;
for n = 3:9
    codes = (0:3^n-1)'; X = zeros(n,numel(codes));
    for k = 1:n, X(k,:) = mod(floor(codes/3^(k-1)),3)'-1; end
    for k = 1:size(X,2)
        x = X(:,k);
        assert(isequaln(rainflow(x),rainflow_short(x)), ...
            'Ternary mismatch at length %d, history %d.',n,k);
        count = count+1;
        if any(diff(x)==0), fallbackCount=fallbackCount+1;
        else, fastCount=fastCount+1; end
    end
end
alphabet = [-2,-1,1,2];
for n = 3:10
    total = 4*3^(n-1);
    for code = 0:total-1
        cursor=code; choice=mod(cursor,4)+1; cursor=floor(cursor/4);
        x=zeros(n,1); x(1)=alphabet(choice);
        for k=2:n
            available=alphabet(alphabet~=x(k-1));
            x(k)=available(mod(cursor,3)+1); cursor=floor(cursor/3);
        end
        assert(isequaln(rainflow(x),rainflow_short(x)), ...
            'Nonplateau mismatch at length %d, history %d.',n,code);
        count=count+1; fastCount=fastCount+1;
    end
end
special = {[0;1;1+eps;0], ...
    [1e9;1e9+eps(1e9);1e9-2*eps(1e9);1e9], ...
    [0;1;0;1;0;-1;0;-1;0], ...
    [realmin;0;-realmin;0;realmin], ...
    [1e300;-1e300;1e300;0;-1e300]};
for k=1:numel(special)
    assert(isequaln(rainflow(special{k}),rainflow_short(special{k})), ...
        'Floating-point mismatch at case %d.',k);
end
assert(count==147591);
report=struct('status','PASS','finite_alphabet_histories',count, ...
    'fast_branch_histories',fastCount,'plateau_fallback_histories',fallbackCount, ...
    'floating_point_histories',numel(special), ...
    'comparison','Exact equality of all five columns and cycle order', ...
    'elapsed_seconds',toc(timer),'rainflow_path',which('rainflow'), ...
    'rainflow_short_sha256',filehash(fullfile(models,'rainflow_short.m')));
if ~isempty(outputRoot)
    outputRoot=canonical(outputRoot);
    assert(~within(outputRoot,codeRoot),'Output must be outside Code_and_Data.');
    if ~isfolder(outputRoot), mkdir(outputRoot); end
    writejson(fullfile(outputRoot,'rainflow_equivalence.json'),report);
end
disp(report);
end
function s=canonical(s), s=char(java.io.File(char(s)).getCanonicalPath()); end
function yes=within(p,r), yes=strcmpi(p,r)||startsWith(lower(p),[lower(r),filesep]); end
function h=filehash(p)
f=fopen(p,'rb');assert(f>0);c=onCleanup(@()fclose(f));bytes=fread(f,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writejson(p,v)
f=fopen(p,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));
fwrite(f,jsonencode(v,'PrettyPrint',true),'char');
end
