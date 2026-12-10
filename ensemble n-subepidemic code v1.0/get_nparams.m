function k=get_nparams(method1,dist1,npatches,flag1,fixI0,onset_fixed,freeMask)
%GET_NPARAMS Count estimated likelihood parameters of one candidate.
%   freeMask is UB > LB in [r, p, a, K, alpha, d] layout. Omit it for
%   default kernel bounds. dist1 selects bootstrap noise and does not enter k.

growth = [true, ismember(flag1,[0 1 2]), ismember(flag1,[2 4]), flag1~=0];
used = [repelem(growth,npatches), ismember(method1,[3 4 5]), method1==5];
if nargin>=7 && ~isempty(freeMask)
    if numel(freeMask)~=numel(used)
        error('SubEpiPredict:ParameterDimensionMismatch','Expected 4*npatches+2 mask entries.');
    end
    used = used & freeMask(:).';
end

k = nnz(used);
k = k + (npatches>1 && onset_fixed==0); % threshold selected on the grid
k = k + (fixI0==0);
k = k + ismember(method1,[0 6]); % profiled Gaussian variance or Laplace scale
end
