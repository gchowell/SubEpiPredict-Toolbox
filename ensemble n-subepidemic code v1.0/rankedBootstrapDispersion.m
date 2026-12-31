function [factor1,info] = rankedBootstrapDispersion(data,bestfit,numparams,dispersionMethod)
%RANKEDBOOTSTRAPDISPERSION Variance-to-mean ratio for least squares with dist1=2.
%   Pass raw calibration incidence, the accepted mean on the observation
%   scale and the rank's bound-aware least-squares count from get_nparams.
%   That count includes one profiled variance. The initial count is fixed.
%   Store factor1 with the rank for both resampling and predictive noise.
if nargin<4, dispersionMethod='pearson'; end
if ~(isnumeric(numparams) && isscalar(numparams) && isreal(numparams) && ...
        isfinite(numparams) && numparams>=1 && numparams==fix(numparams))
    error('rankedBootstrapDispersion:Count','Expected the least-squares parameter count including variance.');
end
numModelParams = numparams-1;
switch dispersionMethod
    case 'pearson'
        [phi,info] = estimatePearsonDispersion(data,bestfit,numModelParams,1,true,0.5);
    case 'legacy'
        % Preserve the original 1:(n-7) windows and positive-ratio filter.
        % nUsed counts windows in this mode. No residual degrees of freedom.
        ratios = getMeanVarianceRatio(data(:),7,2);
        if ~isempty(ratios), ratios = ratios(ratios(:,1)>0,1); end
        if isempty(ratios), phi = NaN; else, phi = mean(ratios); end
        info = struct('nUsed',numel(ratios),'dof',NaN,'minMean',NaN, ...
            'excludedSmallMean',NaN,'excludedFixed',0);
    otherwise
        error('rankedBootstrapDispersion:Method','Choose ''pearson'' or ''legacy''.');
end
% AddPoissonError uses factor1 directly for dist1=2. Exactly 1 selects
% Poisson draws while preserving the requested distribution in file names.
fallback = ~isfinite(phi) || phi<=1;
if fallback, factor1 = 1; else, factor1 = phi; end
info.method = dispersionMethod;
info.numModelParams = numModelParams;
info.phi = phi;
info.factor1 = factor1;
info.poissonFallback = fallback;
end
