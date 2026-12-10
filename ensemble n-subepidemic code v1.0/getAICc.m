function [AICc,part1,part2,numparams,nEff]=getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed,fvalAdjust,freeMask)
%GETAICC Corrected Akaike information criterion of an n-sub-epidemic fit.
%   [AICc,part1,part2,numparams,nEff] = getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed)
%   [...] = getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed,fvalAdjust,freeMask)
%
%   fval        objective at the fit, as subepidemicObjective.m returns it:
%               the sum of squares (method1 = 0), the sum of absolute
%               deviations (method1 = 6), or the negative log-likelihood
%               without its data-only term (method1 = 1, 3, 4, 5)
%   freeMask    optional logical vector UB > LB for the fitted candidate
%   n           number of points of the fitted series
%   fvalAdjust  amount that completes fval to the likelihood of the points
%               that carry information, from subepidemicAICcAdjustment.m.
%               Omitted or empty: 0.
%
%   AICc = part1 + part2
%     part1 = -2 log L of the informative points (complete likelihood)
%         method1 = 0        nEff*log(S/nEff) + nEff*log(2*pi) + nEff   (Gaussian, variance S/nEff)
%         method1 = 6        2*nEff*log(2*S/nEff) + 2*nEff              (Laplace, scale S/nEff)
%         method1 = 1,3,4,5  2*S                                         (Poisson, negative binomial)
%       with S = fval + fvalAdjust
%     part2 = 2k + 2k(k+1)/(nEff-k-1), k = numparams (get_nparams.m)
%     nEff  = n - 1 when fixI0 = 1 (the toolbox always fits with fixI0 = 1),
%             n when fixI0 = 0
%
%   The first observation initializes the trajectory. With fixI0=1,
%   nEff=n-1. Negative-binomial fval already excludes the initial count.
%   If nEff<=k+1, the small-sample correction is undefined and AICc is Inf.
%
%   See also get_nparams, subepidemicAICcAdjustment

%flag 0=GGM 1=GLM 2=GRM 3=Logistic 4=RIC 5=Gompertz

if nargin<9 || isempty(fvalAdjust)
    fvalAdjust=0;
end

% The number of estimated parameters comes from get_nparams.m, so the count is
% defined in one place. (Until December 2026 it was repeated here.)
if nargin<10, freeMask=[]; end
numparams=get_nparams(method1,dist1,npatches,flag1,fixI0,onset_fixed,freeMask);

nEff=n;
if ~isempty(fixI0) && fixI0==1
    nEff=n-1;
end

if nEff-numparams-1<=0
    AICc=Inf;
    part1=NaN;
    part2=Inf;
    return
end

part2=2*numparams + (2*numparams*(numparams+1))/(nEff-numparams-1);

S=fval+fvalAdjust;

if (method1==0 || method1==6) && S<0
    % Taking the first point out of a sum of squares or of absolute deviations
    % cannot leave less than zero, except by rounding.
    if S<-1e-9*max(1,abs(fval))
        error('SubEpiPredict:AICcAdjustment', ...
            'fvalAdjust = %g removes more than the objective holds (fval = %g).',fvalAdjust,fval);
    end
    S=0;
end

switch method1

    case 0

        part1=nEff*log(S/nEff) + nEff*log(2*pi) + nEff;

    case 6

        part1=2*nEff*log(2*S/nEff) + 2*nEff;

    otherwise

        part1=2*S;

end

AICc=part1+part2;

end
