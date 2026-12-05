function [AICc,part1,part2,numparams,nEff]=getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed,fvalAdjust)
%GETAICC Corrected Akaike information criterion of an n-sub-epidemic fit.
%   [AICc,part1,part2,numparams,nEff] = getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed)
%   [...] = getAICc(method1,dist1,npatches,flag1,fixI0,fval,n,onset_fixed,fvalAdjust)
%
%   fval        objective at the fit, as subepidemicObjective.m returns it:
%               the sum of squares (method1 = 0), the sum of absolute
%               deviations (method1 = 6), or the negative log-likelihood
%               without its data-only term (method1 = 1, 3, 4, 5)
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
%   Fit revision m3 (December 2026), following GrowthPredict and
%   QuantDiffForecast, so that the AICc is the same quantity in the four
%   toolboxes and is comparable across estimation methods:
%
%   1. Least squares uses the complete Gaussian log-likelihood. Before:
%      n*log(SSE), which leaves out -n*log(n) + n*log(2*pi) + n.
%   2. The count likelihoods include the term that depends only on the data,
%      sum(log(y!)), through fvalAdjust. Before: 2*fval without it, a large
%      negative number for large counts.
%   3. The first point does not count. The model starts at the first
%      observation (I0), so its first fitted value is that observation
%      whatever the parameters are: the point carries no information about
%      them. The sample size is nEff = n - 1 in the fit term, in the
%      small-sample term and in the requirement nEff > k + 1, and fvalAdjust
%      takes the term of that point out of fval. That term is zero when the
%      fitted series starts at the first observation; it is not zero when
%      least squares or absolute deviations are fitted to a moving average
%      (smoothfactor1 > 1), whose first value differs from the first
%      observation.
%
%   Effect on ranking within one run (all candidates share the series and the
%   method). Changes 1 and 2 add the same constant to every candidate, so AICc
%   differences, relative likelihoods and Akaike weights do not change.
%   Change 3 changes differences slightly (a factor (n-1)/n in the fit term of
%   methods 0 and 6, the small-sample term, and for the negative binomial the
%   first-point term, which depends on alpha), so close rankings can change.
%   A candidate needs one more data point than before.
%
%   part1 is now -2 log L for every method: for method1 = 6 the term 2*nEff
%   moved from part2 to part1.
%
%   A call without fvalAdjust applies nEff and the complete Gaussian and
%   Laplace formulas, but not the data term of the count likelihoods and not
%   the removal of the first-point term.
%
%   Revision h. The small-sample term 2k(k+1)/(nEff-k-1) is defined only for
%   nEff > k+1. At nEff = k+1 it is infinite and below that it is NEGATIVE, so
%   a model with more parameters than the data can support was rewarded. Such
%   a model gets AICc = Inf and can never be ranked ahead of a valid one. The
%   screen (fittingModifiedLogisticFunctionPatchABC.m) does not fit it at all.
%
%   See also get_nparams, subepidemicAICcAdjustment

%flag 0=GGM 1=GLM 2=GRM 3=Logistic 4=RIC 5=Gompertz

if nargin<9 || isempty(fvalAdjust)
    fvalAdjust=0;
end

% The number of estimated parameters comes from get_nparams.m, so the count is
% defined in one place. (Until December 2026 it was repeated here.)
numparams=get_nparams(method1,dist1,npatches,flag1,fixI0,onset_fixed);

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
