function weights = subepidemicEnsembleWeights(weight_type1,AICc,WISC,WISF)
%SUBEPIDEMICENSEMBLEWEIGHTS Weights of the member models of an ensemble.
%   weights = subepidemicEnsembleWeights(weight_type1,AICc,WISC,WISF)
%
%   WISC supplies the calibration WIS of each member in the selected order.
%   The legacy WISF argument is ignored. A rule name can replace its code.
%
%   weight_type1
%     -1  equal weights
%      0  Akaike weights (see below)
%      1  Akaike weights: exp(-(AICc - min(AICc))/2), normalized
%      2  proportional to 1/WISC
%      3  softmax of calibration WIS, scaled by median(WISC)
%
%   Code 0 used to be (1/AICc)/sum(1/AICc). That is not a weight. AICc is
%   defined up to an additive constant, and for the count likelihoods it is
%   a large negative number: four models with AICc near -1,091,960 all got
%   0.25, whatever their differences, and AICc values of mixed sign gave a
%   negative weight and a negative number of curves to sample. Only AICc
%   differences carry information, which is what Akaike weights use. Code 0
%   now returns them and warns once per call
%   (SubEpiPredict:WeightCodeZero); use code 1 to get the same weights
%   without the warning, or -1 for equal weights.
%
%   Codes 2 and 3 require finite, strictly positive calibration WIS.
%
%   See also getensemblesubepidemicmodels, options_forecast

if nargin < 3, WISC=[]; end
weight_type1=ensembleWeightRule(weight_type1);
if ~(isnumeric(AICc) && isreal(AICc) && isvector(AICc) && ~isempty(AICc) && all(isfinite(AICc(:))))
    error('SubEpiPredict:EnsembleWeights', ...
        'AICc must hold one finite value per member model.');
end
AICc = full(double(AICc(:)));
k = numel(AICc);

switch weight_type1
    case -1
        weights = ones(k,1)/k;
    case {0,1}
        if weight_type1==0
            subepidemicWarning('SubEpiPredict:WeightCodeZero', ...
                ['weight_type1 = 0 used 1/AICc, which is not a weight (equal weights for count ', ...
                 'likelihoods, negative weights when AICc changes sign). It now gives Akaike ', ...
                 'weights, as weight_type1 = 1 does.']);
        end
        relativeLikelihood = exp(-(AICc-min(AICc))/2);
        weights = relativeLikelihood/sum(relativeLikelihood);
    case {2,3}
        if ~(isnumeric(WISC) && isreal(WISC) && isvector(WISC) && numel(WISC)==k ...
                && all(isfinite(WISC(:))) && all(WISC(:)>0))
            error('SubEpiPredict:EnsembleWeights','Each selected member needs a finite, positive calibration WIS.');
        end
        relative = relativeWisWeights(double(WISC(:)),weight_type1);
        weights = relative/sum(relative);
end

if ~(all(isfinite(weights)) && all(weights>=0) && abs(sum(weights)-1)<1e-12)
    error('SubEpiPredict:EnsembleWeights', ...
        'The ensemble weights are not finite, nonnegative numbers that sum to 1.');
end
end
