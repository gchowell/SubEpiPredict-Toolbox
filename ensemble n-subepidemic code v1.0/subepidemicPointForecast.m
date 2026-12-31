function [point,predictiveMean,limits] = subepidemicPointForecast(draws,weights)
%SUBEPIDEMICPOINTFORECAST Issued median and mean of predictive draws.
% Each row is a target. Ensemble weights refer to the predictive columns.
% Clip the median after interpolation, just as in computeQuantiles. For the
% mean, clip each draw before averaging. limits retains the raw 2.5%, 50%
% and 97.5% quantiles for the existing trajectory columns.
if nargin<2, weights=[]; end
if nargout>2
    probs=[0.025 0.5 0.975];
else
    probs=0.5;
end
if isempty(weights)
    limits=quantile(draws,probs,2);
else
    limits=subepidemicWeightedQuantile(draws,probs,weights);
end
point=limits(:,probs==0.5);
point(point<0)=0;
if nargout<2, return; end

% Match the quantile calculation when a row has missing draws.
if isempty(weights), weights=ones(size(draws,2),1); end
w=double(weights(:));
x=double(draws);
x(x<0)=0;
missing=isnan(x);
if any(missing(:))
    x(missing)=0;
    predictiveMean=(x*w)./(double(~missing)*w);
else
    predictiveMean=(x*w)/sum(w);
end
end
