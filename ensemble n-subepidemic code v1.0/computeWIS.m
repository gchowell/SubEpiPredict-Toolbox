function [WISC,WISFS,quantilesc1,quantilesf1,atLead] = computeWIS(data1,datalatest,curvesforecasts2,forecastingperiod,weights2)
% Score the issued quantiles after truncation at zero, including the median.
% WISFS(h,2) is mean WIS over forecast leads 1 through h.
if nargin < 5, weights2 = []; end
atLead = zeros(0,1);
n = size(data1,1);
[quantilesc1,quantilesf1,levels] = computeQuantiles(data1,curvesforecasts2,forecastingperiod,weights2);
WISC = mean(wisFromQuantiles(quantilesc1,datalatest(1:n,2),levels));
WISFS = [];
if forecastingperiod > 0
    lead = (1:forecastingperiod)';
    atLead = wisFromQuantiles(quantilesf1,datalatest(n+lead,2),levels);
    WISFS = [lead, cumsum(atLead)./lead];
end
end
