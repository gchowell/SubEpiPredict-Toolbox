function relative = relativeWisWeights(scores,code)
% Relative weights for finite, strictly positive calibration WIS.
if code == 2
    relative = min(scores)./scores;
else
    ordered = sort(scores);
    n = numel(ordered);
    lower = ordered(ceil(n/2));
    upper = ordered(floor(n/2)+1);
    scale = lower + (upper-lower)/2;
    relative = exp(-(scores-ordered(1))/scale);
end
end
