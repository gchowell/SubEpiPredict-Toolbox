function steps = pointCoverageAtLead(issued,observed,point)
observed = observed(:);
lower = issued(:,2); upper = issued(:,22);
coverage = 100*double(observed>=lower & observed<=upper);
coverage(~isfinite(observed) | ~isfinite(lower) | ~isfinite(upper)) = NaN;
steps = [abs(observed-point(:)) coverage];
end
