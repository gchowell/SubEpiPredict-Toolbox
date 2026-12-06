function wis = wisFromQuantiles(quantiles, observed, levels)
% WIS per target from the 23 issued quantiles (11 central intervals and median).
% Quantiles are rows by levels. Twice the mean quantile loss equals WIS.
observed = observed(:);
levels = levels(:)';
assert(numel(levels)==23 && isequal(size(quantiles),[numel(observed),23]), ...
    'Expected one row of 23 quantiles per observation.');
err = observed - quantiles;
loss = (levels - (err < 0)) .* err;
wis = 2 * mean(loss,2);
end
