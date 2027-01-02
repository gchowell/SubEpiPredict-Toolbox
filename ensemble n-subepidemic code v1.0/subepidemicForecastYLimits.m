function bounds = subepidemicForecastYLimits(history,targets,lower,point,upper)
%SUBEPIDEMICFORECASTYLIMITS Include observed misses in the forecast panel.
% Use only finite values. Targets may be empty or contain gaps. Retain
% zero as the baseline unless a correction reduces a count below zero.
values = [0; history(:); targets(:); lower(:); point(:); upper(:)];
values = values(isfinite(values));
bounds = 1.2 * [min(values) max(values)];
if bounds(2) == 0
    bounds(2) = 1;
end
end
