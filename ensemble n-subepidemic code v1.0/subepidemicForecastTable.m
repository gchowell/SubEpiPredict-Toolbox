function T = subepidemicForecastTable(dateColumns,DT,observed,medianCurve,lower,upper,modelMedian,predictiveMean)
% Give ranked and ensemble trajectory files the same target keys.
if DT == 365
    dateColumns = dateColumns(:,1);
    dateNames = {'year'};
else
    dateNames = {'year','month','day'};
end
T = array2table([dateColumns observed(:) medianCurve(:) lower(:) upper(:)], ...
    'VariableNames',[dateNames {'data','median','LB','UB'}]);
T = addForecastMedians(T,modelMedian,false);
if nargin>=8, T.predictive_mean = predictiveMean(:); end
end
