function T = subepidemicForecastTable(dateColumns,DT,observed,medianCurve,lower,upper,modelMedian)
% Give ranked and ensemble trajectory files the same target keys.
if DT == 365
    dateColumns = dateColumns(:,1);
    dateNames = {'year'};
else
    dateNames = {'year','month','day'};
end
T = array2table([dateColumns observed(:) medianCurve(:) lower(:) upper(:)], ...
    'VariableNames',[dateNames {'data','median','LB','UB'}]);
T = addForecastMedians(T,modelMedian,true);
end
