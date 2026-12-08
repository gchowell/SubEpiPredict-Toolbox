function testAnnualForecastTable()
% Annual targets keep their calendar year even after a calibration window is trimmed.
dates = subepidemicForecastDates([2000 12 31],365,2,15,4,'12-31-2016',[2020 12 31]);
ymd = datevec(dates);
n = numel(dates);
obs = [(1:15)'; NaN(4,1)];
T = subepidemicForecastTable(ymd(:,1:3),365,obs,ones(n,1),zeros(n,1),2*ones(n,1),ones(n,1));
assert(isequal(T.year,(2002:2020)') && all(isnan(T.data(end-3:end))));
assert(~any(ismember({'month','day'},T.Properties.VariableNames)));
% A daily forecast spanning a leap day retains its full calendar date.
dates = subepidemicForecastDates([2020 2 28],1,0,1,2,'02-28-2020',[2020 3 1]);
ymd = datevec(dates);
T = subepidemicForecastTable(ymd(:,1:3),1,[1;2;3],[1;2;3],[0;0;0],[4;4;4],[1;2;3]);
assert(isequal([T.year T.month T.day],[2020 2 28;2020 2 29;2020 3 1]));
fprintf('Annual forecast table tests passed.\n');
end
