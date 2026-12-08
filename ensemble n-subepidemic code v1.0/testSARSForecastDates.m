function testSARSForecastDates()
% Verify the dates and truth lookup used by both forecast writers, using the bundled data.
previous = pwd;
restoreFolder = onCleanup(@() cd(previous));
cd(fileparts(mfilename('fullpath')));
first = [2003 2 25];
latest = [2003 5 5];
full = load('input/daily-SARS-cases-Singapore-05-05-2003.txt');
holdout = load('input/daily-SARS-cases-Singapore-04-21-2003.txt');
assert(numel(full)==70 && numel(holdout)==56 && isequal(holdout,full(1:56)));

% Sixteen leading/truncated rows still count when locating the end of a 40-row fit.
[dates,lookup,available] = subepidemicForecastDates(first,1,16,40,4,'04-21-2003',latest);
assert(available && isequal(dates(end-4:end),datenum(2003,4,(21:25)')));
observed = getData(0,'daily','SARS','cases','Singapore',1,first,latest,lookup,1,4);
assert(isequal(observed,full(57:60)) && isequal(observed,[2;1;1;1]));

[dates,lookup,available] = subepidemicForecastDates(first,1,0,70,4,'05-05-2003',latest);
assert(~available && isequal(dates(end-3:end),datenum(2003,5,(6:9)')));
assert(isempty(getData(0,'daily','SARS','cases','Singapore',1,first,latest,lookup,1,4,true)));

rejected = false;
try
    subepidemicForecastDates(first,1,0,70,4,'02-25-2003',latest);
catch err
    rejected = strcmp(err.identifier,'SubEpiPredict:SnapshotDateMismatch');
end
assert(rejected);
rejected = false;
try
    getData(0,'daily','SARS','cases','Singapore',1,first,first,[2003 2 26],1,4);
catch err
    rejected = strcmp(err.identifier,'SubEpiPredict:SnapshotDateMismatch');
end
assert(rejected);
fprintf('Singapore SARS forecast dates passed.\n');
end
