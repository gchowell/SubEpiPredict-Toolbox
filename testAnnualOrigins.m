function testAnnualOrigins()
% Annual fits and origins follow the first observation's anniversary.
% All driver checks use a temporary copy of the bundled Chatham data.
oldDir = pwd;
oldPath = path;
codeDir = fileparts(mfilename('fullpath'));
work = tempname;
mkdir(work);
cleanup = onCleanup(@() restore(oldDir,oldPath,work)); %#ok<NASGU>
addpath(codeDir);
cd(work);
mkdir input
mkdir output
copyfile(fullfile(codeDir,'examples','options_copd.m'),'options.m');
% Rolling evaluation needs scoring enabled even when all dates are skipped.
% The archive also reads the fit settings. Keep both local to this test.
writeLines('options_forecast.m',{ ...
    'function [score,remove,horizon,weight]=options_forecast()'
    'score=1; remove=1; horizon=1; weight=-1;'
    'end'});
writeLines('options_fit_settings.m',{ ...
    'function U=options_fit_settings()'
    'U=struct();'
    'end'});
name = 'yearly-copd-deaths-CHATHAM-12-31-2020.txt';
copyfile(fullfile(codeDir,'input',name),fullfile('input',name));
clear options options_forecast options_fit_settings
rehash
% Disabled scoring shares the RollingInput identifier with invalid origins.
assert(options_forecast()==1,'The temporary scoring settings were not loaded.');

% A valid earlier date must not cause a snapshot write before invalid dates fail.
reject(@() subepidemicRollingForecast({'12-31-2018','01-01-2019'},1,1,-1),'RollingInput');
reject(@() subepidemicRollingForecast(datenum(2019,12,30),1,1,-1),'RollingInput');
reject(@() subepidemicRollingForecast(datenum(2019,12,31)-0.25,1,1,-1),'RollingInput');
assert(numel(dir('input/*.txt')) == 1 && isempty(dir('output/*.mat')));

% Duplicate valid year-ends produce one origin, skipped here because 2021 is unavailable.
evalc('result=subepidemicRollingForecast({''12-31-2020'',''12-31-2020''},1,1,-1);');
assert(size(result.status,1)==1 && result.status(1,2)==21 && result.status(1,5)==0);

first = [2000 12 31];
latest = [2020 12 31];
data = load(fullfile('input',name));
dlmwrite('input/yearly-copd-deaths-CHATHAM-01-01-2019.txt',data(1:20));
reject(@() Run_Fit_subepidemicFramework(1,'01-01-2019'),'SnapshotDateMismatch');
reject(@() subepidemicForecastDates(first,365,3,17,1,'01-01-2019',latest),'SnapshotDateMismatch');
reject(@() subepidemicSnapshotRows(first,365,[2019 12 31],21),'SnapshotDateMismatch');
reject(@() getData(0,'yearly','copd','deaths','CHATHAM',365,first,latest,[2019 1 1],1,1),'TargetDate');
assert(isempty(dir('output/*.mat')));

[dates,lookup,available] = subepidemicForecastDates(first,365,3,17,1,'12-31-2019',latest);
assert(available && isequal(dates(end-1:end),[datenum(2019,12,31);datenum(2020,12,31)]));
truth = getData(0,'yearly','copd','deaths','CHATHAM',365,first,latest,lookup,1,1);
assert(data(20)==144 && truth==146);

% A publication date can fall between anniversaries. Only elapsed rows exist.
assert(subepidemicSnapshotRows(first,365,[2019 1 1],19,[]) == 19);
reject(@() subepidemicSnapshotRows(first,365,[2019 1 1],20,[]),'SnapshotDateMismatch');
anchor = [2020 2 29];
[dates,~,available] = subepidemicForecastDates(anchor,365,2,2,2,'02-28-2023',[2024 2 28]);
ymd = datevec(dates);
assert(~available && isequal(ymd(:,1:3),[2022 2 28;2023 2 28;2024 2 29;2025 2 28]));
reject(@() subepidemicForecastDates(anchor,365,0,5,1,'02-28-2024',[2025 2 28]),'SnapshotDateMismatch');
reject(@() subepidemicForecastDates([2020 3 1],365,0,2,1,'02-29-2021',[2022 3 1]),'SnapshotDateMismatch');
fprintf('PASS testAnnualOrigins\n');
end

function reject(action,code)
try
    action();
catch err
    if strcmp(err.identifier,['SubEpiPredict:' code]), return, end
    rethrow(err)
end
error('Expected SubEpiPredict:%s.',code);
end

function writeLines(file,lines)
fid=fopen(file,'w');
assert(fid>=0,'Cannot write %s.',file);
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end

function restore(oldDir,oldPath,work)
cd(oldDir);
path(oldPath);
clear options options_forecast options_fit_settings
rmdir(work,'s');
end
