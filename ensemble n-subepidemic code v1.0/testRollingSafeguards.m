function testRollingSafeguards()
%TESTROLLINGSAFEGUARDS Exercise fit, reuse, resumption and forecast validation.
% Run in a fresh MATLAB session. The drivers close figures and reset globals.
% All data, options, saved fits and forecasts live in a disposable directory.
% Fixed GGM parameters exercise the real screen, bootstrap, forecast and
% scoring code without invoking MultiStart or requiring a parallel pool.
assert(isempty(findall(0,'Type','figure')), ...
    'Run testRollingSafeguards in a fresh session so open figures are preserved.');
oldDir=pwd;
oldPath=path;
oldRng=rng;
oldVisibility=get(0,'DefaultFigureVisible');
folder=tempname;
mkdir(folder);
cleanup=onCleanup(@() restore(oldDir,oldPath,oldRng,oldVisibility,folder)); %#ok<NASGU>
set(0,'DefaultFigureVisible','off');
addpath(fileparts(mfilename('fullpath')));
cd(folder);
mkdir input
mkdir output
writeSettings();
clear options options_fit_settings options_forecast
rehash

% Three ranked models, including a middle file that is easy to overlook.
y=[2 3 3 5 8 10 12 15 19 24 22 20 18 16 12 8 5 3 3 2]';
future=[2 2 2 2 4 100]';
snapshots(y,future);
evalc('outcome=Run_Fit_subepidemicFramework(1,''01-20-2020'');');
assert(outcome.success && outcome.area==1 && ~isempty(outcome.runId));
record=oneFile('complete-*.mat');
screen=oneFile('ABC-*.mat');
middle=oneFile('modified*-rank-2.mat');
first=checkSet(record,screen,y);
assert(strcmp(first.fitRunId,outcome.runId));

% Identical inputs reuse the fit. Revised verification data change scores
% but leave the original calibration and all member identities intact.
R=rolling(2);
future(1)=22;
snapshots(y,future);
updated=rolling(2);
assert(~isequaln(R.scores,updated.scores));
same=checkSet(record,screen,y);
assert(strcmp(same.fitRunId,first.fitRunId));

% Revised calibration under the same filename must cause a new fit.
y(end)=10;
snapshots(y,future);
rejectForecast();
rolling(1);
revised=checkSet(record,screen,y);
assert(~strcmp(first.fitRunId,revised.fitRunId));
assert(~isequal(first.calibrationFingerprint,revised.calibrationFingerprint));
fprintf('PASS  Calibration revisions refit. Verification revisions only rescore.\n');

% Same data, settings and seed. An older middle rank or screen is still
% from a different run and must never be combined with the new files.
copyfile(middle,'oldRank.mat');
copyfile(screen,'oldScreen.mat');
rolling(1,true);
fresh=checkSet(record,screen,y);
assert(~strcmp(fresh.fitRunId,revised.fitRunId));
assert(isequal(fresh.calibrationFingerprint,revised.calibrationFingerprint));
copyfile('oldRank.mat',middle,'f');
rejectForecast();
rolling(1);
recovered=checkSet(record,screen,y);
assert(~strcmp(recovered.fitRunId,fresh.fitRunId));
copyfile('oldScreen.mat',screen,'f');
rejectForecast();
rolling(1);
checkSet(record,screen,y);
fprintf('PASS  Mixed ranks and mismatched screening results are rejected and rebuilt.\n');

% Block the second rank write. The first rank must change, but even if
% old files are still present there must be no published completion record.
before=load(record,'fitRunId');
delete(middle);
mkdir(middle);
try
    evalc('outcome=Run_Fit_subepidemicFramework(1,''01-20-2020'');');
catch
    outcome=struct('success',false);
end
rmdir(middle);
partial=load(oneFile('modified*-rank-1.mat'),'fitRunId');
assert(~outcome.success && ~strcmp(partial.fitRunId,before.fitRunId));
assert(exist(record,'file')~=2);
copyfile('oldRank.mat',middle);
rejectForecast();
rolling(1);
checkSet(record,screen,y);
% Record absent or damaged despite a complete, internally consistent fit.
delete(record);
rejectForecast();
rolling(1);
checkSet(record,screen,y);
writeLines(record,{'incomplete'});
rejectForecast();
rolling(1);
checkSet(record,screen,y);
fprintf('PASS  Interrupted writes and missing or corrupt completion records trigger refitting.\n');

% The fit driver warns and skips after trimming to eight usable counts.
% Files from a previous fit must not supply scores for this origin.
snapshots([zeros(12,1); (1:8)'],future);
R=rolling(0,true);
assert(~isempty(R.notes{1}) && isempty(R.scores) && isempty(R.summary));
assert(exist(record,'file')~=2);
evalc('outcome=Run_Fit_subepidemicFramework(1,''01-20-2020'');');
assert(~outcome.success && outcome.area==1 && ~isempty(outcome.reason));
fprintf('PASS  A skipped refit yields an explicit reason and zero score rows.\n');
fprintf('PASS testRollingSafeguards\n');
end

function R=rolling(expected,force)
if nargin<2, force=false; end
evalc('R=subepidemicRollingForecast({''01-20-2020''},3,1,-1,''quiet'',true,''refit'',force);');
assert(R.status(1,4)==expected && R.status(1,5)==double(expected~=0), ...
    'Unexpected fit or scoring status %s. %s',mat2str(R.status(1,4:5)),R.notes{1});
if expected~=0
    % Three ranks, two ensembles and a baseline at three leads.
    assert(size(R.scores,1)==18 && all(isfinite(R.scores(:,7))));
end
end

function rejectForecast()
try
    evalc('plotForecast_subepidemicFramework(1,''01-20-2020'',3,-1);');
catch err
    if strcmp(err.identifier,'SubEpiPredict:IncompleteFit'), return, end
    rethrow(err)
end
error('Direct forecasting accepted an incomplete or mismatched run.');
end

function marker=checkSet(record,screen,y)
marker=load(record);
assert(~isempty(marker.fitRunId) && ~isempty(marker.calibrationFingerprint));
assert(marker.topmodelsx==3);
abc=load(screen,'fitRunId','calibrationFingerprint');
assert(strcmp(marker.fitRunId,abc.fitRunId));
assert(isequal(marker.calibrationFingerprint,abc.calibrationFingerprint));
for j=1:3
    rank=load(oneFile(sprintf('modified*-rank-%d.mat',j)), ...
        'fitRunId','calibrationFingerprint','rank1','data1');
    assert(rank.rank1==j && strcmp(rank.fitRunId,marker.fitRunId));
    assert(isequal(marker.calibrationFingerprint,rank.calibrationFingerprint));
    assert(isequal(rank.data1(:,2),y));
end
end

function file=oneFile(pattern)
matches=dir(fullfile('output',pattern));
assert(numel(matches)==1,'Expected a single file matching %s.',pattern);
file=fullfile('output',matches(1).name);
end

function snapshots(y,future)
allRows=[y; future]; %#ok<NASGU>
save('input/daily-demo-cases-test-01-20-2020.txt','y','-ascii');
save('input/daily-demo-cases-test-01-26-2020.txt','allRows','-ascii');
end

function writeSettings()
writeLines('options.m',{ ...
    'function [cum,area,stamp,region,disease,kind,dt,start,stop,n,top,B,flag]=options()'
    'global method1 npatches_fixed onset_fixed dist1 smoothfactor1 calibrationperiod1'
    'cum=0; area=1; stamp=''01-20-2020''; region=''test''; disease=''demo''; kind=''cases''; dt=1;'
    'start=[2020 1 1]; stop=[2020 1 26]; n=1; top=3; B=2; flag=0;'
    'method1=1; dist1=1; npatches_fixed=3; onset_fixed=1; smoothfactor1=1; calibrationperiod1=20;'
    'end'});
writeLines('options_fit_settings.m',{ ...
    'function U=options_fit_settings()'
    'U=struct(''useParallel'',false,''rLB'',2,''rUB'',2,''pLB'',0,''pUB'',0,''rngSeed'',1);'
    'end'});
writeLines('options_forecast.m',{ ...
    'function [getperformance,deletetempfiles,horizon,weights]=options_forecast()'
    'getperformance=1; deletetempfiles=1; horizon=3; weights=-1;'
    'end'});
end

function writeLines(file,lines)
fid=fopen(file,'w');
assert(fid>=0,'Cannot write temporary file %s.',file);
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end

function restore(oldDir,oldPath,oldRng,oldVisibility,folder)
close all
set(0,'DefaultFigureVisible',oldVisibility);
cd(oldDir);
path(oldPath);
clear options options_fit_settings options_forecast
rng(oldRng);
rmdir(folder,'s');
end
