function R = runSARSForecast(mode)
%RUNSARSFORECAST Score a 14-day forecast of Singapore SARS cases in 2003.
%   R = runSARSForecast()         Fit through April 21 and score April 22 to May 5.
%   R = runSARSForecast('check')  Check settings, data and dates without fitting.
% Run from a fresh MATLAB session. The drivers close figures and reset toolbox
% globals. An existing parallel pool is used if available. Each full run keeps
% its options, data and results under output/SARS-*. No user options are edited.

if nargin==0, mode='run'; end
assert(any(strcmp(mode,{'run','check'})),'Use runSARSForecast() or runSARSForecast(''check'').');
checkOnly=strcmp(mode,'check');
codeDir=fileparts(mfilename('fullpath'));
previous=pwd;
oldPath=path;
oldRng=rng;
if checkOnly
    work=tempname;
else
    parent=fullfile(codeDir,'output');
    if ~isfolder(parent), mkdir(parent); end
    [~,suffix]=fileparts(tempname(parent));
    work=fullfile(parent,['SARS-' suffix]);
    fprintf('Experiment folder: %s\n',work);
end
[ok,msg]=mkdir(work);
assert(ok && isempty(msg),'Could not create a new experiment folder: %s',msg);
cleanup=onCleanup(@() restore(previous,oldPath,oldRng,work,checkOnly)); %#ok<NASGU>
addpath(codeDir);
cd(work);
mkdir input
mkdir output

% Use the bundled example and explicit scoring, even when the user normally
% issues unscored forecasts. Keep the later snapshot out of the fit call.
R.origin='04-21-2003';
R.horizon=14;
prefix='daily-SARS-cases-Singapore-';
originFile=[prefix R.origin '.txt'];
latestFile=[prefix '05-05-2003.txt'];
copyfile(fullfile(codeDir,'input',originFile),fullfile('input',originFile));
copyfile(fullfile(codeDir,'input',latestFile),fullfile('input',latestFile));
copyfile(fullfile(codeDir,'examples','options_SARSsingapore2003.m'),'options.m');
writeLines('options_forecast.m',{ ...
    'function [score,remove,horizon,weight]=options_forecast()'
    'score=1; remove=1; horizon=14; weight=-1;'
    'end'});
usePool=~checkOnly && exist('gcp','file')==2 && ~isempty(gcp('nocreate'));
writeLines('options_fit_settings.m',{ ...
    'function U=options_fit_settings()'
    sprintf('U=struct(''rngSeed'',1,''useParallel'',logical(%d),''baselineWindow'',7,''plotThresholdSensitivity'',true);',usePool)
    'end'});
clear options options_forecast options_fit_settings
rehash

[isCumulative,area,~,region,disease,kind,dt,first,last,~,~,B]=options();
[score,~,h,weight]=options_forecast();
settings=subepidemicFitSettings();
assert(score==1 && h==R.horizon && weight==-1 && settings.rngSeed==1 && ...
    settings.baselineWindow==7 && settings.plotThresholdSensitivity,'The local experiment settings were not loaded.');
training=load(fullfile('input',originFile));
series=load(fullfile('input',latestFile));
assert(isequal(size(training),[56 1]) && isequal(size(series),[70 1]) && ...
    isequal(training,series(1:56)),'The two Singapore SARS snapshots must share the first 56 days.');
[dates,lookup,available]=subepidemicForecastDates(first,dt,0,56,h,R.origin,last);
R.dates=dates(57:end);
assert(available && isequal(R.dates,(datenum(2003,4,22):datenum(2003,5,5))'), ...
    'Unexpected SARS verification dates.');
R.observed=getData(isCumulative,'daily',disease,kind,region,dt,first,last,lookup,area,h);
assert(isequal(R.observed,series(57:end)),'Verification counts do not match the final 14 rows.');
R.expectedBaselineMAE=mean(abs(R.observed-mean(training(end-6:end))));
R.bootstrapPerRank=B;
fprintf('Singapore SARS: 56 training days, 14 held-out days. Baseline MAE %.6f.\n',R.expectedBaselineMAE);
if checkOnly, return, end

R.folder=work;
fit=Run_Fit_subepidemicFramework(area,R.origin);
if ~fit.success, error('SubEpiPredict:SARSFit','Fit skipped. %s',fit.reason); end
R.fitRunId=fit.runId;
R.fitDir=fullfile(work,fit.archiveDir);
[R.ranked,R.ensembles,R.baseline,R.byHorizon,R.atLead,issued]= ...
    plotForecast_subepidemicFramework(area,R.origin,h,weight,fit.runId);
R.forecastDir=fullfile(work,issued);
info=jsondecode(fileread(fullfile(R.forecastDir,'manifest.json')));
assert(info.scored && strcmp(info.fitRunId,fit.runId) && strcmp(info.origin,R.origin) && info.horizon==h, ...
    'The forecast must be scored and linked to this fit.');
assert(~isempty(R.baseline) && abs(R.baseline(1)-R.expectedBaselineMAE)<1e-9, ...
    'The scored baseline differs from the seven-day training mean benchmark.');

% Check what actually reached the trajectory CSV, including the date keys.
files=dir(fullfile(R.forecastDir,'ranked(1)-*.csv'));
assert(numel(files)==1,'Expected one first-ranked forecast in the archive.');
trajectory=readmatrix(fullfile(R.forecastDir,files(1).name));
ymd=datevec(R.dates);
assert(isequal(trajectory(end-h+1:end,1:4),[ymd(:,1:3) R.observed]), ...
    'The exported target dates or observations differ from the holdout.');
scores=R.byHorizon;
codes=[0;1];
if size(R.ranked,1)==2, codes=[codes;2;102]; end
expected=[repelem(codes,h,1) repmat((1:h)',numel(codes),1)];
assert(~isempty(scores) && isequal(sortrows(scores(:,1:2)),expected) && all(isfinite(scores(:,6))), ...
    'Expected a finite WIS for every model and horizon, including the baseline.');
final=scores(scores(:,2)==h,:);
R.summary=array2table(final,'VariableNames', ...
    {'ModelCode','Days','MAE','MSE','Coverage95Pct','WIS','RelativeWIS'});
writetable(R.summary,fullfile(work,'scores_14day.csv'));
save(fullfile(work,'experiment.mat'),'R');
fprintf('Results saved in %s\n',work);
end

function writeLines(file,lines)
fid=fopen(file,'w');
assert(fid>=0,'Cannot write %s.',file);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',lines{:});
end

function restore(previous,oldPath,oldRng,work,checkOnly)
cd(previous);
path(oldPath);
clear options options_forecast options_fit_settings
rng(oldRng);
if checkOnly, rmdir(work,'s'); end
end
