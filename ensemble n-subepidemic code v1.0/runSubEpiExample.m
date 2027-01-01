function R = runSubEpiExample(name,mode)
%RUNSUBEPIEXAMPLE Run a bundled preset without replacing the active options.
%   R = runSubEpiExample('mpx','check') validates inputs without fitting.
%   R = runSubEpiExample('mpx') fits, exports diagnostics and forecasts.
%   R = runSubEpiExample() uses the active options and forecast settings.
% Names match examples/options_<name>.m. Use a fresh session for a fit.
% The drivers close figures and reset toolbox globals. See examples/README.md.
if nargin<1, name='quickstart'; end
if nargin<2, mode='run'; end
if isstring(name) && isscalar(name), name=char(name); end
if isstring(mode) && isscalar(mode), mode=char(mode); end
assert(ischar(mode) && isrow(mode) && any(strcmp(mode,{'check','run'})), ...
    'Use ''check'' or ''run'' as the second argument.');
checkOnly=strcmp(mode,'check');
code=fileparts(mfilename('fullpath'));
presets=fullfile(code,'examples');
list=dir(fullfile(presets,'options_*.m'));
names={list.name};
names=names(~strncmp(names,'options_forecast_',17));
assert(ischar(name) && isrow(name) && (strcmp(name,'quickstart') || ...
    any(strcmp(['options_' name '.m'],names))), ...
    'Unknown example. Use quickstart or a name from examples/README.md.');
if strcmp(name,'quickstart')
    fitFile=fullfile(code,'options.m');
    forecastFile=fullfile(code,'options_forecast.m');
else
    fitFile=fullfile(presets,['options_' name '.m']);
    partner=name;
    if strcmp(name,'ebolaUganda2022'), partner='ebola_uganda2022'; end
    forecastFile=fullfile(presets,['options_forecast_' partner '.m']);
end

previous=pwd;
oldPath=path;
oldRng=rng;
if checkOnly
    work=tempname;
else
    parent=fullfile(code,'output');
    if ~isfolder(parent), mkdir(parent); end
    [~,suffix]=fileparts(tempname(parent));
    work=fullfile(parent,[name '-' suffix]);
    fprintf('Example directory: %s\n',work);
end
[ok,msg]=mkdir(work);
assert(ok && isempty(msg),'Cannot create a new example directory. %s',msg);
cleanup=onCleanup(@() restore(previous,oldPath,oldRng,work,checkOnly)); %#ok<NASGU>
addpath(code);
cd(work);
work=pwd;
mkdir input
mkdir output
copyfile(fitFile,'options.m');
copyfile(fullfile(code,'options_fit_settings.m'),'options_fit_settings.m');
clear options options_fit_settings options_forecast
rehash
assert(strcmp(which('options'),fullfile(work,'options.m')) && ...
    strcmp(which('options_fit_settings'),fullfile(work,'options_fit_settings.m')), ...
    'The example did not load its own settings.');
R=readPreset(name);
S=R.options;
if any(strcmp(name,{'mpx','yearly'}))
    fprintf('Calendar and scoring demonstration only. All follow-up increments in this file equal 10.\n');
end
R.settings=subepidemicFitSettings();
freq={'daily','weekly','yearly'};
frequency=freq{[1 7 365]==S.DT};
prefix=strcat(frequency,'-',R.disease,'-',R.datatype,'-',R.region,'-');
if S.cumulative1, prefix=['cumulative-' prefix]; end
R.trainingFile=[prefix R.origin '.txt'];
copyfile(fullfile(code,'input',R.trainingFile),fullfile('input',R.trainingFile));
data=load(fullfile('input',R.trainingFile));
assert(isnumeric(data) && all(isfinite(data(:))) && isscalar(S.outbreakx) && ...
    S.outbreakx<=size(data,2),'Invalid data or area column for %s.',name);
series=data(:,S.outbreakx);
if S.cumulative1, series=[series(1);diff(series)]; end
% Truncate after differencing. Count initial zeros in the calendar only.
y=series(max(1,end-S.calibrationperiod1+1):end);
firstPositive=find(y>0,1);
assert(~isempty(firstPositive),'No positive observations in %s.',name);
y=y(firstPositive:end);
R.rows=numel(y);
assert(R.rows>=2 && (S.npatches_fixed==1 || R.rows>=10),'Insufficient calibration data for %s.',name);
[lo,hi]=subepidemicSearchSpace(S.npatches_fixed,y,S.flag1,S.method1,R.settings,S.onset_fixed);
R.k=get_nparams(S.method1,S.dist1,S.npatches_fixed,S.flag1,1,S.onset_fixed,hi>lo);
assert(R.rows>R.k+2,'Largest model in %s needs more than %d observations for finite AICc.',name,R.k+2);

available=subepidemicSnapshotRows(R.first,S.DT,R.last)>size(data,1);
if isfile(forecastFile)
    copyfile(forecastFile,'options_forecast.m');
else
    % Presets without a dedicated partner use four steps and equal weights.
    writeForecast(available);
end
clear options_forecast
rehash
assert(strcmp(which('options_forecast'),fullfile(work,'options_forecast.m')), ...
    'The example did not load its own forecast options.');
[score,~,R.horizon,weight]=options_forecast();
[R.weightCode,R.rule]=ensembleWeightRule(weight);
assert(isscalar(R.horizon) && isfinite(R.horizon) && R.horizon>0 && R.horizon==fix(R.horizon), ...
    'The example requires a positive integer forecast horizon.');
[calendar,lookup,followup]=subepidemicForecastDates(R.first,S.DT,numel(series)-R.rows, ...
    R.rows,R.horizon,R.origin,R.last);
R.dates=calendar(R.rows+1:end);
R.scored=logical(score) && followup;
R.observed=[];
R.verificationFile='';
if R.scored
    R.verificationFile=[prefix datestr(datenum(R.last),'mm-dd-yyyy') '.txt'];
    copyfile(fullfile(code,'input',R.verificationFile),fullfile('input',R.verificationFile));
    R.observed=getData(S.cumulative1,frequency,R.disease,R.datatype,R.region, ...
        S.DT,R.first,R.last,lookup,S.outbreakx,R.horizon);
    assert(numel(R.observed)==R.horizon && all(isfinite(R.observed)), ...
        'The verification file must cover every target.');
    window=R.settings.baselineWindow;
    if isempty(window), window=1+6*(S.DT==1); end
    baseline=subepidemicBaselineForecast(y,R.horizon,window);
    R.expectedBaselineMAE=mean(abs(R.observed-baseline.point));
end
fprintf('%s | %d rows | k = %d | B = %d | %d steps | %s | scored = %d\n', ...
    name,R.rows,R.k,S.B,R.horizon,R.rule,R.scored);
if checkOnly, return, end

R.folder=work;
fit=Run_Fit_subepidemicFramework(S.outbreakx,R.origin);
if ~fit.success, error('SubEpiPredict:ExampleFit','Fit skipped. %s',fit.reason); end
R.fitRunId=fit.runId;
R.fitDir=fullfile(work,fit.archiveDir);
R.fitScores=plotFit_subepidemicFramework(S.outbreakx,R.origin);
plotRankings_subepidemicFramework(S.outbreakx,R.origin);
[R.ranked,R.ensembles,R.baseline,R.byHorizon,R.atLead,issued]= ...
    plotForecast_subepidemicFramework(S.outbreakx,R.origin,R.horizon,R.weightCode,fit.runId);
R.forecastDir=fullfile(work,issued);
info=jsondecode(fileread(fullfile(R.forecastDir,'manifest.json')));
assert(strcmp(info.fitRunId,R.fitRunId) && strcmp(info.origin,R.origin) && ...
    info.horizon==R.horizon && info.weight_type1==R.weightCode && info.scored==R.scored, ...
    'Unexpected forecast archive.');
if R.scored
    assert(~isempty(R.baseline) && abs(R.baseline(1)-R.expectedBaselineMAE)<1e-8, ...
        'Baseline MAE does not match the held-out observations.');
    R.summary=R.byHorizon(R.byHorizon(:,2)==R.horizon,:);
else
    assert(isempty(R.baseline) && isempty(R.byHorizon),'Unexpected scores without follow-up.');
    R.summary=[];
end
save(fullfile(work,'experiment.mat'),'R');
fprintf('Forecast archive: %s\n',R.forecastDir);
end

function R=readPreset(name)
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
[isCum,col,origin,region,disease,kind,dt,first,last,starts,top,B,flag]=options();
S=struct('method1',method1,'dist1',dist1,'npatches_fixed',npatches_fixed, ...
    'onset_fixed',onset_fixed,'smoothfactor1',smoothfactor1,'calibrationperiod1',calibrationperiod1, ...
    'cumulative1',isCum,'outbreakx',col,'DT',dt,'numstartpoints',starts, ...
    'topmodelsx',top,'B',B,'flag1',flag);
subepidemicCheckSettings(S);
R=struct('name',name,'origin',origin,'region',region,'disease',disease, ...
    'datatype',kind,'first',first,'last',last,'options',S);
end

function writeForecast(scored)
fid=fopen('options_forecast.m','wt');
assert(fid>=0,'Cannot write the example forecast options.');
finish=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'function [score,remove,horizon,weight]=options_forecast()\n');
fprintf(fid,'score=%d; remove=1; horizon=4; weight=-1;\nend\n',scored);
end

function restore(previous,oldPath,oldRng,work,checkOnly)
cd(previous);
path(oldPath);
clear options options_forecast options_fit_settings
rng(oldRng);
if checkOnly, rmdir(work,'s'); end
end
