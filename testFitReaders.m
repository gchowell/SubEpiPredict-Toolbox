function testFitReaders()
%TESTFITREADERS Check completion and source data before reporting any rank.
% Run in a fresh MATLAB or Octave session. The examples use fixed GGM
% parameters and normal noise, with no need for an optimization solver.
assert(isempty(findall(0,'Type','figure')),'Run testFitReaders in a fresh session.');
folder=tempname;
mkdir(folder);
oldDir=pwd; oldPath=path; oldRng=rng; oldVisibility=get(0,'DefaultFigureVisible');
cleanup=onCleanup(@() restore(oldDir,oldPath,oldRng,oldVisibility,folder)); %#ok<NASGU>
set(0,'DefaultFigureVisible','off');
addpath(fileparts(mfilename('fullpath')));
cd(folder);
mkdir input
mkdir output
writeLines('options.m',{ ...
    'function [cum,area,stamp,region,disease,kind,dt,start,stop,n,top,B,flag]=options()'
    'global method1 npatches_fixed onset_fixed dist1 smoothfactor1 calibrationperiod1'
    'cum=0; area=1; stamp=''01-20-2020''; region=''test''; disease=''demo''; kind=''cases''; dt=1;'
    'start=[2020 1 1]; stop=[2020 1 20]; n=1; top=load(''top.txt''); B=2; flag=0;'
    'method1=0; dist1=0; npatches_fixed=2; onset_fixed=1; smoothfactor1=1; calibrationperiod1=20;'
    'end'});
writeLines('options_fit_settings.m',{ ...
    'function U=options_fit_settings()'
    'U=struct(''useParallel'',false,''rLB'',2,''rUB'',2,''pLB'',0,''pUB'',0,''rngSeed'',1);'
    'end'});
% The forecast and reproduction-number readers also consult these files.
% Keep the synthetic example independent of the user's forecast settings.
writeLines('options_forecast.m',{ ...
    'function [score,remove,horizon,weight]=options_forecast()'
    'score=1; remove=1; horizon=4; weight=-1;'
    'end'});
writeLines('options_Rt.m',{ ...
    'function [kind,mu,variance,coverage]=options_Rt()'
    'kind=1; mu=11.7; variance=3.7; coverage=0.99;'
    'end'});
clear options options_fit_settings options_forecast options_Rt
rehash
y=[2 3 3 5 8 10 12 15 19 24 22 20 18 16 12 8 5 3 3 2]';
origin='input/daily-demo-cases-test-01-20-2020.txt';
save(origin,'y','-ascii');
tag='daily-demo-cases-test-state-1-01-20-2020';
getRanks=@() subepidemicAvailableTopModels(1:2,2,1,1,tag,0,0,0,20);
writeLines('top.txt',{'2'});
evalc('status=Run_Fit_subepidemicFramework();');
assert(status.success);
[ranks,record,files]=getRanks();
assert(isequal(ranks,[1 2]) && strcmp(record.fitRunId,status.runId));
second=[files.prefix '2.mat'];
copyfile(second,'oldRank.mat');
copyfile(files.screen,'oldScreen.mat');

% A later fit can leave higher-numbered files in place. They are ineligible.
writeLines('top.txt',{'1'});
evalc('status=Run_Fit_subepidemicFramework();');
assert(status.success && ~strcmp(status.runId,record.fitRunId) && isfile(second));
writeLines('top.txt',{'2'});
evalc('[ranks,current]=getRanks();');
assert(isequal(ranks,1) && strcmp(current.fitRunId,status.runId));
assert(isempty(plotThresholdSensitivity(files.screen)));
[~,stem]=fileparts(files.screen);
archived=fullfile(status.archiveDir,[stem '.mat']);
assert(isempty(plotThresholdSensitivity(archived)));
movefile(origin,'history.txt');
rejectReaders(archived);
movefile('history.txt',origin);
if ~exist('OCTAVE_VERSION','builtin')
    % Successful graphical reports require MATLAB tiledlayout and tables.
    evalc('result=plotFit_subepidemicFramework();');
    assert(size(result,1)==1);
    evalc('result=readRt();');
    assert(size(result,1)==1);
end

% Inspect every committed rank even if the requested subset is smaller.
evalc('status=Run_Fit_subepidemicFramework();');
assert(status.success && isequal(getRanks(),[1 2]));
writeLines('top.txt',{'1'});
copyfile(second,'newRank.mat');
copyfile(files.screen,'newScreen.mat');
copyfile('oldRank.mat',second,'f');
rejectReaders(files.screen);
delete(second);
rejectReaders(files.screen);
copyfile('newRank.mat',second);
copyfile('oldScreen.mat',files.screen,'f');
rejectReaders(files.screen);
copyfile('newScreen.mat',files.screen,'f');
y=flipud(y);
save(origin,'y','-ascii');
rejectReaders(files.screen);
y=flipud(y);
save(origin,'y','-ascii');
assert(isequal(getRanks(),[1 2]));
marker=load(files.complete);
marker.fitSignature.fitRevision='old';
save(files.complete,'-mat','-struct','marker');
rejectReaders(files.screen);
delete(files.complete);
rejectReaders(files.screen);
fprintf('PASS testFitReaders\n');
end

function rejectReaders(screen)
readers={@() plotFit_subepidemicFramework(),@readRt,@() plotRankings_subepidemicFramework(), ...
    @() plotForecast_subepidemicFramework(),@() plotThresholdSensitivity(screen)};
for k=1:numel(readers)
    try
        evalc('readers{k}();');
    catch err
        if strcmp(err.identifier,'SubEpiPredict:IncompleteFit'), continue; end
        rethrow(err)
    end
    error('Reader %d accepted a partial, stale or mixed fit.',k);
end
end

function result=readRt()
% Isolate the workspace of the reproduction-number script.
plotReproductionNumber
result=param_Rt;
end

function writeLines(file,lines)
fid=fopen(file,'w');
assert(fid>=0,'Cannot write %s.',file);
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end

function restore(oldDir,oldPath,oldRng,oldVisibility,folder)
close all
set(0,'DefaultFigureVisible',oldVisibility);
cd(oldDir);
path(oldPath);
clear options options_fit_settings options_forecast options_Rt
rng(oldRng);
rmdir(folder,'s');
end
