function testRunExports()
%TESTRUNEXPORTS Exercise files shared by the MATLAB drivers and their archives.
% All fits and exports use disposable folders. Native MATLAB also exercises
% figure, table and ensemble generation with two actual calibration windows.
assert(isempty(findall(0,'Type','figure')),'Run in a session without open figures.');
base=pwd; oldPath=path; oldState=rng; visibility=get(0,'DefaultFigureVisible');
folder=tempname;
mkdir(folder);
cleanup=onCleanup(@() restore(base,oldPath,oldState,visibility,folder)); %#ok<NASGU>
set(0,'DefaultFigureVisible','off');
addpath(fileparts(mfilename('fullpath')));
cd(folder);
mkdir input
mkdir output
writeText('options.m',{ ...
    'function [cum,area,stamp,region,disease,kind,dt,start,stop,n,top,B,flag]=options()'
    'global method1 npatches_fixed onset_fixed dist1 smoothfactor1 calibrationperiod1'
    'cum=0; area=1; stamp=''01-20-2020''; region=''test''; disease=''demo''; kind=''cases''; dt=1;'
    'start=[2020 1 1]; stop=[2020 1 23]; n=1; top=2; B=10; flag=0;'
    'method1=0; dist1=0; npatches_fixed=2; onset_fixed=1; smoothfactor1=1; calibrationperiod1=load(''window.txt'');'
    'end'});
writeText('options_fit_settings.m',{ ...
    'function U=options_fit_settings()'
    'U=struct(''useParallel'',false,''rLB'',2,''rUB'',2,''pLB'',0,''pUB'',0,''rngSeed'',1);'
    'end'});
writeText('options_forecast.m',{ ...
    'function [score,remove,horizon,weight]=options_forecast()'
    'score=load(''score.txt''); remove=1; horizon=3; weight=2;'
    'end'});
clear options options_fit_settings options_forecast
rehash
y=[2 3 3 5 8 10 12 15 19 24 22 20 18 16 12 8 5 3 3 2]';
% The final target is far above the 95% prediction interval.
allRows=[y;3;2;100]; %#ok<NASGU>
assert(isequal(subepidemicForecastYLimits(y,[3 NaN 100],0,12,30),[0 120]));
assert(isequal(subepidemicForecastYLimits(50,[],0,12,30),[0 60]));
assert(isequal(subepidemicForecastYLimits(y,[NaN Inf],0,12,50),[0 60]));
assert(isequal(subepidemicForecastYLimits(0,[],0,0,0),[0 1]));
assert(isequal(subepidemicForecastYLimits(y,-5,0,10,50),[-6 60]));
save('input/daily-demo-cases-test-01-20-2020.txt','y','-ascii');
save('input/daily-demo-cases-test-01-23-2020.txt','allRows','-ascii');
writeText('score.txt',{'1'});
isOctave=exist('OCTAVE_VERSION','builtin')~=0;
windows=[20 14 14];
ids=cell(1,3);
for j=1:3
    writeText('window.txt',{num2str(windows(j))});
    evalc('result=Run_Fit_subepidemicFramework();');
    assert(result.success);
    ids{j}=result.runId;
    meta=manifest(result.archiveDir);
    assert(strcmp(meta.fitRunId,result.runId) && meta.calibrationperiod1==windows(j));
    assert(numel(dir(fullfile(result.archiveDir,'modified*-rank-*.mat')))==2);
    marker=load(singleFile(result.archiveDir,'complete-*.mat'));
    assert(strcmp(marker.fitRunId,result.runId));
    if isOctave, continue, end
    evalc('[~,~,~,~,~,issued]=plotForecast_subepidemicFramework();');
    details=manifest(issued);
    assert(details.scored && strcmp(details.fitRunId,result.runId));
    trajectory=singleFile(issued,'ranked(1)-*.csv');
    assert(size(readmatrix(trajectory),1)==windows(j)+3);
    if j==1
        % Check both ranked panels and the ensemble panel in native MATLAB.
        for panel=[11 500]
            fig=findall(0,'Type','figure','Number',panel);
            ax=findall(fig,'Type','axes');
            assert(numel(ax)==1+(panel==11));
            for k=1:numel(ax)
                bounds=get(ax(k),'YLim');
                assert(bounds(2)>100,'A plotted verification target was clipped.');
            end
        end
        first=trajectory;
        original=fileread(first);
    else
        assert(~strcmp(first,trajectory) && strcmp(fileread(first),original));
    end
end
assert(numel(unique(ids))==3);
if ~isOctave
    % Calibration scores used for inverse-WIS weights survive fit plotting.
    predictive=singleFile('output','performance-calibration-topRanked-*.csv');
    original=fileread(predictive);
    scores=readmatrix(predictive);
    weights=readtable(singleFile('output','ensemble-weights(2)-*.csv'));
    assert(max(abs(scores(:,5)-weights.calibration_wis))<1e-10);
    inverse=1./scores(:,5);
    assert(max(abs(inverse/sum(inverse)-weights.weight))<1e-10);
    evalc('fitScores=plotFit_subepidemicFramework();');
    assert(strcmp(original,fileread(predictive)));
    diagnostic=singleFile('output','performance-calibration-fit-topRanked-*.csv');
    displayed=readmatrix(diagnostic);
    assert(max(abs(displayed(:,5)-fitScores(:,5)))<1e-10);
    previous=fileread(diagnostic);
    writeText('score.txt',{'0'});
    evalc('[~,~,~,~,~,newIssue]=plotForecast_subepidemicFramework();');
    details=manifest(newIssue);
    assert(~details.scored && ~strcmp(newIssue,issued));
    assert(strcmp(previous,fileread(diagnostic)));
    assert(numel(dir(fullfile(issued,'performance-forecasting-*.csv')))==3);
    assert(isempty(dir('output/performance-forecasting-*.csv')));
end
% Front-end independent check of publication and retirement on both engines.
old=subepidemicRunExport('start','forecast',ids{end});
writeText(fullfile(old,'sample.csv'),{'before'});
writeText(fullfile(old,'old-score.csv'),{'old score'});
subepidemicRunExport('finish',old,'forecast',ids{end},struct('scored',true));
fresh=subepidemicRunExport('start','forecast',ids{end});
writeText(fullfile(fresh,'sample.csv'),{'after'});
subepidemicRunExport('finish',fresh,'forecast',ids{end},struct('scored',false),{'old-score.csv'});
assert(strcmp(strtrim(fileread('output/sample.csv')),'after'));
assert(strcmp(strtrim(fileread(fullfile(old,'sample.csv'))),'before'));
assert(exist('output/old-score.csv','file')==0 && exist(fullfile(old,'old-score.csv'),'file')==2);
fprintf('PASS testRunExports\n');
end

function info=manifest(folder)
info=jsondecode(fileread(fullfile(folder,'manifest.json')));
assert(strcmp(info.fitRevision,'m13'));
end

function file=singleFile(folder,pattern)
entries=dir(fullfile(folder,pattern));
assert(numel(entries)==1,'Expected one file matching %s.',pattern);
file=fullfile(folder,entries(1).name);
end

function writeText(file,lines)
fid=fopen(file,'w');
assert(fid>=0);
fprintf(fid,'%s\n',lines{:});
fclose(fid);
end

function restore(base,oldPath,oldState,visibility,folder)
close all
set(0,'DefaultFigureVisible',visibility);
cd(base);
path(oldPath);
clear options options_fit_settings options_forecast
rng(oldState);
rmdir(folder,'s');
end
