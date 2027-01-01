function testAdaptiveThreshold(native,checkExport)
%TESTADAPTIVETHRESHOLD Exercise the headless ABC screen on a known GGM.
%   testAdaptiveThreshold() checks the adaptive searches and their switches
%   with fixed r and p, in MATLAB and Octave.
%   testAdaptiveThresholdNative() estimates r2 with MATLAB MultiStart.
%   testAdaptiveThreshold(false,true) verifies the optional PNG export.
% Run in a fresh session. Inputs and outputs are isolated in a temporary folder.
if nargin<1, native=false; end
if nargin<2, checkExport=false; end
previous=pwd;
oldPath=path;
state=rng;
folder=tempname;
mkdir(folder);
cleanup=onCleanup(@() restore(previous,oldPath,state,folder)); %#ok<NASGU>
addpath(fileparts(mfilename('fullpath')));
cd(folder);
mkdir output
fid=fopen('options_fit_settings.m','w');
assert(fid>=0);
fprintf(fid,'function U=options_fit_settings()\nload(''controls.mat'',''U'');\nend\n');
fclose(fid);
clear options_fit_settings
rehash
U=struct('useParallel',false,'rLB',2,'rUB',2,'pLB',0,'pUB',0);
save('controls.mat','U','-mat');
base=subepidemicFitSignature();
assert(strcmp(base.fitRevision,'m13') && base.settings.adaptiveThreshold);
assert(base.settings.adaptiveMultiStart && base.settings.enhancedStarts==60);
defaults=subepidemicFitSettings();
assert(defaults.refineMaxRounds==10 && ~defaults.plotThresholdSensitivity);
assert(~isfield(base.settings,'plotThresholdSensitivity'));
U.plotThresholdSensitivity=true;
save('controls.mat','U','-mat');
[same,differs]=subepidemicFitSignature(base);
assert(same && isempty(differs));
U=rmfield(U,'plotThresholdSensitivity');
bad={'adaptiveMultiStart',2; 'enhancedStarts',0; 'enhancedStarts',2.5; 'enhancedStarts',NaN; ...
    'legacyBounds',2; 'plotThresholdSensitivity',2; 'adaptiveThreshold',2; 'refineMaxRounds',0; 'refineMaxMinima',1.5; ...
    'refineAICcTol',NaN; 'refineOnsetTol',-1};
for j=1:size(bad,1)
    U.(bad{j,1})=bad{j,2};
    save('controls.mat','U','-mat');
    rejected=false;
    try
        subepidemicFitSettings();
    catch err
        rejected=strcmp(err.identifier,'SubEpiPredict:FitSettings');
    end
    assert(rejected);
    U=rmfield(U,bad{j,1});
end
% All three settings must invalidate stored fits. Use a small search budget
% for the end-to-end test, while retaining the default switch positions.
U.adaptiveThreshold=false;
U.adaptiveMultiStart=false;
U.enhancedStarts=3;
save('controls.mat','U','-mat');
[same,differs]=subepidemicFitSignature(base);
assert(~same && all(ismember({'adaptiveThreshold','adaptiveMultiStart','enhancedStarts'},differs)));
U=rmfield(U,{'adaptiveThreshold','adaptiveMultiStart'});
if native
    U.rLB=[2 1.5];
    U.rUB=[2 2.5];
end
save('controls.mat','U','-mat');
[same,differs]=subepidemicFitSignature(base);
assert(~same && any(strcmp(differs,'enhancedStarts')));

% r1=r2=2, p=0 gives C1(t)=1+2t. The second curve starts at t=3.5,
% so its increment in (3,4] is exactly one and subsequently two.
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
method1=1; dist1=1; npatches_fixed=2; onset_fixed=0; smoothfactor1=1;
t=(0:15)';
y=[1;2;2;2;3;4*ones(11,1)];
calibrationperiod1=numel(t);
rng(1);
[ranks,params,count,threshold,p]=fittingModifiedLogisticFunctionPatchABC( ...
    'adaptive.txt',[t y],1,1:numel(y),1,0,2,false);
out=dir(fullfile('output','ABC-*.mat'));
assert(numel(out)==1);
file=fullfile('output',out.name);
s=load(file);
assert(isequal(ranks,s.RMSES) && isequal(params,s.PS));
assert(s.refinementSettings.adaptiveThreshold);
assert(s.fitSettings.adaptiveMultiStart && s.fitSettings.enhancedStarts==3);
checkMultiStart(s);
assert(size(ranks,1)==size(s.coarseRMSES,1));
assert(all(abs(sum(s.rankingComponents,2)-full(ranks(:,3)))<1e-8));
assert(count==2 && threshold==full(ranks(1,2)));
assert(isequal(p,full(params(1,1:10))));
assert(s.AICc_best<s.coarseRMSES(1,3));
assert(abs(threshold-7.95625)<1e-8);
assert(numel(unique(full(ranks(ranks(:,1)==2,2))))==sum(ranks(:,1)==2));
trace=s.refinementProfile;
summary=s.refinementSummary;
assert(~isempty(trace) && ~isempty(summary));
assert(size(trace,2)==9 && size(summary,2)==7);
assert(sum(trace(:,9))==size(summary,1));
assert(all(summary(:,5)<=summary(:,4)));
assert(all(summary(:,6)<=s.fitSettings.refineMaxRounds));
assert(all(ismember(summary(:,7),[1 2 3])));
assert(all(trace(trace(:,3)>0,4)>y(1))); % do not duplicate the zero onset
assert(any(s.thresholdDiagnostics(:,3)<s.thresholdDiagnostics(:,1)));
for j=1:size(summary,1)
    rows=trace(trace(:,2)==summary(j,2),:);
    assert(rows(1,3)==0 && size(rows,1)<=1+2*summary(j,6));
    assert(sum(rows(:,9))==1 && rows(rows(:,9)==1,4)==summary(j,3));
end
for name={'refinementProfile','refinementSummary'}
    textFile=[file(1:end-4) '-' name{1} '.csv'];
    contents=dlmread(textFile,',',1,0);
    source=s.(name{1});
    assert(isequal(isnan(contents),isnan(source)));
    assert(all(abs(contents(isfinite(source))-source(isfinite(source)))<1e-9));
end

% Compare the scored incidence against the analytic interval increments.
active=trace(:,7)==1 & trace(:,8)==2;
assert(max(abs(trace(active,6)-max(0,(trace(active,4)-1)/2)))<1e-5);
lambda=2+p(2)*diff(max(t-max(0,(threshold-1)/2),0));
k=1+double(native);
n=numel(y)-1;
expected=2*sum(lambda-y(2:end).*log(lambda)+gammaln(y(2:end)+1)) ...
    +2*k+2*k*(k+1)/(n-k-1);
assert(abs(s.AICc_best-expected)<1e-5);
if native
    assert(abs(p(2)-1.9973586)<1e-4 && any(s.fitDiagnostics(:,9)>0));
else
    checkBoundaries(s,p);
    assert(abs(max(s.bestActivation.time)-3.5)<0.03);
    % Fit r2 independently using the actual ODE objective and a bounded
    % scalar solver. No Global Optimization Toolbox is needed for this check.
    ctx=s.context;
    ctx.npatches=2;
    ctx.onset_thr=threshold;
    z=p;
    f=@(r) subepidemicObjective([z(1) r z(3:end)],ctx);
    [rate,value]=fminbnd(f,1.5,2.5,optimset('TolX',1e-5,'Display','off'));
    assert(abs(rate-2)<0.01 && value<=f(2)+1e-7);
    fprintf('Independent scalar refit r2=%.7f.\n',rate);
end
fprintf(['Adaptive screen passed. Coarse %.9f, refined %.9f, threshold %.9f, ' ...
    'last activation %.9f, %d probes.\n'],s.coarseRMSES(1,3),s.AICc_best, ...
    threshold,max(s.bestActivation.time),size(trace,1)-size(summary,1));

if ~native
    png=[file(1:end-4) '-thresholdSensitivity.png'];
    assert(~isfile(png));
    if checkExport
        U.plotThresholdSensitivity=true;
        save('controls.mat','U','-mat');
        rng(1);
        priorFigures=findall(0,'Type','figure');
        [again,againP]=fittingModifiedLogisticFunctionPatchABC( ...
            'adaptive.txt',[t y],1,1:numel(y),1,0,2,false);
        assert(isequal(priorFigures,findall(0,'Type','figure')));
        assert(isequal(again,ranks) && isequal(againP,params));
        assert(isfile(png));
        fid=fopen(png,'rb');
        assert(fid>=0)
        magic=fread(fid,8,'uint8');
        fclose(fid);
        assert(isequal(magic(:).',[137 80 78 71 13 10 26 10]));
        fprintf('Automatic sensitivity PNG verified with unchanged rankings and parameters.\n');
    end
    % Disable refinement and reuse the same output stem. A stale profile
    % must not appear to belong to the new coarse fit.
    U.adaptiveThreshold=false;
    U.adaptiveMultiStart=false;
    save('controls.mat','U','-mat');
    rng(1);
    coarse=fittingModifiedLogisticFunctionPatchABC( ...
        'adaptive.txt',[t y],1,1:numel(y),1,0,2,false);
    assert(max(max(abs(full(coarse)-s.coarseRMSES)))<1e-7);
    assert(~isfile(png));
    saved=load(file);
    assert(~saved.refinementSettings.adaptiveThreshold);
    assert(~saved.fitSettings.adaptiveMultiStart && isempty(saved.multiStartDiagnostics));
    assert(isequaln(saved.thresholdDiagnostics,s.thresholdDiagnostics));
    assert(isempty(saved.refinementProfile) && isempty(saved.refinementSummary));
    for name={'refinementProfile','refinementSummary'}
        textFile=[file(1:end-4) '-' name{1} '.csv'];
        assert(strcmp(strtrim(fileread(textFile)),strjoin(s.([name{1} 'Columns']),',')));
    end
    fprintf('Disabled rerun reproduced the coarse ranks and cleared both CSV files.\n');

    % With refinement off, this two-peak series puts zero, the first delayed
    % point (3.625) and another local minimum (6.25) outside the 6-unit band.
    % Each still gets an independent search. A nearby point (8.875) does not.
    U.adaptiveMultiStart=true;
    save('controls.mat','U','-mat');
    rng(1);
    y2=[1;0;0;0;5;5;0;0;0;4*ones(8,1)];
    calibrationperiod1=numel(y2);
    fittingModifiedLogisticFunctionPatchABC('twopk.txt',[(0:16)' y2],1,1:numel(y2),1,0,2,false);
    out=dir(fullfile('output','ABC-*twopk*.mat'));
    saved=load(fullfile('output',out.name));
    assert(isempty(saved.refinementProfile) && isempty(saved.refinementSummary));
    assert(isequal(full(saved.RMSES),saved.coarseRMSES));
    outside=saved.coarseRMSES(:,3)>saved.AICc_best+6 & saved.coarseRMSES(:,1)==2;
    assert(all(ismember([0;3.625;6.25;8.875],saved.coarseRMSES(outside,2))));
    checkMultiStart(saved,6.25);
    U.adaptiveMultiStart=false;

    % A constant cumulative series repeats q=5 fourteen times when n=3.
    % In adaptive mode the corresponding threshold must have just one slot.
    U.adaptiveThreshold=true;
    save('controls.mat','U','-mat');
    npatches_fixed=3;
    calibrationperiod1=15;
    flat=fittingModifiedLogisticFunctionPatchABC( ...
        'flat.txt',[(0:14)' [5;zeros(14,1)]],1,1:15,1,0,2,false);
    assert(isequal(sortrows(full(flat(:,1:2))),[1 0;2 0;3 0;3 5]));
    out=dir(fullfile('output','ABC-*flat*.mat'));
    saved=load(fullfile('output',out.name));
    assert(size(saved.thresholdDiagnostics,1)==4);
    assert(isempty(saved.multiStartDiagnostics) && ~isempty(saved.refinementSummary));
    fprintf('Flat cumulative grid retained four distinct configurations.\n');
end
end

function checkMultiStart(s,extraMinimum)
% Compare the selected rows with the expected shortlist for each fixture.
if nargin<2, extraMinimum=NaN; end
d=s.multiStartDiagnostics;
assert(isequal(s.multiStartDiagnosticsColumns,{'stage','nCandidate','onset_thr', ...
    'beforeAICc','trialAICc','beforeOnset','trialOnset','nActive','valid','improved','stable'}));
a=s.coarseRMSES;
first=min(a(a(:,1)==2 & a(:,2)>0,2));
expected=a(a(:,2)==0 | a(:,2)==first | a(:,2)==extraMinimum | a(:,3)<=min(a(:,3))+6,:);
assert(size(expected,1)<size(a,1));
assert(isequal(sortrows(d(1:end-1,2:4)),sortrows(expected)));
assert(all(d(1:end-1,1)==1 & isnan(d(1:end-1,11))));
assert(all(d(:,9)==1 & d(:,8)==d(:,2)));
assert(all(d(:,10)==(d(:,5)<d(:,4))));
% Verification follows midpoint refinement. Keep the best valid score.
last=d(end,:);
assert(last(1)==2 && isequal(last(2:3),full(s.RMSES(1,1:2))));
assert(last(11)==1 && abs(last(4)-last(5))<=0.1 && abs(last(6)-last(7))<=0.5);
assert(abs(s.AICc_best-min(last(4:5)))<1e-7);
assert(abs(max(s.bestActivation.time)-last(6+last(10)))<1e-6);
fprintf('Checked %d selected candidates and independent verification at threshold %.9f.\n', ...
    size(d,1)-1,last(3));
end

function checkBoundaries(s,p)
% Test bracket handling directly against the real ODE and scoring routines.
ctx=s.context;
ctx.data=s.data;
ctx.dist1=s.dist1;
ctx.upper=sum(ctx.data);
cfg=s.fitSettings;
cfg.refineMaxRounds=1;
cfg.refineAICcTol=1e3;
cfg.refineOnsetTol=1e3;
zero=full(s.RMSES(:,1)==2 & s.RMSES(:,2)==0);
rank=full(s.RMSES(zero,:));
parts=s.rankingComponents(zero,:);
trials=[2 0;2 1.5];
% Force a nonzero onset shift at each round. The default must permit
% ten rounds, and an explicit five-round limit must still be honored.
budget=s.fitSettings;
budget.refineAICcTol=0;
budget.refineOnsetTol=0;
[~,~,~,~,~,~,long]=subepidemicRefineThresholds(rank,p,parts,trials,ctx,budget);
budget.refineMaxRounds=5;
[~,~,~,~,~,~,short]=subepidemicRefineThresholds(rank,p,parts,trials,ctx,budget);
assert(isequal(long(1,6:7),[10 2]) && isequal(short(1,6:7),[5 2]));
fprintf('Verified 10 default rounds and a 5-round override.\n');
% The ordinary midpoint 0.75 would duplicate 0. Bisect (1,1.5) instead.
[~,~,~,~,trace,~,summary]=subepidemicRefineThresholds(rank,p,parts,trials,ctx,cfg);
assert(isequal(trace(:,4),[0;1.25]) && summary(1,7)==1);
% Here a midpoint of 35 never activates the second component during
% calibration. It cannot replace the parent or establish convergence.
[after,~,~,~,trace,~,summary]=subepidemicRefineThresholds(rank,p,parts,[2 0;2 70],ctx,cfg);
assert(isequal(rank,after) && summary(1,7)==2);
assert(isnan(trace(2,5)) && trace(2,8)==1 && trace(1,9)==1);
ctx.upper=1;
[~,~,~,~,trace,~,summary]=subepidemicRefineThresholds(rank,p,parts,[2 0],ctx,cfg);
assert(size(trace,1)==1 && summary(1,6)==0 && summary(1,7)==3);
ctx.onset_fixed=1;
[after,~,~,~,trace]=subepidemicRefineThresholds(rank,p,parts,trials,ctx,cfg);
assert(isequal(rank,after) && isempty(trace));
ctx.onset_fixed=0;
cfg.adaptiveThreshold=false;
[after,~,~,~,trace]=subepidemicRefineThresholds(rank,p,parts,trials,ctx,cfg);
assert(isequal(rank,after) && isempty(trace));
end

function restore(previous,oldPath,state,folder)
cd(previous);
clear options_fit_settings
path(oldPath);
rng(state);
rmdir(folder,'s');
end
