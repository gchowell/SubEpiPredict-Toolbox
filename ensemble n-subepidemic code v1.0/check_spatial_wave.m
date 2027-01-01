function R = check_spatial_wave(mode,B,spRoot,swRoot)
%CHECK_SPATIAL_WAVE Compare SubEpiPredict m12 with SpatialWavePredict SW-20.
%   Run from the SubEpiPredict MATLAB code directory in a fresh session.
%   R = check_spatial_wave('quick',3)   % select simulateSpatialWave.m
%   R = check_spatial_wave('quick',3,spRoot,swRoot) % batch, no file picker
%   T = check_spatial_wave('native',10,R.spRoot,R.swRoot)
%   Explicit paths can be the repositories or their MATLAB code folders.
%   Both modes test the actual bootstrap wrappers with fixed growth parameters,
%   then compare the growth laws, objectives, independent draws and scores.
%
% Quick estimates r with fminbnd at K=250 and fixed NB dispersion. Native
% estimates r, K and applicable dispersion parameters with each toolbox's
% MultiStart fitter and matched starts. Both use a logistic model, one
% component, fixed initial count and a 7-day span. The two modes also
% check six growth laws at fixed parameters under both onset settings.
% B controls the number of paired refits per case. Use small B for software
% testing. This experiment is not an evaluation of interval coverage.
%
% Requires Statistics and Machine Learning Toolbox. Native also requires
% Optimization Toolbox and Global Optimization Toolbox. In Octave use
% pkg load statistics and quick mode with an IDA-enabled ode15s.
if nargin<1 || isempty(mode), mode='quick'; end
mode=lower(char(mode));
assert(any(strcmp(mode,{'quick','native'})),'Choose quick or native.');
native=strcmp(mode,'native');
if nargin<2 || isempty(B), B=3+7*native; end
assert(isnumeric(B) && isscalar(B) && isfinite(B) && B>=1 && B==fix(B),'B must be a positive integer.');
isOct=exist('OCTAVE_VERSION','builtin')~=0;
if isempty(which('poissrnd')) || isempty(which('nbinrnd'))
    error('Missing count generators. Install Statistics and Machine Learning Toolbox, or run pkg load statistics in Octave.');
end
if native && (isOct || isempty(which('fmincon')) || isempty(which('MultiStart')))
    error('Native mode requires MATLAB with Optimization Toolbox and Global Optimization Toolbox.');
end
home=pwd; originalPath=path;
state=rng; aux={};
if isOct, aux={randp('state'),randg('state')}; end
global invasions timeinvasions Cinvasions
prior={invasions,timeinvasions,Cinvasions};
guard=onCleanup(@() restore(home,originalPath,state,aux,prior)); %#ok<NASGU>
spSub='ensemble n-subepidemic code v1.0';
swSub='spatialWave_subepidemicFramework code';
spFile='simulateSubepidemic.m'; swFile='simulateSpatialWave.m';
spInfo={spSub,spFile,'m12','fitSubepidemicModel.m','testSubepidemicReproducibility.m'};
swInfo={swSub,swFile,'SW-20','fitSpatialWaveModel.m','testSpatialWaveReproducibility.m'};
if nargin<3, spRoot=fileparts(mfilename('fullpath')); end
sp=codeFolder(spRoot,spInfo{:});
if nargin<4, swRoot=pickSimulator(swFile,'SpatialWavePredict SW-20'); end
sw=codeFolder(swRoot,swInfo{:});
fprintf('One subepidemic, %s mode, %d refits per case.\n',mode,B);
fprintf('SubEpiPredict     %s\nSpatialWavePredict %s\n',sp,sw);
% Use the same 56-day training snapshot and 14 held-out daily counts.
y=snapshot(sp,'04-21'); allY=snapshot(sp,'05-05');
assert(numel(y)==56 && numel(allY)==70 && isequal(y,allY(1:56)) && ...
    isequal(y,snapshot(sw,'04-21')) && isequal(allY,snapshot(sw,'05-05')), ...
    'The SARS snapshots or their shared history do not match.');
cases=[0 0;0 1;0 2;1 1;3 3;4 4;5 5;6 6;6 1];
names={'LS / normal','LS / Poisson','LS / empirical NB','Poisson MLE', ...
    'NB linear','NB quadratic','NB power','LAD / Laplace','LAD / Poisson'};
R=struct('status','REVIEW','mode',mode,'B',B,'cases',cases,'names',{names}, ...
    'trainingDays',56,'forecastDays',14,'seed',1307);
R.spRoot=sp; R.swRoot=sw;
% Exercise both bootstrap wrappers using different start budgets. Keep
% this fixed-growth smoke test small even with many main refits.
R.wrappers=wrapperCheck(sp,sw,3);
A=runSide(sp,false,y,allY,cases,names,native,B,R.seed);
C=runSide(sw,true,y,allY,cases,names,native,B,R.seed);
R.fixed=compareFields(A.fixed,C.fixed,1e-7,'kernel and boundary tests');
fprintf('\nPASS  Six growth laws x two onset modes x six shared objectives.\n');
fprintf('PASS  Exact revisions, default bounds, raw-count rules and toolbox regression tests.\n');
R.columns={'method1','dist1','span','maxParameterGap','objectiveGap','AICcGap', ...
    'maxDrawGap','maxRefitGap','maxForecastGap','maxQuantileGap','maxScoreGap'};
R.summary=zeros(size(cases,1),numel(R.columns));
R.subepi=A.rows; R.spatial=C.rows; R.pearson=C.pearson;
fprintf('\n  m  d  span     |dAICc|   max |dFit|   max |dBoot|    max |dQ|   model\n');
tol=1e-7;
if native, tol=1e-5; end
for j=1:size(cases,1)
    a=A.rows{j}; c=C.rows{j};
    gap=compareFields(a,c,tol,names{j});
    % A common seed and identical conditional means must give paired counts.
    if ismember(cases(j,2),1:5)
        assert(isequal(a.raw,c.raw),'Unpaired calibration counts for %s.',names{j});
    end
    R.summary(j,:)=[cases(j,:) a.span gap.params gap.objective gap.AICc ...
        gap.raw gap.refits gap.model gap.quantiles gap.scores];
    fprintf('%3d %2d %4d   %10.3g  %10.3g   %10.3g  %10.3g   %s\n', ...
        cases(j,1),cases(j,2),a.span,gap.AICc,gap.params,gap.refits,gap.quantiles,names{j});
end
R.status='PASS';
fprintf('PASS  Nine shared method/distribution pairs, %d paired refits, 14 leads, 23 quantiles.\n',9*B);
fprintf('PASS  Pearson / Poisson (2,1) checked against its formula in SW-20 only.\n');
fprintf('Max absolute score difference %.6g. Parameter and score tolerance %g * (1 + magnitude).\n', ...
    max(R.summary(:,end)),tol);
end

function selected=pickSimulator(marker,label)
[name,parent]=uigetfile(marker,sprintf('Select %s in %s',marker,label));
if isequal(name,0)
    error('verify:Cancelled','Selection cancelled. Please select %s in %s.',marker,label);
end
if ~strcmpi(name,marker)
    error('verify:WrongFile','Selected %s. Please select %s in %s.',name,marker,label);
end
selected=fullfile(parent,name);
end

function folder=codeFolder(root,sub,marker,tag,fitter,testFile)
if isequal(root,0) || isempty(root) || (isstring(root) && isscalar(root) && strlength(root)==0)
    error('verify:Cancelled','No %s selection. Choose the folder containing %s.',tag,marker);
end
if ~(ischar(root) && isrow(root)) && ~(isstring(root) && isscalar(root))
    error('verify:BadPath','Expected a folder or the path to %s for %s.',marker,tag);
end
root=char(root);
if ~isfolder(root) && ~isfile(root)
    error('verify:BadPath','%s path does not exist: %s. Select %s.',tag,root,marker);
end
[ok,attr]=fileattrib(root);
assert(ok && isscalar(attr),'Cannot resolve the %s path: %s.',tag,root);
root=attr.Name;
if isfile(root)
    [parent,base,ext]=fileparts(root);
    if ~strcmpi([base ext],marker)
        error('verify:WrongFile','Selected %s. Choose %s for %s.',root,marker,tag);
    end
    root=parent;
end
if isfile(fullfile(root,marker))
    folder=root;
elseif isfile(fullfile(root,sub,marker))
    folder=fullfile(root,sub);
elseif isfile(fullfile(fileparts(root),marker))
    folder=fileparts(root);
else
    % Search only below the selected directory. Avoid addpath/genpath,
    % since the two toolboxes share many MATLAB function names.
    folders={root}; depth=0; k=1; hits={};
    while k<=numel(folders)
        here=folders{k};
        if isfile(fullfile(here,marker))
            hits{end+1}=here; %#ok<AGROW>
        elseif depth(k)<5
            entries=dir(here);
            for j=1:numel(entries)
                name=entries(j).name;
                if ~entries(j).isdir || name(1)=='.' || any(strcmp(name,{'__MACOSX','node_modules'}))
                    continue
                end
                if numel(folders)>=500
                    error('verify:TooBroad','Too many folders under %s. Select the folder containing %s.',root,marker);
                end
                folders{end+1}=fullfile(here,name); %#ok<AGROW>
                depth(end+1)=depth(k)+1; %#ok<AGROW>
            end
        end
        k=k+1;
    end
    if isempty(hits)
        error('verify:MissingSimulator', ...
            'Could not find %s for %s within five levels of "%s". Select the file inside the updated %s folder.', ...
            marker,tag,root,sub);
    elseif numel(hits)>1
        error('verify:MultipleCopies', ...
            'Multiple copies of %s under "%s". Select the %s code folder directly.\n%s', ...
            marker,root,tag,strjoin(hits,sprintf('\n')));
    end
    folder=hits{1};
end
required={marker,fitter,testFile, ...
    fullfile('input','daily-SARS-cases-Singapore-04-21-2003.txt'), ...
    fullfile('input','daily-SARS-cases-Singapore-05-05-2003.txt')};
missing=required(~cellfun(@(f) isfile(fullfile(folder,f)),required));
if ~isempty(missing)
    error('verify:IncompleteToolbox', ...
        ['Incomplete %s folder "%s". Missing: %s. Merge the update into the complete ' ...
         'repository, preserving its folder structure, then select %s there.'], ...
        tag,folder,strjoin(missing,', '),marker);
end
end

function y=snapshot(folder,stamp)
file=fullfile(folder,'input',['daily-SARS-cases-Singapore-' stamp '-2003.txt']);
assert(isfile(file),'Missing calibration or evaluation file %s.',file);
y=load(file,'-ascii'); y=y(:);
assert(all(isfinite(y) & y>=0 & y==round(y)),'Invalid SARS counts.');
end

function clearShared()
clear getAICc get_nparams modifiedLogisticGrowthPatch AddPoissonError getMeanVarianceRatio
clear rankedBootstrapDispersion estimatePearsonDispersion
clear computeQuantiles computeWIS computeforecastperformance wisFromQuantiles
clear fittingModifiedLogisticFunctionPatchABC fittingModifiedLogisticFunctionPatchMultiple
clear subepidemicFitSettings spatialWaveFitSettings options_fit_settings options_fit_settings_sw
end

function restore(home,originalPath,state,aux,prior)
global invasions timeinvasions Cinvasions
[invasions,timeinvasions,Cinvasions]=deal(prior{:});
cd(home);
if ~strcmp(path,originalPath)
    path(originalPath);
    % Octave can move statistics subfolders to the front on path reset.
    % If that happened, restore the original ordering of existing entries.
    if ~isempty(aux) && ~strcmp(path,originalPath)
        addpath(originalPath,'-begin');
    end
end
clearShared();
rng(state);
if ~isempty(aux), randp('state',aux{1}); randg('state',aux{2}); end
end

function reseed(seed)
rng(seed,'twister');
if exist('OCTAVE_VERSION','builtin')
    randp('state',seed); randg('state',seed);
end
end

function out=runSide(folder,sw,y,allY,cases,names,native,B,seed)
cd(folder); clearShared(); rehash
shared={'getAICc','get_nparams','modifiedLogisticGrowthPatch','AddPoissonError', ...
    'getMeanVarianceRatio','computeQuantiles','computeWIS','wisFromQuantiles', ...
    'computeforecastperformance','fittingModifiedLogisticFunctionPatchABC', ...
    'fittingModifiedLogisticFunctionPatchMultiple'};
if sw
    tag='SW-20';
    core={'spatialWaveFitRevision','spatialWaveFitSettings','spatialWaveFitSeries', ...
        'spatialWaveSearchSpace','spatialWaveObjective','simulateSpatialWave','fitSpatialWaveModel', ...
        'spatialWaveRandomDraw','testSpatialWaveReproducibility','spatialWaveStartPoints', ...
        'spatialWaveBootstrapRefits','spatialWaveErrorStructure','testSW18','testForecastRevisions'};
else
    tag='m12';
    core={'subepidemicFitSignature','subepidemicFitSettings','subepidemicFitSeries', ...
        'subepidemicSearchSpace','subepidemicObjective','simulateSubepidemic', ...
        'subepidemicRandomDraw','testSubepidemicReproducibility','subepidemicStartPoints', ...
        'fitSubepidemicModel','testBootstrapSmoothing'};
end
for f=[shared core]
    assert(strcmpi(fileparts(which(f{1})),pwd), ...
        'Missing or shadowed %s for %s. Use a complete updated copy and a fresh path.',f{1},tag);
end
if sw
    assert(strcmp(spatialWaveFitRevision(),tag),'Expected SW-20.');
    S=spatialWaveFitSettings();
    S.weekdayAdjustment=false; S.modelErrorIntervals=false;
    opt=spatialWaveOdeOptions();
    evalc('testSW18(); testForecastRevisions(); testSpatialWaveReproducibility();');
else
    sig=subepidemicFitSignature();
    assert(strcmp(sig.fitRevision,tag),'Expected m12.');
    S=subepidemicFitSettings();
    S.adaptiveMultiStart=false; % match the SW-20 search budget in this comparison only
    opt=subepidemicOdeOptions();
    evalc('testBootstrapSmoothing(); testSubepidemicReproducibility();');
end
S.fitMaxAttempts=1; S.useParallel=false; S.adaptiveThreshold=false;
S.countLikelihoodOnRawData=true; S.legacyBounds=false;
S.rBoundsByKernel=true; S.rRateBounds=[1e-3 10]; S.rUpperBoundFactor=10;
for key={'rLB','rUB','pLB','pUB','aLB','aUB','KLB','KUB'}, S.(key{1})=[]; end
ctx=struct('timevect',(0:numel(y)-1)','I0',y(1),'npatches',1,'onset_thr',0, ...
    'onset_fixed',0,'flag1',3,'method1',0,'ydata',y,'typedecline1',1,'odeOptions',opt);
fprintf('%s  Checking fixed parameters and both onset modes ...\n',tag);
out.fixed=fixedChecks(sw,ctx,S);
out.rows=cell(size(cases,1),1);
if sw
    cases=[cases;2 1]; names{end+1}='Pearson / Poisson';
end
for j=1:size(cases,1)
    m=cases(j,1); dist=cases(j,2);
    if sw, assert(spatialWaveErrorStructure(m,dist)==dist,'Noise model was overridden.'); end
    fprintf('%s  (%d,%d) %s\n',tag,m,dist,names{j});
    row=runCase(sw,ctx,S,m,dist,y,allY,native,B,seed+1000*j);
    if m==2, out.pearson=row; else, out.rows{j}=row; end
end
end

function out=fixedChecks(sw,ctx,S)
% q and decline family have no effect for n=1. GGM's unused K placeholder
% differs between the implementations, so compare only active coordinates.
y=ctx.ydata; n=numel(y); methods=[0 1 3 4 5 6];
out=struct('design',[],'bounds',[],'incidence',[],'cumulative',[],'scores',[],'series',[]);
expectedK=[2 3 4 2 3 2];
for flag=0:5
    z=[.11 1 1 400 .31 1.35];
    if flag<=2, z(2)=.76; end
    if ismember(flag,[2 4]), z(3)=1.4; end
    if flag==5, z(1)=.045; end
    for onset=0:1
        ctx.flag1=flag; ctx.onset_fixed=onset; ctx.typedecline1=1+onset;
        p=expand(z,sw);
        if sw, p(5)=.6+onset; end
        [inc,x]=trajectory(sw,p,ctx,n+14);
        checkClose(inc,[x(1);diff(x)],1e-8,'state and incidence');
        assert(inc(1)==y(1) && all(inc>=0));
        if onset, checkClose(inc,out.incidence(:,end),1e-7,'onset invariance'); end
        out.incidence(:,end+1)=inc;
        out.cumulative(:,end+1)=x;
        for m=methods
            ctx.method1=m;
            [lo,hi,lg,seedGuess]=box(sw,ctx,y,S);
            reseed(331+flag*10+m);
            starts=makeStarts(sw,lo,hi,lg,seedGuess,3,1);
            design=stripQ(starts,sw);
            if flag==0, design(:,4)=0; end
            out.design=[out.design;design]; %#ok<AGROW>
            [v,det]=objective(sw,p,ctx);
            assert(det.success && det.nActive==1,'Invalid fixed objective for flag %d, method %d. %s',flag,m,det.message);
            checkClose(det.curve(:),inc(1:n),1e-6,'fit and forecast prefix');
            [ic,k,ne]=criterion(sw,ctx,p,v,m,hi>lo);
            assert(k==expectedK(flag+1)+ismember(m,[0 3 4 5 6])+(m==5) && ne==n-1);
            out.scores(end+1,:)=[v ic k ne];
            b=stripQ([lo;hi;double(lg)],sw);
            if flag==0, assert(b(1,4)==b(2,4)); b(:,4)=0; end
            out.bounds=[out.bounds;b]; %#ok<AGROW>
        end
    end
end
for m=methods
    for raw=[true false]
        S.countLikelihoodOnRawData=raw;
        for span=[1 7]
            [t,eff]=series(sw,y,span,m,S);
            out.series(:,end+1)=[eff;t];
        end
    end
end
% Explicit plateau, rebound and invalid-capacity checks from the review.
ctx.flag1=3; ctx.onset_fixed=0; ctx.I0=10; ctx.timevect=(0:99)';
p=expand([.5 1 1 1000 .31 1.35],sw);
[inc,~]=trajectory(sw,p,ctx,100);
% A solver may approach K strictly from below. Test monotonicity there,
% then set r=0 to enforce an exact plateau independently of solver rounding.
assert(all(inc>=0) && inc(end)<1e-4,'Invalid approach to carrying capacity.');
out.saturation=inc;
p(1)=0;
inc=trajectory(sw,p,ctx,100);
assert(all(inc(2:end)==0),'Flat cumulative curve produced nonzero incidence.');
out.plateau=inc; ctx.ydata=inc;
for m=methods
    ctx.method1=m;
    [v,det]=objective(sw,p,ctx);
    assert(det.success && isfinite(v),'Failed plateau test for method %d.',m);
    bad=p; bad(4)=ctx.I0;
    [~,det]=objective(sw,bad,ctx);
    assert(~det.success,'Accepted a capacity equal to its seed.');
    if ismember(m,[1 3 4 5])
        altered=ctx; altered.ydata(find(inc==0,1))=1;
        [~,det]=objective(sw,p,altered);
        assert(~det.success,'Accepted a positive count with zero fitted mean.');
    end
end
end

function [lo,hi,lg,z]=box(sw,ctx,y,S)
if sw
    [lo,hi,lg,z]=spatialWaveSearchSpace(y,ctx.flag1,ctx.method1,S,ctx.I0,1);
    assert(lo(5)==0 && hi(5)==0 && z(5)==0,'Expected q fixed for a single component.');
else
    [lo,hi,lg,z]=subepidemicSearchSpace(1,y,ctx.flag1,ctx.method1,S,ctx.onset_fixed);
end
end

function [t,eff]=series(sw,y,span,m,S)
if sw
    [t,info]=spatialWaveFitSeries(y,span,m,S);
else
    [t,info]=subepidemicFitSeries(y,span,m,S);
end
t=t(:); eff=info.smoothingSpan;
expected=y(:); expectedSpan=span;
if S.countLikelihoodOnRawData && ismember(m,[1 3 4 5]), expectedSpan=1; end
if expectedSpan>1
    assert(expectedSpan==7);
    for j=1:numel(y), expected(j)=mean(y(max(1,j-3):min(numel(y),j+3))); end
end
assert(eff==expectedSpan,'Unexpected smoothing span for method %d.',m);
checkClose(t,expected,1e-10,'raw count or moving average');
end

function p=expand(p,sw)
if sw, p=[p(:,1:4) zeros(size(p,1),1) p(:,5:6)]; end
end

function p=stripQ(p,sw)
if sw, p(:,5)=[]; end
end

function [inc,x]=trajectory(sw,p,c,total)
grid=(0:total-1)';
if sw
    ext=struct('extraPatches',3,'unlockTime',numel(c.timevect)-1);
    [~,x,inc,~,a]=simulateSpatialWave(grid,c.I0,1,c.onset_fixed,0,c.flag1,c.typedecline1, ...
        p(1),p(2),p(3),p(4),p(5),c.odeOptions,ext);
    assert(a.nActive==1 && a.extraPatches==0,'Unexpected additional spatial component.');
else
    [~,x,inc]=simulateSubepidemic(grid,c.I0,1,c.onset_fixed,0,c.flag1, ...
        p(1),p(2),p(3),p(4),c.odeOptions);
end
assert(isequal(size(x),[total 1]) && all(isfinite(inc)) && all(inc>=0));
inc=inc(:);
end

function [v,det]=objective(sw,p,c)
if sw
    [v,det]=spatialWaveObjective(p,c);
else
    [v,det]=subepidemicObjective(p,c);
end
end

function [ic,k,ne]=criterion(sw,c,p,v,dist,free)
if sw
    adj=spatialWaveAICcAdjustment(c.method1,c.ydata,c.I0,p(end-1),p(end),true);
else
    adj=subepidemicAICcAdjustment(c.method1,c.ydata,c.I0,p(end-1),p(end));
end
[ic,~,~,k,ne]=getAICc(c.method1,dist,1,c.flag1,1,v,numel(c.ydata),c.onset_fixed,adj,free);
assert(isfinite(ic) && ne==numel(c.ydata)-1);
end

function starts=makeStarts(sw,lo,hi,lg,z,n,jitter)
cfg=struct('LB',lo,'UB',hi,'isLog',lg,'z0',z);
if sw
    map=spatialWaveUnitMap('make',cfg);
    starts=spatialWaveStartPoints(map,n,jitter,z);
else
    map=subepidemicUnitMap('make',cfg);
    starts=subepidemicStartPoints(map,n,jitter,z);
end
end

function row=runCase(sw,c,S,m,dist,y,allY,native,B,seed)
n=numel(y); T=numel(allY); H=T-n;
c.method1=m;
[c.ydata,c.smoothingSpan]=series(sw,y,7,m,S);
[lo,hi,lg,guess]=box(sw,c,y,S);
if sw, draw=@spatialWaveRandomDraw; else, draw=@subepidemicRandomDraw; end
% Same physical coordinates, including every starting point. For one patch
% q is inactive. The unused NB parameters are projected onto their bounds.
z=[.13 1 1 250 .7 1.35; .08 1 1 400 .2 1; ...
   .18 1 1 220 1.5 1.7; .1 1 1 300 .05 .8];
if m==4, z(1,5)=.2; end
if m==5, z(1,5)=.3; end
starts=min(max(expand(z,sw),lo),hi);
if native
    reseed(seed);
    starts=makeStarts(sw,lo,hi,lg,guess,6,0);
    starts=[starts(end,:); starts(1:end-1,:)];
else
    % One continuous coordinate. This is a controlled optimizer check.
    lo(2:end)=starts(1,2:end); hi(2:end)=lo(2:end);
    lo(1)=.04; hi(1)=.30;
end
reseed(seed);
[P,v]=fitOne(sw,c,S,lo,hi,lg,starts,native);
[check,detail]=objective(sw,P,c);
assert(detail.success && detail.nActive==1 && isfinite(v));
checkClose(check,v,1e-8,'accepted objective');
fit=detail.curve(:);
[ic,k,ne]=criterion(sw,c,P,v,dist,hi>lo);
if m==2
    assert(all(fit>0),'The Pearson fixture requires positive means.');
    pearson=(c.ydata-fit).^2./fit;
    checkClose(v,sum(pearson),1e-8,'Pearson statistic');
    checkClose(ic,2*sum(pearson(2:end))+2*k+2*k*(k+1)/(ne-k-1),1e-8,'penalized Pearson score');
    assert(spatialWaveErrorStructure(2,1)==1 && getSpatialWaveObjective([0;3],[0;2],2)==.5);
end
scale=noiseScale(dist,y,fit,k,P);
raw=zeros(n,B);
sets=cell(B,1);
for j=1:B
    raw(:,j)=draw(seed,'bootstrap',1,j,@AddPoissonError,cumsum(fit),1,dist,scale,P(end));
    sets{j}=draw(seed,'refit',1,j,@makeStarts,sw,lo,hi,lg,P,1,1);
end
assert(isequal(size(raw),[n B]) && all(raw(1,:)==y(1)) && all(isfinite(raw(:))));
if ismember(dist,1:5)
    assert(all(raw(:)>=0 & raw(:)==round(raw(:))),'Count noise was not integral.');
end
% Use the generated starts for each refit. The separate wrapper check
% tests the complete ABC and Multiple paths with fixed parameters.
if native && sw
    [est,diag]=spatialWaveBootstrapRefits(c,raw,P,lo,hi,lg,sets,S,false);
    assert(all(diag.success) && ~any(diag.usedFallback) && all(diag.nActive==1), ...
        'SW-20 unresolved bootstrap fit for (%d,%d). Check diagnostics.',m,dist);
    obj=diag.fval(:);
else
    est=zeros(B,numel(P)); obj=zeros(B,1);
    for j=1:B
        cb=c;
        cb.ydata=series(sw,raw(:,j),c.smoothingSpan,m,S);
        [est(j,:),obj(j)]=fitOne(sw,cb,S,lo,hi,lg,sets{j},native);
    end
end
model=zeros(T,B); pred=zeros(T,20*B);

for j=1:B
    % Check the objective reported for the refit on its exact fitted target.
    cb=c; cb.ydata=series(sw,raw(:,j),c.smoothingSpan,m,S);
    [score,info]=objective(sw,est(j,:),cb);
    assert(info.success && info.nActive==1);
    checkClose(score,obj(j),1e-7,'bootstrap objective');
    model(:,j)=trajectory(sw,est(j,:),c,T);
    s=scale;
    if ismember(dist,[3 4 5]), s=est(j,end-1); end
    pred(:,20*(j-1)+(1:20))=draw(seed,'forecast',1,j,@AddPoissonError,cumsum(model(:,j)),20,dist,s,est(j,end));
end
train=[c.timevect y]; truth=[(0:T-1)' allY];
if sw, point=spatialWavePointForecast(pred); else, point=subepidemicPointForecast(pred); end
[~,W,~,Q,lead]=computeWIS(train,truth,pred,H);
% Assign every output directly so MATLAB resolves the indexed values as arrays.
[~,~,~,~,~,rmseByLead,mseByLead,maeByLead,coverageByLead,misByLead] = ...
    computeforecastperformance(train,truth,point,pred,H);
assert(isequal(size(Q),[H 23]) && all(all(diff(Q,1,2)>=-1e-10)) && all(Q(:)>=0));
scores=[rmseByLead(:,2) mseByLead(:,2) maeByLead(:,2) ...
    coverageByLead(:,2) misByLead(:,2) W(:,2) lead(:)];
assert(isequal(size(scores),[14 7]) && all(isfinite(scores(:))));
checkClose(W(end,2),mean(lead),1e-9,'mean WIS');
checkClose(maeByLead(end,2),mean(abs(Q(:,12)-allY(n+1:end))),1e-9,'predictive median MAE');
row=struct('initialStarts',stripQ(starts,sw),'refitStarts',stripQ(vertcat(sets{:}),sw), ...
    'span',c.smoothingSpan,'target',c.ydata,'params',stripQ(P,sw), ...
    'objective',v,'AICc',ic,'k',k,'nEff',ne,'fit',fit,'scale',scale, ...
    'raw',raw,'refits',stripQ(est,sw),'refitObjective',obj,'model',model(n+1:end,:), ...
    'quantiles',Q,'scores',scores);
if m==2
    row.penalizedPearson=row.AICc;
    row=rmfield(row,'AICc');
end
end

function s=noiseScale(dist,y,fit,k,p)
switch dist
    case {0,6}
        s=sqrt(sum((fit-y).^2)/(numel(y)-k));
        if dist==6, s=s/sqrt(2); end
    case 1
        s=1; % ignored by the Poisson generator
    case 2
        use=isfinite(y) & isfinite(fit) & fit>=0.5;
        use(1)=false;
        dof=nnz(use)-(k-1);
        s=1;
        if dof>0, s=max(1,sum((y(use)-fit(use)).^2./fit(use))/dof); end
        checkClose(rankedBootstrapDispersion(y,fit,k),s,1e-10,'Pearson scale');
    otherwise
        s=p(end-1);
end
end

function [p,v]=fitOne(sw,c,S,lo,hi,lg,starts,native)
p=starts(1,:);
if native
    if sw
        [p,v,info]=fitSpatialWaveModel(c,p,lo,hi,lg,starts,0,S);
    else
        [p,v,info]=fitSubepidemicModel(c,p,lo,hi,lg,starts,0,S);
    end
    assert(info.success && info.nActive==1,'Unresolved native fit for method %d. %s',c.method1,info.message);
else
    fun=@(r) objective(sw,[r p(2:end)],c);
    [r,v,flag]=fminbnd(fun,lo(1),hi(1),optimset('TolX',1e-8,'Display','off'));
    p(1)=r; assert(flag>0 && isfinite(v),'Rate optimization failed.');
end
end

function gaps=compareFields(left,right,tol,label)
gaps=struct();
for f=fieldnames(left)'
    name=f{1};
    gaps.(name)=checkClose(left.(name),right.(name),tol,[label ' / ' name]);
end
end

function gap=checkClose(a,b,tol,label)
assert(~isempty(a) && isequal(size(a),size(b)) && all(isfinite(a(:))) && ...
    all(isfinite(b(:))),'Invalid shape or nonfinite value in %s.',label);
delta=abs(a(:)-b(:)); gap=max(delta);
limit=tol*(1+max(abs(a(:)),abs(b(:))));
bad=find(delta>limit,1);
if ~isempty(bad)
    error('OnePatch:Mismatch','%s differs at element %d. %.12g versus %.12g, tolerance %.3g.', ...
        label,bad,a(bad),b(bad),limit(bad));
end
end

function R=wrapperCheck(sp,sw,B)
yfile=fullfile('input','daily-SARS-cases-Singapore-04-21-2003.txt');
y=load(fullfile(sp,yfile),'-ascii');
assert(numel(y)==56 && isequal(y,load(fullfile(sw,yfile),'-ascii')));
cases=[0 0;0 1;0 2;1 1;6 6;6 1];
evalc('S=wrapperSide(sp,false,y(:),cases,B,0);');
evalc('W=wrapperSide(sw,true,y(:),cases,B,3);');
R=struct('status','REVIEW','B',B,'pairs',cases,'seed',1307, ...
    'columns',{{'method1','dist1','maxFitGap','AICcGap','maxDrawGap','maxRefitObjectiveGap'}}, ...
    'summary',zeros(size(cases,1),6));
for idx=1:size(cases,1)
    a=S{idx}; b=W{idx};
    assert(isequal(a.raw,b.raw),'Raw counts or continuous bootstrap observations differ.');
    assert(isequal(a.refits,b.refits),'Fixed growth parameters changed in a refit.');
    gaps=[max(abs(a.fit-b.fit)),abs(a.ic-b.ic),max(abs(a.raw(:)-b.raw(:))), ...
        max(abs(a.objectives-b.objectives))];
    assert(all(isfinite(gaps)) && max(gaps)<1e-7,'Fixed comparison failed.');
    R.summary(idx,:)=[cases(idx,:) gaps];
end
R.status='PASS';
fprintf('PASS  ABC and Multiple, %d cases x %d replicates. Maximum absolute gap %.4g.\n', ...
    size(cases,1),B,max(max(R.summary(:,3:end))));
end

function result=wrapperSide(folder,isWave,y,cases,B,starts)
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
global flag1 timevect ydata yfit I0 npatches onset_thr factor1 LBe UBe
global invasions timeinvasions Cinvasions typedecline1 subepicurves
saved={method1,dist1,npatches_fixed,onset_fixed,smoothfactor1,calibrationperiod1, ...
    flag1,timevect,ydata,yfit,I0,npatches,onset_thr,factor1,LBe,UBe, ...
    invasions,timeinvasions,Cinvasions,typedecline1,subepicurves};
home=pwd; oldPath=path; oldRng=rng; aux={};
if exist('OCTAVE_VERSION','builtin'), aux={randp('state'),randg('state')}; end
work=tempname; mkdir(work);
guard=onCleanup(@() restoreWrapper(home,oldPath,oldRng,aux,work,saved)); %#ok<NASGU>
cd(work); mkdir output
settings='options_fit_settings';
if isWave, settings='options_fit_settings_sw'; end
file=fopen([settings '.m'],'w'); assert(file~=-1);
fprintf(file,'function U=%s()\nload(''controls.mat'',''U'');\nend\n',settings);
fclose(file);
resetShared(); addpath(folder,'-begin'); rehash
assert(strcmpi(fileparts(which('fittingModifiedLogisticFunctionPatchMultiple')),folder));
assert(strcmpi(fileparts(which('fittingModifiedLogisticFunctionPatchABC')),folder));
assert(strcmpi(fileparts(which(settings)),work));
U=struct('rngSeed',1307,'rLB',.54,'rUB',.54,'pLB',.6,'pUB',.6, ...
    'KLB',280,'KUB',280,'useParallel',false,'bootstrapStarts',starts);
if isWave
    U.weekdayAdjustment=false; U.checkPatchLimit=false;
else
    U.adaptiveMultiStart=false; U.adaptiveThreshold=false;
end
save('controls.mat','U','-mat');
npatches_fixed=1; onset_fixed=0; smoothfactor1=7; calibrationperiod1=numel(y);
data=[(0:numel(y)-1)' y]; rows=1:numel(y);
result=cell(1,size(cases,1));
for j=1:size(cases,1)
    method1=cases(j,1); dist1=cases(j,2); factor1=[];
    if isWave
        spatialWaveSeed('Fixed growth check');
        [ranking,params]=fittingModifiedLogisticFunctionPatchABC( ...
            'check.txt',data,1,rows,B,1,1,3,false);
        assert(params(1,5)==0,'Expected inactive q to be fixed at zero.');
        [P,n,~,~,raw,fit,~,~,ic,~,~,~,~,info]=fittingModifiedLogisticFunctionPatchMultiple( ...
            ranking,1,params,data,1,rows,B,1,3,1,false);
        assert(all(P(:,5)==0)); P(:,5)=[];
    else
        subepidemicSeed('Fixed growth check');
        [ranking,params]=fittingModifiedLogisticFunctionPatchABC( ...
            'check.txt',data,1,rows,B,1,3,false);
        [P,n,~,raw,fit,~,~,ic,~,~,info]=fittingModifiedLogisticFunctionPatchMultiple( ...
            ranking,params,data,1,rows,B,1,3,1,false);
    end
    assert(n==1 && all(info.success) && ~any(info.usedFallback));
    if method1==0 && dist1==2
        assert(strcmp(info.dispersion.method,'pearson') && info.dispersion.numModelParams==0);
        checkClose(info.dispersion.factor1,noiseScale(2,y,fit(:),1,[]),1e-10,'fixed-fit dispersion');
    end
    assert(size(raw,2)==B && all(raw(1,:)==y(1)) && ~isequal(raw(:,1),raw(:,2)));
    result{j}=struct('refits',P,'fit',fit(:),'raw',raw,'ic',full(ic),'objectives',info.fval(:));
end
end

function resetShared()
clear fittingModifiedLogisticFunctionPatchABC fittingModifiedLogisticFunctionPatchMultiple
clear getAICc get_nparams modifiedLogisticGrowthPatch AddPoissonError getMeanVarianceRatio
clear rankedBootstrapDispersion estimatePearsonDispersion
clear options_fit_settings options_fit_settings_sw
end

function restoreWrapper(home,oldPath,oldRng,aux,work,saved)
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
global flag1 timevect ydata yfit I0 npatches onset_thr factor1 LBe UBe
global invasions timeinvasions Cinvasions typedecline1 subepicurves
[method1,dist1,npatches_fixed,onset_fixed,smoothfactor1,calibrationperiod1, ...
    flag1,timevect,ydata,yfit,I0,npatches,onset_thr,factor1,LBe,UBe, ...
    invasions,timeinvasions,Cinvasions,typedecline1,subepicurves]=deal(saved{:});
cd(home); resetShared(); path(oldPath);
if ~isempty(aux) && ~strcmp(path,oldPath), addpath(oldPath,'-begin'); end
rng(oldRng);
if ~isempty(aux), randp('state',aux{1}); randg('state',aux{2}); end
if isfolder(work), rmdir(work,'s'); end
end
