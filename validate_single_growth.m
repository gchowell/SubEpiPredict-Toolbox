function R = validate_single_growth(mode,options)
%VALIDATE_SINGLE_GROWTH Matched retrospective SubEpiPredict/GrowthPredict study.
%   R = validate_single_growth('pilot');    % 3 GLM fits per toolbox, B=10
%   R = validate_single_growth('full');     % 3 series x 3 origins x 7 models
%   Reissue the same command to resume. Run only one process per output folder.
%   Optional fields in the second argument (a struct):
%     subDir, growthDir  Paths to code folders or their enclosing repositories
%     out                Dedicated results folder, absolute or relative to pwd
%     flags              GrowthPredict model flags from -1 through 5
%     datasets           Dataset indices [1 2 3] (US, Chile, cholera)
%     windows            Origin indices [1 2 3] within each series
%     B                  Requested bootstrap count per model per origin
%     starts, bootStarts Native start budgets (10 and 1 for full)
%     method             1 Poisson (default) or 0 least squares
%     useParallel        Enable parallel local solves in native optimizers
%     seed               Reproducible nonnegative integer
%
% All counts, source file names and origins are embedded below. Each fit sees
% only the training prefix, raw weekly counts and fixed I0. Forecasts cover
% four subsequent weeks, with no updating during the forecast horizon.
% Both methods use conditional Poisson resampling and prediction. Each native
% fit retains its own search bounds. Each refit uses its original fit's box.
% Parameter intervals are 95% percentile intervals. Predictive intervals
% include observation noise. The predictive median is the scored forecast.
% Use the pilot for checking the workflow only. Do not use it for inference.
% Results go to single_growth_results/<mode> beside this file unless out
% is set. In that folder, parameters.csv compares estimates and confidence
% limits. forecasts.csv contains each target and its predictive limits.
% scores.csv and scores_by_model.csv report MAE, RMSE, coverage, interval
% width and WIS using matched targets. diagnostics.csv includes all jobs,
% bound hits and yield. exceptions.csv lists failures and outer retries.
% COMPLETE denotes computation, not statistical equivalence. A pair needs
% >=95% valid refits on each side to contribute to the comparison.
% Repeating the same command continues from checkpoints every ten refits.
% Use a new out folder if the source code or settings change.
%
% This benchmark calls the native fitters and simulators with a shared
% evaluation protocol. It does not run either toolbox's model selection.
if nargin<1 || isempty(mode), mode='pilot'; end
if nargin<2, options=struct(); end
mode=lower(char(mode));
assert(ismember(mode,{'pilot','full'}),'Choose pilot or full.');
home=pwd; oldrng=rng; oldp=[];
if exist('OCTAVE_VERSION','builtin'), oldp=randp('state'); end
cleanup=onCleanup(@() sg_restore_session(home,oldrng,oldp)); %#ok<NASGU>
here=fileparts(mfilename('fullpath'));
D=sg_real_data();
c=sg_options(mode,options,here);
sg_dependencies(c);
% Record the code, data and settings to prevent stale checkpoint reuse.
identity=sg_identity(c,D,[mfilename('fullpath') '.m']);
manifest=fullfile(c.out,'manifest.mat');
if isfile(manifest)
    prior=load(manifest,'payload');
    if ~isequaln(prior.payload,identity)
        error('SingleGrowth:Stale','Settings, source files or software changed. Specify a new options.out folder.');
    end
else
    listing=dir(c.out);
    if any(~ismember({listing.name},{'.','..'}))
        error('SingleGrowth:NotEmpty','Choose an empty output folder with options.out.');
    end
    sg_save(manifest,identity);
end
fprintf('SubEpiPredict   %s\nGrowthPredict   %s\nResults         %s\n',c.subDir,c.growthDir,c.out);
fprintf('%s | %d origins x %d models | B=%d | four weekly leads\n', ...
    upper(mode),numel(c.datasets)*numel(c.windows),numel(c.flags),c.B);
if strcmp(mode,'pilot'), fprintf('Pilot only. Interval estimates are for testing the workflow.\n'); end
L=sg_plan(D,c);
sg_inputs(D,c,L);
rows=struct('diagnostics',[],'parameters',[],'forecasts',[],'scores',[],'exceptions',[]);
for k=1:numel(L)
    j=L(k); data=D(j.d); train=data.y(1:j.n);
    fprintf('[%d/%d] %s | n=%d | %s\n',k,numel(L),data.id,j.n,j.model);
    file=fullfile(c.out,[j.name '.mat']);
    % No future observations are arguments to sg_run_pair.
    [J,reused]=sg_run_pair(train,j,c,file);
    cd(home);
    truth=data.y(j.n+(1:c.H));
    rows=sg_report(rows,J,j,c,truth);
    % Leave the last complete reports intact while reading cached jobs.
    if ~reused || k==numel(L), pooled=sg_write_reports(rows,c,L); end
end
countOK=sum(strcmp(rows.diagnostics(2:end,7),'COMPLETE'));
R=struct('out',c.out,'mode',mode,'planned',numel(L),'scored',countOK, ...
    'needsReview',numel(L)-countOK,'status','COMPLETE','settings',c);
if R.needsReview>0, R.status='REVIEW'; end
if strcmp(mode,'pilot'), R.status=['PILOT_' R.status]; end
R.diagnostics=rows.diagnostics; R.scores=rows.scores;
R.parameters=rows.parameters; R.forecasts=rows.forecasts;
R.scoresByModel=pooled; R.exceptions=rows.exceptions;
R.subDir=c.subDir; R.growthDir=c.growthDir;
fprintf('%s. Scored %d of %d paired comparisons. Inspect diagnostics.csv.\n',R.status,R.scored,R.planned);
fprintf('Output folder   %s\n',R.out);
end

function c=sg_options(mode,user,here)
c=struct('subDir','','growthDir','','out',fullfile(here,'single_growth_results',mode), ...
    'method',1,'B',200,'starts',10,'bootStarts',1,'useParallel',false, ...
    'flags',-1:5,'datasets',1:3,'windows',1:3,'seed',271828);
if strcmp(mode,'pilot'), c.flags=1; c.windows=2; c.B=10; c.starts=3; end
assert(isstruct(user) && isscalar(user),'Options must be a scalar struct.');
for f=fieldnames(user)'
    assert(isfield(c,f{1}),'Unknown validation option %s.',f{1});
    c.(f{1})=user.(f{1});
end
for f={'B','starts','bootStarts','seed'}
    v=c.(f{1});
    assert(isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v) && v==fix(v) && ...
        v>=double(~strcmp(f{1},'seed')) && v<=1e8,'Invalid option %s.',f{1});
    c.(f{1})=double(v);
end
assert(c.B>=2 && c.B<=100000,'Use 2 to 100000 bootstrap datasets.');
assert(isnumeric(c.method) && isscalar(c.method) && ismember(c.method,[0 1]),'method must be 0 or 1.');
assert(isscalar(c.useParallel) && (islogical(c.useParallel) || isnumeric(c.useParallel)) && ...
    ismember(c.useParallel,[0 1]),'useParallel must be logical.');
c.useParallel=logical(c.useParallel);
for f={'flags','datasets','windows'}
    v=c.(f{1}); allowed=1:3;
    if strcmp(f{1},'flags'), allowed=-1:5; end
    assert(isnumeric(v) && isvector(v) && ~isempty(v) && all(ismember(v,allowed)) && ...
        numel(unique(v))==numel(v),'Invalid selection %s.',f{1});
    c.(f{1})=double(v(:).');
end
c.mode=mode; c.H=4; c.noiseDraws=20; c.minFraction=.95;
c.out=char(c.out);
assert(~isempty(c.out),'Choose a dedicated results folder.');
if ~isfolder(c.out), [ok,msg]=mkdir(c.out); assert(ok,'%s',msg); end
[ok,a]=fileattrib(c.out); assert(ok && isscalar(a),'Cannot resolve output folder.'); c.out=a.Name;
% Reuse the user's chosen paths on resume or after a successful pilot.
paths={fullfile(c.out,'manifest.mat'),fullfile(here,'single_growth_results','pilot','manifest.mat')};
for k=1:numel(paths)
    if isfile(paths{k})
        old=load(paths{k},'payload');
        if isfield(old,'payload') && isfield(old.payload,'settings')
            last=old.payload.settings;
            if isempty(c.subDir) && isfolder(last.subDir), c.subDir=last.subDir; end
            if isempty(c.growthDir) && isfolder(last.growthDir), c.growthDir=last.growthDir; end
        end
    end
end
c.subDir=sg_dir(c.subDir,'SubEpiPredict',here, ...
    {'ensemble n-subepidemic code v1.0','ensemble n-subepidemic code'}, ...
    {'fitSubepidemicModel','subepidemicFitSettings','simulateSubepidemic','subepidemicSearchSpace','AddPoissonError'});
c.growthDir=sg_dir(c.growthDir,'GrowthPredict',here,{'forecasting_growthmodels code'}, ...
    {'fit_model','growthIncidenceCurve','growthObjectiveValue','initialParams','AddErrorStructure'});
end

function folder=sg_dir(requested,label,here,children,required)
if isempty(requested)
    folder=sg_find_dir(here,children,required);
    if isempty(folder), folder=sg_find_dir(pwd,children,required); end
    if ~isempty(folder), return, end
    if ~usejava('desktop')
        error('SingleGrowth:Path','Specify options.subDir and options.growthDir. Missing %s.',label);
    end
    requested=uigetdir(here,['Select the ' label ' MATLAB code folder or repository']);
    if isequal(requested,0), error('SingleGrowth:Cancel','Folder selection cancelled.'); end
end
folder=sg_find_dir(char(requested),children,required);
if isempty(folder)
    error('SingleGrowth:Path','No complete %s MATLAB installation at %s. Choose its code folder containing %s.m.', ...
        label,char(requested),required{1});
end
end

function folder=sg_find_dir(root,children,required)
folder='';
names=[{''} children];
for k=1:numel(names)
    d=fullfile(root,names{k});
    if isfolder(d) && all(cellfun(@(f) isfile(fullfile(d,[f '.m'])),required))
        [ok,a]=fileattrib(d);
        if ok && isscalar(a), folder=a.Name; return, end
    end
end
end

function sg_dependencies(c)
cd(c.subDir);
opts=subepidemicFitSettings();
assert(isfield(opts,'legacyBounds'),'Install the m8 SubEpiPredict replacements first.');
missing={};
for name={'fmincon','optimoptions','createOptimProblem','MultiStart','CustomStartPointSet','poissrnd'}
    if isempty(which(name{1})), missing{end+1}=name{1}; end %#ok<AGROW>
end
if ~isempty(missing)
    error('SingleGrowth:Dependencies', ...
        ['This run requires MATLAB with Optimization, Global Optimization, and Statistics and Machine Learning toolboxes. ' ...
         'Missing functions include %s.'],strjoin(missing,', '));
end
if c.useParallel && isempty(which('parpool'))
    error('SingleGrowth:Parallel','Set useParallel=false or install Parallel Computing Toolbox.');
end
cd(c.growthDir);
assert(nargin('fit_model')==8,'Update GrowthPredict to a version with fit options and bootstrap bounds.');
end

function identity=sg_identity(c,D,self)
identity=struct('settings',c,'version',version,'platform',computer,'runner',fileread(self));
identity.data=D;
% Store the relevant function text rather than relying on file timestamps.
a={'fitSubepidemicModel','simulateSubepidemic','subepidemicSimulateRefit','subepidemicObjective', ...
    'subepidemicIncidence','subepidemicSearchSpace','subepidemicUnitMap','subepidemicStartPoints', ...
    'initializeSubepidemicState','subepidemicOdeOptions','subepidemicFitSettings', ...
    'modifiedLogisticGrowthPatch','AddPoissonError','unpackSubepidemicParameters'};
b={'fit_model','growthObjective','growthObjectiveValue','growthIncidenceCurve','growthODEOptions', ...
    'modifiedLogisticGrowth','initialParams','AddErrorStructure','growthValidateTimeGrid','growthValidateCounts'};
names=[a b]; roots=[repmat({c.subDir},1,numel(a)) repmat({c.growthDir},1,numel(b))];
for k=1:numel(names)
    identity.code.(names{k})=fileread(fullfile(roots{k},[names{k} '.m']));
end
end

function L=sg_plan(D,c)
labels={'EXP','GGM','GLM','GRM','Logistic','Richards','Gompertz'};
L=struct([]);
for d=c.datasets
    for w=c.windows
        n=D(d).origins(w);
        for flag=c.flags
            j=struct('id',D(d).id,'d',d,'n',n,'origin',D(d).firstIndex+n-1, ...
                'flag',flag,'model',labels{flag+2},'seed',c.seed+1e7*((d-1)*21+(w-1)*7+flag+1));
            j.name=sprintf('%s_n%03d_%s',j.id,n,j.model);
            if isempty(L), L=j; else, L(end+1)=j; end %#ok<AGROW>
        end
    end
end
end

function sg_inputs(D,c,L)
obs={'Dataset','SourceWeekIndex','WeeklyCases','SourceFile','GrowthPredictCommit'};
for d=c.datasets
    for i=1:numel(D(d).y)
        obs(end+1,:)={D(d).id,D(d).firstIndex+i-1,D(d).y(i),D(d).source,D(d).revision}; %#ok<AGROW>
    end
end
sg_csv(fullfile(c.out,'observations.csv'),obs);
plan={'Dataset','TrainN','OriginIndex','GP_Flag','Model','Method','B','HoldoutFirst','HoldoutLast','Seed','Checkpoint'};
for j=L
    plan(end+1,:)={j.id,j.n,j.origin,j.flag,j.model,c.method,c.B,j.origin+1,j.origin+c.H,j.seed,[j.name '.mat']}; %#ok<AGROW>
end
sg_csv(fullfile(c.out,'plan.csv'),plan);
end

function [J,reused]=sg_run_pair(y,j,c,file)
reused=false;
% Partition random streams by dataset, origin, model, replicate and task.
% Simulated counts come from each fitted mean. Only the observed counts
% are identical by design. Retrying never redraws a bootstrap dataset.
N=numel(y); sides={'SP','GP'}; dirs={c.subDir,c.growthDir};
if isfile(file)
    x=load(file,'payload'); J=x.payload;
    assert(isequaln(J.job,j) && isequal(J.y,y) && J.B==c.B,'Checkpoint does not match this window.');
    if J.finished, reused=true; fprintf('  Reusing completed checkpoint.\n'); return, end
    fprintf('  Resuming after replicate %d of %d.\n',J.done,c.B);
else
    J=struct('job',j,'y',y,'B',c.B,'done',0,'finished',false);
    for i=1:2
        cd(dirs{i});
        [fit,why,tries]=sg_attempt(sides{i},y,j,c,[],j.seed);
        X=struct('fit',fit,'failure',why,'attempts',tries,'ok',false(c.B,1), ...
            'bootParams',nan(c.B,4),'bootNative',nan(c.B,5+i),'bootObjective',nan(c.B,1), ...
            'bootY',nan(N,c.B),'bound',false(c.B,1),'tries',zeros(c.B,1), ...
            'means',nan(c.H,c.B),'draws',nan(c.H,c.B*c.noiseDraws));
        X.note=repmat({''},c.B,1);
        if isempty(fit), fprintf('  %s calibration failed. %s\n',sides{i},why); end
        J.(sides{i})=X;
    end
    J.finished=isempty(J.SP.fit) || isempty(J.GP.fit);
    sg_save(file,J);
    if J.finished, return, end
end
while J.done<c.B
    stop=min(c.B,J.done+10);
    for i=1:2
        side=sides{i}; cd(dirs{i}); X=J.(side);
        for b=J.done+1:stop
            seed=j.seed+10*b;
            sg_seed(seed);
            yb=sg_noise(side,X.fit.inc(1:N),1);
            X.bootY(:,b)=yb;
            [fit,note,tries]=sg_attempt(side,yb,j,c,X.fit,seed+1);
            X.tries(b)=tries; X.note{b}=note;
            if isempty(fit), continue, end
            mu=fit.inc(N+1:end);
            sg_seed(seed+4);
            % Noise draws at distinct times are independent conditional on
            % the refit. Prepend fixed I0 to draw only the four forecast weeks.
            draws=sg_noise(side,[y(1);mu],c.noiseDraws);
            X.bootParams(b,:)=fit.params; X.bootNative(b,:)=fit.native;
            X.bootObjective(b)=fit.objective; X.bound(b)=fit.boundHit;
            X.means(:,b)=mu; X.draws(:,(b-1)*c.noiseDraws+(1:c.noiseDraws))=draws(2:end,:);
            X.ok(b)=true;
        end
        J.(side)=X;
    end
    J.done=stop; J.finished=stop==c.B;
    sg_save(file,J);
    fprintf('  %d/%d refits attempted per toolbox. Accepted SP %d, GP %d.\n', ...
        stop,c.B,sum(J.SP.ok),sum(J.GP.ok));
end
end

function [fit,note,tries]=sg_attempt(side,y,j,c,base,seed)
% The second attempt increases the number of starting points and changes
% their random seed. It keeps the same data, bounds and initial estimate.
fit=[]; note='';
if isempty(base), starts=c.starts; else, starts=c.bootStarts; end
for tries=1:2
    if tries==2, starts=max(3,2*starts); end
    sg_seed(seed+tries-1);
    try
        fit=sg_native_fit(side,y,j.flag,c.method,c.H,starts,base,c.useParallel);
        return
    catch ex
        % Stop for missing dependencies, bad settings, or programming errors.
        % Only numerical failures are eligible for a retry and exclusion.
        recoverable={'SingleGrowth:SPFit','SingleGrowth:GPFit','SingleGrowth:SPForecast', ...
            'SingleGrowth:InvalidFit','SingleGrowth:Gompertz', ...
            'GrowthPredict:fit_model:MaxAttemptsReached','GrowthPredict:growthIncidenceCurve:InvalidTrajectory', ...
            'GrowthPredict:growthObjectiveValue:InvalidObjective','GrowthPredict:growthObjectiveValue:ZeroCurve', ...
            'SubEpiPredict:InvalidTrajectory','SubEpiPredict:IncompleteIntegration','SubEpiPredict:InvalidSegment'};
        if ~ismember(ex.identifier,recoverable), rethrow(ex); end
        note=strtrim(sprintf('%s [%s] %s',note,ex.identifier,ex.message));
    end
end
end

function z=sg_noise(side,inc,M)
if strcmp(side,'SP')
    z=AddPoissonError(cumsum(inc(:)),M,1,1,1);
else
    z=AddErrorStructure(cumsum(inc(:)),M,1,1,1,1);
end
assert(isequal(size(z),[numel(inc),M]) && all(z(1,:)==inc(1)) && ...
    all(isfinite(z(:)) & z(:)>=0 & z(:)==floor(z(:))),'Invalid Poisson sample.');
end

function sg_seed(seed)
rng(seed,'twister');
if exist('OCTAVE_VERSION','builtin'), randp('state',seed); end
end

function sg_save(file,payload)
tmp=[tempname(fileparts(file)) '.mat'];
save(tmp,'payload','-v7');
[ok,msg]=movefile(tmp,file,'f'); assert(ok,'%s',msg);
end

function sg_restore_session(home,oldrng,oldp)
cd(home);
rng(oldrng);
if ~isempty(oldp), randp('state',oldp); end
end

function rows=sg_report(rows,J,j,c,truth)
prefix={'Dataset','TrainN','OriginIndex','GP_Flag','Model','Method'};
key={j.id,j.n,j.origin,j.flag,j.model,c.method};
a=J.SP; b=J.GP;
na=sum(a.ok); nb=sum(b.ok);
status='COMPLETE';
gap=NaN; fitGap=NaN; forecastGap=NaN;
if isempty(a.fit) || isempty(b.fit)
    status='FIT_FAILED';
else
    gap=abs(a.fit.objective-b.fit.objective);
    delta=abs(a.fit.inc-b.fit.inc);
    fitGap=max(delta(1:j.n)); forecastGap=max(delta(j.n+1:end));
    if min(na,nb)<ceil(c.minFraction*c.B)
        status='LOW_YIELD';
    end
end
if isempty(rows.diagnostics)
    rows.diagnostics=[prefix {'Status','Requested','AttemptedEach','SP_Accepted','GP_Accepted', ...
        'SP_OuterRetries','GP_OuterRetries','SP_AtBound','GP_AtBound','SP_BootBoundFraction', ...
        'GP_BootBoundFraction','SP_Objective','GP_Objective','AbsObjectiveGap','MaxAbsFittedGap', ...
        'MaxAbsPointForecastGap','SP_CalibrationMessage','GP_CalibrationMessage'}];
    rows.exceptions=[prefix {'Toolbox','Replicate','OuterAttempts','Accepted','Reason'}];
end
ao=NaN; bo=NaN; ah=NaN; bh=NaN;
if ~isempty(a.fit), ao=a.fit.objective; ah=double(a.fit.boundHit); end
if ~isempty(b.fit), bo=b.fit.objective; bh=double(b.fit.boundHit); end
rows.diagnostics(end+1,:)=[key {status,c.B,J.done,na,nb,sum(a.tries>1),sum(b.tries>1), ...
    ah,bh,mean(a.bound(a.ok)),mean(b.bound(b.ok)),ao,bo,gap,fitGap,forecastGap,a.failure,b.failure}];
for whichSide={'SP','GP'}
    id=whichSide{1}; X=J.(id);
    if ~isempty(X.failure)
        rows.exceptions(end+1,:)=[key {id,0,X.attempts,double(~isempty(X.fit)),X.failure}];
    end
    for k=find(~cellfun(@isempty,X.note(:))).'
        rows.exceptions(end+1,:)=[key {id,k,X.tries(k),double(X.ok(k)),X.note{k}}]; %#ok<AGROW>
    end
end
% Do not hide incomplete cases or score unmatched forecasts. Low-yield
% calibrations remain in the MAT file, with statuses and counts in the CSV.
if ~strcmp(status,'COMPLETE')
    fprintf('  %s. No scores for this comparison. See diagnostics.csv and exceptions.csv.\n',status);
    return
end
% Each distribution retains its own valid refits. Pairing is by observed
% forecast target. Requiring a draw to succeed in the other optimizer could
% distort the marginal intervals, particularly near a boundary.
[P,F,S]=sg_summary(truth,sg_accepted(a,c),sg_accepted(b,c));
F=[F(:,1),[{'TargetIndex'};num2cell(j.origin+(1:c.H)')],F(:,2:end)];
prefix=[prefix {'SP_Used','GP_Used'}]; key=[key {na,nb}];
rows.parameters=sg_append(rows.parameters,prefix,key,P);
rows.forecasts=sg_append(rows.forecasts,prefix,key,F);
rows.scores=sg_append(rows.scores,prefix,key,S);
fprintf('  Predictive MAE  SP %.4g  GP %.4g  |  max fitted incidence gap %.4g\n',S{2,1},S{2,2},fitGap);
end

function v=sg_accepted(X,c)
v.params=X.fit.params; v.bootParams=X.bootParams(X.ok,:);
v.forecast=X.fit.inc(end-c.H+1:end); v.means=X.means(:,X.ok);
keep=reshape(repmat(X.ok(:).',c.noiseDraws,1),1,[]);
v.draws=X.draws(:,keep);
assert(size(v.draws,2)==c.noiseDraws*sum(X.ok));
end

function rows=sg_append(rows,prefix,key,T)
if isempty(rows), rows=[prefix T(1,:)]; end
rows=[rows;repmat(key,size(T,1)-1,1) T(2:end,:)];
end

function T=sg_write_reports(rows,c,L)
T=[];
for field=fieldnames(rows).'
    name=field{1};
    if ~isempty(rows.(name)), sg_csv(fullfile(c.out,[name '.csv']),rows.(name)); end
end
% One summary per dataset and model. Each origin has exactly four targets.
% Combine squared errors before taking a square root, and retain the maximum
% gap. All other scores are arithmetic means across equal-sized origins.
if isempty(rows.scores), return, end
S=rows.scores;
h={'Dataset','GP_Flag','Model','PlannedOrigins','ScoredOrigins','ScoredTargets'};
T=[h S(1,9:end)];
for d=c.datasets
    for flag=c.flags
        jobs=L([L.d]==d & [L.flag]==flag);
        keep=strcmp(S(2:end,1),jobs(1).id) & cell2mat(S(2:end,4))==flag;
        v=cell2mat(S(1+find(keep),9:end));
        scores=nan(1,size(S,2)-8);
        if any(keep)
            scores=mean(v,1);
            scores(3:4)=sqrt(mean(v(:,3:4).^2,1));
            scores(end)=max(v(:,end));
        end
        T(end+1,:)=[{jobs(1).id,flag,jobs(1).model,numel(jobs),sum(keep),sum(keep)*c.H} num2cell(scores)]; %#ok<AGROW>
    end
end
sg_csv(fullfile(c.out,'scores_by_model.csv'),T);
end

function sg_csv(file,C)
tmp=[tempname(fileparts(file)) '.csv'];
fid=fopen(tmp,'w');
if fid<0, error('SingleGrowth:Output','Cannot write %s.',tmp); end
finish=onCleanup(@() fclose(fid));
for i=1:size(C,1)
    line=cell(1,size(C,2));
    for k=1:size(C,2)
        v=C{i,k};
        if isnumeric(v) || islogical(v)
            assert(isscalar(v),'Expected one numeric value per CSV cell.');
            line{k}=sprintf('%.16g',v);
        else
            s=regexprep(char(v),'[\r\n]+',' ');
            line{k}=['"' strrep(s,'"','""') '"'];
        end
    end
    fprintf(fid,'%s\n',strjoin(line,','));
end
[msg,err]=ferror(fid); assert(err==0,'%s',msg);
clear finish
[ok,msg]=movefile(tmp,file,'f'); assert(ok,'%s',msg);
end

function D=sg_real_data()
%SG_REAL_DATA Fixed weekly incidence for a paired retrospective benchmark.
% Public examples from gchowell/GrowthPredict-Toolbox at the revision below.
% See README.md (Scores at each horizon and the baseline), options_fit_mpoxCDC.m,
% options_fit_mpoxChile.m and options_fit_cholera.m. The cholera series has
% no location label here. The separate Malawi options point to simulated data.
%
% Each row of the source files is [index, weekly case count]. The US vector
% also equals the differences after prepending 0 to column 2 of SubEpiPredict
% input/Cumulative_Most_Recent_Timeseries_US-CDC.txt at commit 9553b68981240eb511cd21bfdfc6c29e2613b8b5.
% These snapshots support retrospective forecasts, not real-time vintages.
%
% For origin n, train only on y(1:n) and verify at y(n+(1:4)). Source index
% of lead h is firstIndex+n-1+h. Fixed origins are lengths after trimming.
% There is no smoothing, interpolation, or deletion of internal zeros.
rev='17a0ff30cc91a2d741c408fff68b728fc8f20195';
folder='forecasting_growthmodels code/input/';

D(1).id='mpox_US'; D(1).unit='week'; D(1).firstIndex=0;
D(1).source=[folder 'Most_Recent_Timeseries_US-CDC.txt'];
D(1).revision=rev; D(1).origins=[12 20 28];
D(1).y=[ ...
    14 16 34 80 149 261 479 1012 1664 2205 2679 3132 ...
    3027 2664 2446 1925 1727 1330 1082 804 669 546 404 329 ...
    277 232 174 133 102 84 34 37].';

D(2).id='mpox_Chile'; D(2).unit='week'; D(2).firstIndex=0;
D(2).source=[folder 'cases-weekly-mpox-Chile.txt'];
D(2).revision=rev; D(2).origins=[12 20 32];
D(2).y=[ ...
    2 4 7 5 7 16 26 27 66 66 113 115 ...
    138 117 130 107 81 77 42 37 37 28 34 33 ...
    28 23 23 11 7 12 10 5 6 8 4 5 ...
    4 0 2 3 0 1 0 0 0 0 0 1].';

% Omit exactly the 16 leading zero weeks. Retain all later observations.
D(3).id='cholera'; D(3).unit='week'; D(3).firstIndex=16;
D(3).source=[folder 'cholera-epidemic.txt'];
D(3).revision=rev; D(3).origins=[12 24 44];
D(3).y=[ ...
    15 13 22 23 16 3 7 6 7 6 1 4 ...
    1 2 0 0 0 0 0 0 1 5 7 4 ...
    21 10 6 6 3 0 1 0 0 0 3 9 ...
    31 41 44 50 72 77 35 37 23 23 1 16 ...
    12 48 8 4 7 0 1 0 0 0 0 0 ...
    0 0 0 0 0 0 0 0 0 0 0 0 ...
    0 0 0 0 0 0 0 0 0 0 0 0 ...
    0 0 0 0 0 0 0].';

for j=1:numel(D)
    y=D(j).y; n=D(j).origins;
    assert(iscolumn(y) && y(1)>0 && all(isfinite(y) & y>=0 & y==floor(y)));
    assert(all(diff(n)>=4) && min(n)>=12 && max(n)+4<=numel(y));
end
end
function out = sg_native_fit(side,y,flag,method,H,starts,base,useParallel)
% Fit one window with one toolbox's native MATLAB optimizer. Only the
% calibration counts y and the number H of future steps enter this function.
% Native bounds and fitted start vector are frozen for refits of this window.
y = double(y(:));
n = numel(y);
assert(n>=3 && isreal(y) && all(isfinite(y)) && y(1)>0,'Invalid calibration series.');
assert(ismember(flag,-1:5) && ismember(method,[0 1]),'Unsupported model or objective.');
assert(method==0 || all(y>=0 & y==floor(y)),'Poisson fitting requires integer counts.');
assert(ismember(side,{'GP','SP'}),'Unknown toolbox.');
if ~isempty(base)
    assert(base.converged && base.inc(1)==y(1),'Bootstrap refits must preserve the first count.');
end
% Both legacy simulators expose globals. Leave the original values intact
% when switching toolboxes and also if a fit throws an exception.
existing = who('global');
global flag1 method1 timevect ydata invasions timeinvasions Cinvasions
previous = {flag1,method1,timevect,ydata,invasions,timeinvasions,Cinvasions};
guard = onCleanup(@() sg_restore_fit_globals(previous,existing)); %#ok<NASGU>
t = (0:n-1)';
if strcmp(side,'SP')
    sf = max(0,flag);
    opts = subepidemicFitSettings();
    assert(isfield(opts,'legacyBounds'),'Select SubEpiPredict with the m8 changes installed.');
    % Ignore per-study overrides without rewriting the local options file.
    for name={'rLB','rUB','pLB','pUB','aLB','aUB','KLB','KUB'}
        opts.(name{1}) = [];
    end
    opts.legacyBounds = false;
    opts.rBoundsByKernel = true; opts.rRateBounds = [1e-3 10]; opts.rUpperBoundFactor = 10;
    opts.logScaleR = true; opts.logScaleK = true; opts.logScaleAlpha = true;
    opts.optimOptions = struct(); opts.useParallel = useParallel;
    opts.fitMaxAttempts = 3; opts.polish = true;
    opts.polishGradientTol = 10; opts.polishBudget = 100; opts.agreementTol = .01;
    if flag==-1, opts.pLB=1; opts.pUB=1; end
    if isempty(base)
        [lo,hi,logs,seed] = subepidemicSearchSpace(1,y,sf,method,opts,0);
    else
        lo = base.lower; hi = base.upper; seed = base.native;
        logs = logical([1 0 0 1 1 0]) & lo>0 & hi>lo;
    end
    ctx = struct('timevect',t,'ydata',y,'I0',y(1),'npatches',1,'onset_fixed',0,...
        'onset_thr',0,'flag1',sf,'method1',method,'odeOptions',subepidemicOdeOptions());
    [z,value,info] = fitSubepidemicModel(ctx,seed,lo,hi,logs,[],starts,opts);
    if ~info.success || ~isfinite(info.exitflag) || info.exitflag<=0 || info.nActive~=1
        error('SingleGrowth:SPFit','SubEpiPredict did not converge (exit %g). %s',info.exitflag,info.message);
    end
    % SP includes the constant first Poisson term, GP conditions it out.
    if method==1, value = value - (y(1)-y(1)*log(y(1))); end
    [~,~,fitted] = simulateSubepidemic(t,y(1),1,0,0,sf,z(1),z(2),z(3),z(4),ctx.odeOptions);
    future = [];
    if H>0
        [ok,~,forecast,~,msg] = subepidemicSimulateRefit((0:n+H-1)',y(1),1,0,0,sf,z(1),z(2),z(3),z(4));
        if ~ok, error('SingleGrowth:SPForecast','SubEpiPredict forecast failed. %s',msg); end
        future = forecast(n+1:end);
    end
else
    method1 = method;
    opts = struct('useParallel',useParallel,'logscale',true,'kBoundMode','latent');
    if isempty(base)
        seed = initialParams(y,flag);
    else
        seed = base.native; opts.LB = base.lower; opts.UB = base.upper;
    end
    [z,~,fitted,forecast,~,~,value,status,info] = fit_model([t y],seed,1,starts,1,flag,H,opts);
    if ~isfinite(status) || status<=0 || ~info.conditionOnFirst
        error('SingleGrowth:GPFit','GrowthPredict did not return a converged conditional fit (exit %g).',status);
    end
    lo = info.LB; hi = info.UB;
    future = forecast(n+1:end);
end
% Fit and forecast integrations can have slightly different numerical
% tolerances at the join. Bootstrap samples use the calibration curve.
inc = [fitted(:);future(:)]; z = z(:).'; lo = lo(:).'; hi = hi(:).';
if numel(fitted)~=n || numel(inc)~=n+H || inc(1)~=y(1) || any(inc<0) || ...
        ~isreal([z value inc.']) || any(~isfinite([z value inc.']))
    error('SingleGrowth:InvalidFit','Invalid fit or incomplete forecast from %s.',side);
end
% Bound rule shared by the two native diagnostics. Fixed slots never count.
hit = hi>lo & (z<=lo+.001*abs(lo) | z>=hi-.001*abs(hi));
theta = z(1:4);
if ~ismember(flag,[0 1 2]), theta(2)=NaN; end
if ~ismember(flag,[2 4]), theta(3)=NaN; end
if flag<=0, theta(4)=NaN; end
if flag==5 && strcmp(side,'GP')
    % GP has r*exp(-a*t). Convert EACH draw to the SP Gompertz form,
    % dC/dt = r_SP*C*log(K/C), before computing interval endpoints.
    theta = [z(3) NaN NaN exp(log(y(1))+z(1)/z(3))];
    if ~isfinite(theta(4)) || theta(4)<=y(1)
        error('SingleGrowth:Gompertz','GrowthPredict Gompertz K is outside the representable range.');
    end
end
out = struct('params',theta,'native',z,'lower',lo,'upper',hi,'inc',inc,...
    'objective',value,'converged',true,'boundHit',any(hit),'message','');
end

function sg_restore_fit_globals(previous,existing)
global flag1 method1 timevect ydata invasions timeinvasions Cinvasions
[flag1,method1,timevect,ydata,invasions,timeinvasions,Cinvasions] = previous{:};
names = {'flag1','method1','timevect','ydata','invasions','timeinvasions','Cinvasions'};
added = setdiff(names,existing);
if ~isempty(added), clear('global',added{:}); end
end
function [P,F,S] = sg_summary(y,A,B)
% Report paired estimates, lead-specific forecasts and scores by origin.
% A is SubEpiPredict and B is GrowthPredict, both in the same parameterization.
% Parameter CIs and intervals on mean incidence use accepted bootstrap fits.
% Predictive intervals and all scores include observation noise.
y = y(:);
h = numel(y);
assert(h>0 && isreal(y) && all(isfinite(y)) && all(y>=0), ...
    'Supply the same finite held-out counts for both forecasts.');
assert(numel(A.params)==4 && numel(B.params)==4 && ...
    isequal(isnan(A.params(:)),isnan(B.params(:))), ...
    'The two fits must have the same free parameters in [r p a K] order.');
names = {'r','p','a','K'};
P = {'Parameter','SP_Estimate','GP_Estimate','AbsEstimateGap', ...
    'SP_BootMedian','GP_BootMedian','SP_CI95Low','SP_CI95High', ...
    'GP_CI95Low','GP_CI95High','CI95OverlapFraction'};
for k=1:4
    if isnan(A.params(k)), continue, end
    a = sg_percentile_rows(A.bootParams(:,k).',[.025 .5 .975]);
    b = sg_percentile_rows(B.bootParams(:,k).',[.025 .5 .975]);
    intersection = max(0,min(a(3),b(3))-max(a(1),b(1)));
    span = max(a(3),b(3))-min(a(1),b(1));
    % Intersection / union. For disjoint intervals the numerator is zero.
    % Two identical point intervals coincide, two distinct points do not.
    if span==0, overlap = 1; else, overlap = intersection/span; end
    P(end+1,:) = {names{k},A.params(k),B.params(k),abs(A.params(k)-B.params(k)), ...
        a(2),b(2),a(1),a(3),b(1),b(3),overlap}; %#ok<AGROW>
end
a = sg_score_leads(y,A);
b = sg_score_leads(y,B);
gap = abs(a.pred(:,2)-b.pred(:,2));
F = {'Lead','Observed','SP_PointFit','GP_PointFit','SP_MeanMedian','GP_MeanMedian', ...
    'SP_MeanLow95','SP_MeanHigh95','GP_MeanLow95','GP_MeanHigh95', ...
    'SP_PredictiveMedian','GP_PredictiveMedian','AbsPredictiveMedianGap', ...
    'SP_PI95Low','SP_PI95High','GP_PI95Low','GP_PI95High', ...
    'SP_AbsoluteError','GP_AbsoluteError','SP_Covered95','GP_Covered95','SP_WIS','GP_WIS'};
F = [F; num2cell([(1:h)' y A.forecast(:) B.forecast(:) a.mu(:,2) b.mu(:,2) ...
    a.mu(:,[1 3]) b.mu(:,[1 3]) a.pred(:,2) b.pred(:,2) gap ...
    a.pred(:,[1 3]) b.pred(:,[1 3]) a.ae b.ae a.covered b.covered a.wis b.wis])];
S = {'SP_MAE','GP_MAE','SP_RMSE','GP_RMSE','SP_Coverage95','GP_Coverage95', ...
    'SP_MeanWidth95','GP_MeanWidth95','SP_WIS','GP_WIS','MaxAbsPredictiveMedianGap'; ...
    mean(a.ae),mean(b.ae),norm(a.ae)/sqrt(h),norm(b.ae)/sqrt(h), ...
    mean(a.covered),mean(b.covered),mean(a.width),mean(b.width), ...
    mean(a.wis),mean(b.wis),max(gap)};
end

function s = sg_score_leads(y,X)
assert(size(X.means,1)==numel(y) && size(X.draws,1)==numel(y) && ...
    numel(X.forecast)==numel(y) && all(isfinite(X.forecast(:))) && ...
    size(X.bootParams,2)==4 && size(X.means,2)==size(X.bootParams,1), ...
    'Forecasts, bootstrap trajectories and held-out targets are misaligned.');
s.mu = sg_percentile_rows(X.means,[.025 .5 .975]);
% Both toolboxes truncate the 23 issued quantiles at zero after interpolation.
levels = [.01 .025 .05 .10 .15 .20 .25 .30 .35 .40 .45 .50 ...
    .55 .60 .65 .70 .75 .80 .85 .90 .95 .975 .99];
q = max(0,sg_percentile_rows(X.draws,levels));
s.pred = q(:,[2 12 22]);
s.ae = abs(y-s.pred(:,2));
s.covered = double(y>=s.pred(:,1) & y<=s.pred(:,3));
s.width = s.pred(:,3)-s.pred(:,1);
% WIS is twice the mean quantile loss for these symmetric levels.
err = bsxfun(@minus,y,q);
s.wis = 2*mean(bsxfun(@minus,levels,double(err<0)).*err,2);
end

function q = sg_percentile_rows(x,p)
% MATLAB quantile with equally weighted samples at probabilities (i-.5)/n.
% Handle singleton samples explicitly through endpoint clamping.
assert(~isempty(x) && isreal(x) && all(isfinite(x(:))), ...
    'Expected nonempty, finite samples from accepted refits.');
x = sort(double(x),2);
n = size(x,2);
idx = min(n,max(1,n*p+.5));
j = floor(idx);
q = x(:,j)+bsxfun(@times,x(:,ceil(idx))-x(:,j),idx-j);
end
