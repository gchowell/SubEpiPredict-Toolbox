function result = check_single_growth(growthRoot,subRoot)
% CHECK_SINGLE_GROWTH  Compare seven growth models and five objectives.
%   results = check_single_growth();  % choose GrowthPredict in a dialog
%   results = check_single_growth('../GrowthPredict-Toolbox');
%   results = check_single_growth(growthRoot,subRoot);
% Pass the full toolbox folders or their MATLAB code folders. Explicit
% relative paths are relative to the current folder. Without subRoot,
% the checker looks beside itself, then in the current folder.
% Run without arguments from MATLAB Desktop, or pass paths in batch mode.
here = pwd;
scriptDir = fileparts(mfilename('fullpath'));
sname = 'ensemble n-subepidemic code v1.0';
gname = 'forecasting_growthmodels code';
sfiles = {'subepidemicSearchSpace.m','simulateSubepidemic.m','subepidemicObjective.m',...
    'initializeSubepidemicState.m','getAICc.m','get_nparams.m'};
gfiles = {'growthIncidenceCurve.m','growthObjectiveValue.m','growthAICcCountAdjustment.m',...
    'modifiedLogisticGrowth.m','getAICc.m','get_nparams.m'};
if nargin<2 || isempty(subRoot)
    sdir = codeFolder(scriptDir,sname,sfiles);
    if isempty(sdir), sdir = codeFolder(here,sname,sfiles); end
    if isempty(sdir)
        fprintf('No complete SubEpiPredict installation at %s or %s.\n',scriptDir,here);
        sdir = chooseFolder('SubEpiPredict',sname,sfiles,here);
    end
else
    sdir = requireFolder(subRoot,'SubEpiPredict',sname,sfiles);
end
if nargin<1 || isempty(growthRoot)
    gdir = chooseFolder('GrowthPredict',gname,gfiles,fileparts(fileparts(sdir)));
else
    gdir = requireFolder(growthRoot,'GrowthPredict',gname,gfiles);
end
fprintf('SubEpiPredict  %s\nGrowthPredict  %s\n',sdir,gdir);
% Each toolbox has getAICc and get_nparams. The current folder wins over
% search-path entries. Restore the caller's folder even after an error.
restore = onCleanup(@() restoreFolder(here)); %#ok<NASGU>
T = (0:24)';
y = [10 4 7 8 10 12 17 20 31 35 40 46 52 54 55 49 46 41 40 35 30 26 22 15 10]';
methods = [0 1 3 4 5];
% GrowthPredict flags -1 through 5. The first row is GGM with p fixed at 1.
Z = [.12 1 1 20; .62 .74 1 20; .85 .76 1 600; .65 .81 1.65 600; ...
     .23 1 1 600; .19 1 1.7 600; .1 1 1 600];
I0 = y(1);

% Use one set of getAICc and get_nparams functions at a time.
cd(sdir);
clear getAICc get_nparams
verifyOrigin(sdir);
signature = subepidemicFitSignature();
if ~isfield(signature.settings,'legacyBounds')
    error('check_single_growth:OldVersion', ...
        'Apply the m8 replacements to the full SubEpiPredict toolbox. Selected code folder is %s',sdir);
end
% Isolate these checks from any per-study custom bounds in options_fit_settings.
base = subepidemicFitSettings();
for field={'rLB','rUB','pLB','pUB','aLB','aUB','KLB','KUB'}
    base.(field{1}) = [];
end
base.rRateBounds = [1e-3 10];
base.rBoundsByKernel = true; base.rUpperBoundFactor = 10;
base.legacyBounds = false;
check_growth_bounds(base);
S = zeros(numel(T),7); C = S;
A = zeros(7,5); counts = A; scores = A;
for j=1:7
    flag = max(0,j-2); v = Z(j,:);
    [~,C(:,j),S(:,j)] = simulateSubepidemic(T,I0,1,0,0,flag,v(1),v(2),v(3),v(4));
    [~,~,sync] = simulateSubepidemic(T,I0,1,1,999,flag,v(1),v(2),v(3),v(4));
    assert(max(abs(sync-S(:,j)))<1e-8 && all(S(:,j)>0));
    settings = base;
    if j==1, settings.pLB=1; settings.pUB=1; end
    for h=1:5
        m = methods(h);
        [lb,ub] = subepidemicSearchSpace(1,y,flag,m,settings);
        c = struct('timevect',T,'ydata',y,'I0',I0,'npatches',1,'onset_fixed',0,...
            'onset_thr',0,'flag1',flag,'method1',m,'odeOptions',subepidemicOdeOptions());
        [obj,detail] = subepidemicObjective([v .34 1.37],c);
        assert(detail.success,detail.message);
        assert(max(abs(S(:,j)-detail.curve))<1e-8);
        [adjust,info] = subepidemicAICcAdjustment(m,y,I0);
        scores(j,h) = obj-info.firstPointTerm;
        [A(j,h),~,~,counts(j,h),ne] = getAICc(m,m,1,flag,1,obj,numel(y),0,adjust,ub>lb);
        assert(ne==numel(y)-1);
    end
end
% Two short least-squares regressions. Use log coordinates and the same
% intervals in both tools. Cap r at 1 here to avoid exponential overflow.
expT = (0:19)'; expY = round([1000; diff(1000*exp(.12*expT))]);
lmT = (0:11)'; lmY = [1 1 1 2 2 1 1 0 0 0 0 0]';
[lo,hi] = subepidemicSearchSpace(1,expY,0,0,base);
rBox = log([lo(1),min(hi(1),1)]);
[lo,hi] = subepidemicSearchSpace(1,lmY,3,0,base);
kBox = log([lo(4),hi(4)]);
opt = optimset('TolX',1e-7,'Display','off');
c.method1 = 0; c.flag1 = 0; c.timevect = expT; c.ydata = expY; c.I0 = expY(1);
spR = fitOne(@(r) subepidemicObjective([r 1 1 20 0 0],c),rBox,opt);
c.flag1 = 3; c.timevect = lmT; c.ydata = lmY; c.I0 = lmY(1);
spK = fitOne(@(K) subepidemicObjective([.77912 1 1 K 0 0],c),kBox,opt);
cd(gdir);
clear getAICc get_nparams
verifyOrigin(gdir);

% Only Octave builds lacking IDA need an explicit solver for these nonstiff examples.
explicit = false;
if exist('OCTAVE_VERSION','builtin')
    f = feval('__octave_config_info__','build_features');
    explicit = (isfield(f,'SUNDIALS_IDA') && ~f.SUNDIALS_IDA) || ...
               (isfield(f,'SUNDIALS_NVECSERIAL') && ~f.SUNDIALS_NVECSERIAL);
end
if explicit
    fprintf('No IDA. Integrating the GrowthPredict derivative using ode45 in this test.\n');
end
result = zeros(7,5);
for j=1:7
    flag = j-2; v = Z(j,:);
    if flag<=0, v(4)=0; end
    if flag==5, v=[v(1)*log(v(4)/I0) 1 v(1) 1]; end
    [g,cum] = growthCurve(v,I0,T,flag,explicit);
    if flag==5
        truth = I0*exp(log(600/I0)*(1-exp(-0.1*T)));
        assert(max(abs(cum-truth)./truth)<1e-4);
        assert(max(abs(C(:,j)-truth)./truth)<1e-4);
    end
    same = zeros(1,5); independent = same;
    for h=1:5
        m = methods(h);
        adjust = growthAICcCountAdjustment(m,y,1);
        obj = growthObjectiveValue(S(:,j),y,m,.34,1.37,true);
        assert(abs(scores(j,h)-obj)<1e-7,'Conditional objective mismatch.');
        [same(h),~,~,k,ne] = getAICc(m,m,flag,1,obj,numel(y),adjust);
        assert(ne==numel(y)-1 && counts(j,h)==k);
        obj = growthObjectiveValue(g,y,m,.34,1.37,true);
        independent(h) = getAICc(m,m,flag,1,obj,numel(y),adjust);
    end
    result(j,:) = [flag,max(abs(C(:,j)-cum)),max(abs(S(:,j)-g)), ...
                    max(abs(A(j,:)-same)),max(abs(A(j,:)-independent))];
    assert(result(j,4)<1e-7,'AICc mismatch on a shared mean curve.');
    assert(result(j,2)<.001*max(cum) && result(j,3)<.001*max(g),'Large curve difference.');
    assert(result(j,5)<.25,'Large AICc difference after independent integration.');
end
gpR = fitOne(@(r) growthObjectiveValue(growthCurve([r 1 1 0],expY(1),expT,-1,explicit), ...
    expY,0,1,1,true),rBox,opt);
gpK = fitOne(@(K) growthObjectiveValue(growthCurve([.77912 1 1 K],lmY(1),lmT,3,explicit), ...
    lmY,0,1,1,true),kBox,opt);
assert(max(abs([spR gpR]-.12))<1e-4 && abs(spR-gpR)<1e-5,'Exponential rate test failed.');
assert(max(abs([spK gpK]-9.7064))<.01 && abs(spK-gpK)<.002,'Logistic K test failed.');
fprintf('PASS fminbnd (SP, GP): r = %.7g, %.7g with p=1. K = %.7g, %.7g with r=0.77912.\n',spR,gpR,spK,gpK);
fprintf('GP_flag  max_abs_C  max_abs_incidence  max_dAICc_same_curve  max_dAICc_independent\n');
fprintf('%d  %.10g  %.10g  %.10g  %.10g\n',result.');
fprintf('PASS 7 mapped models x 5 objective methods at fixed parameters.\n');
end

function [g,cum] = growthCurve(v,I0,T,flag,explicit)
if explicit
    rhs = @(t,x) modifiedLogisticGrowth(t,x,v(1),v(2),v(3),v(4),flag);
    [~,cum] = ode45(rhs,T-T(1),I0,growthODEOptions());
    g = abs([cum(1);diff(cum)]);
else
    [g,cum] = growthIncidenceCurve([v I0],T,flag);
end
end

function estimate = fitOne(fun,box,opt)
[x,sse,exitflag] = fminbnd(@(u) fun(exp(u)),box(1),box(2),opt);
assert(exitflag>0 && isfinite(sse) && sse<3,'One-parameter fit failed.');
estimate = exp(x);
end

function verifyOrigin(directory)
for name={'getAICc','get_nparams'}
    [~,attr] = fileattrib(fullfile(directory,[name{1} '.m']));
    assert(strcmpi(which(name{1}),attr.Name),'A namesake shadows the selected toolbox. Run from a clean folder.');
end
end

function check_growth_bounds(base)
% Keep user configuration untouched while testing defaults and overrides.
high = [1000 127 144 162]'; small = [1 1 1 2 2 1 1 0 0 0 0 0]';
legacy = base; legacy.legacyBounds = true;
for flag=0:5
    [lb,ub,~,z0] = subepidemicSearchSpace(1,zeros(4,1),flag,0,base);
    assert(all(isfinite(z0)) && all(lb<=z0 & z0<=ub));
end
for flag=0:2
    lb = subepidemicSearchSpace(1,high,flag,0,base);
    old = subepidemicSearchSpace(1,high,flag,0,legacy);
    assert(lb(1)==1e-4 && abs(old(1)-2.8175)<1e-12);
end
for flag=1:5
    [lb,ub] = subepidemicSearchSpace(1,small,flag,0,base);
    [old,oldUB] = subepidemicSearchSpace(1,small,flag,0,legacy);
    assert(abs(lb(4)-1.000001)<1e-12 && ub(4)==9000 && old(4)==20 && oldUB(4)==1e10);
    for mode=0:1
        ic = [60;1;1];
        if mode, ic = [20;20;20]; end
        lb = subepidemicSearchSpace(3,[60;10;5],flag,0,base,mode);
        assert(max(abs(reshape(lb(10:12),[],1)-ic*1.000001))<1e-12);
    end
end
custom = base; custom.KLB = 0; custom.KUB = 80; custom.rLB = .03;
[lb,ub] = subepidemicSearchSpace(1,high/20,1,0,custom);
assert(lb(1)==.03 && lb(4)>50 && ub(4)==80);
custom.KUB = 50;
expect_error(@() subepidemicSearchSpace(1,high/20,1,0,custom),'SubEpiPredict:KBounds');
invalid = 'SubEpiPredict:InvalidTrajectory';
for K=[20 50]
    args = {(0:10)',50,1,0,0,3,.2,1,1,K};
    expect_error(@() simulateSubepidemic(args{:}),invalid);
    [ok,~,~,~,msg] = subepidemicSimulateRefit(args{:});
    assert(~ok && ~isempty(msg));
end
% A rebound from a tiny solver dip must add no cases. Growth in a second
% patch must not hide a material decline in the first patch.
[inc,~,x] = subepidemicIncidence([10;1000;1000-1e-7;1000],1);
assert(isequal(inc,[10;990;0;0]) && isequal(cumsum(inc),x));
expect_error(@() subepidemicIncidence([10 1e8;9 2e8],1),invalid);
expect_error(@() AddPoissonError([10;30;25;40],3,1),invalid);
% The generalized Richards model is exactly flat when a=0.
y = [10;zeros(11,1)]; z = [.2 .7 0 200 .3 1.4];
c = struct('timevect',(0:11)','ydata',y,'I0',10,'npatches',1,'onset_fixed',0,...
    'onset_thr',0,'flag1',2,'method1',0,'odeOptions',subepidemicOdeOptions());
for m=[0 1 3 4 5 6]
    c.method1 = m; c.ydata = y;
    [value,detail] = subepidemicObjective(z,c);
    assert(detail.success && isequal(detail.curve(:),y));
    assert(abs(value+subepidemicAICcAdjustment(m,y,10))<1e-10);
    c.ydata(2) = 1;
    [value,detail] = subepidemicObjective(z,c);
    if m==0 || m==6
        assert(detail.success && value==1);
    else
        assert(~detail.success && value==1e10);
    end
end
for m=3:5
    assert(subepidemicNegativeBinomialNLL(0,0,.3,1.4,m)==0);
    assert(isinf(subepidemicNegativeBinomialNLL(1,0,.3,1.4,m)));
end
% Extend a flat refit by four leads and pass it through bootstrap noise.
[ok,x,inc,~,msg] = subepidemicSimulateRefit((0:15)',10,1,0,0,2,.2,.7,0,200);
assert(ok && all(x==10) && all(inc(2:end)==0),msg);
for dist=1:5
    draws = AddPoissonError(cumsum(inc),4,dist,2,1.4);
    assert(isequal(draws,repmat(inc,1,4)));
end
c.timevect = (0:19)'; c.I0 = 50; c.flag1 = 3;
c.ydata = round([50;diff(2000./(1+39*exp(-2*c.timevect)))]);
for m=[1 3 4 5]
    c.method1 = m;
    [value,detail] = subepidemicObjective([2 1 1 2000 .3 1.4],c);
    assert(detail.success && isfinite(value) && all(detail.curve>=0),detail.message);
end
fprintf('PASS rate and capacity bounds, invalid refits, plateau incidence and zero means.\n');
end

function expect_error(f,identifier)
try
    f();
catch err
    assert(strcmp(err.identifier,identifier),err.message);
    return
end
error('Expected error %s',identifier);
end

function directory = codeFolder(root,child,required)
% Accept the repository or its code directory. A patch-only folder lacks
% the shared helpers and must never silently borrow them from the path.
directory = '';
if isstring(root) && isscalar(root), root = char(root); end
if ~ischar(root) || ~isfolder(root), return, end
for candidate={fullfile(root,child),root}
    folder = candidate{1};
    if isfolder(folder) && all(cellfun(@(f) isfile(fullfile(folder,f)),required))
        [ok,attr] = fileattrib(folder);
        if ok, directory = attr.Name; return, end
    end
end
end

function directory = requireFolder(root,label,child,required)
directory = codeFolder(root,child,required);
if isempty(directory)
    error(['check_single_growth:Missing' label], ...
        ['Could not find the full %s MATLAB code at "%s" or "%s". Current folder is "%s". ' ...
         'Select the extracted toolbox or its code folder containing %s.'], ...
        label,char(root),fullfile(char(root),child),pwd,strjoin(required,', '));
end
end

function directory = chooseFolder(label,child,required,start)
if exist('OCTAVE_VERSION','builtin')
    interactive = isguirunning();
else
    interactive = usejava('desktop');
end
if ~interactive
    error(['check_single_growth:Missing' label], ...
        ['Please supply the %s folder containing "%s". ' ...
         'Use check_single_growth(growthRoot,subRoot) with full folder paths.'],label,child);
end
root = uigetdir(start,['Select the full ' label ' toolbox or its MATLAB code folder']);
if isequal(root,0)
    error('check_single_growth:Cancelled','%s folder selection cancelled. No tests ran.',label);
end
directory = requireFolder(root,label,child,required);
end

function restoreFolder(here)
cd(here);
clear getAICc get_nparams
end
