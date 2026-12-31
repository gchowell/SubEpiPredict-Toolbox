function [LB,UB,isLog,z0] = subepidemicSearchSpace(npatches,data,flag1,method1,settings,onset_fixed)
%SUBEPIDEMICSEARCHSPACE Bounds, coordinate scales and seed of one candidate.
%   [LB,UB,isLog,z0] = subepidemicSearchSpace(npatches,data,flag1,method1,settings,onset_fixed)
%
%   Layout of every vector: [r(1:n), p(1:n), a(1:n), K(1:n), alpha, d],
%   4*n+2 entries, as in unpackSubepidemicParameters.
%
%   ONSET_FIXED is optional (0 for asynchronous by default, 1 for
%   synchronous). It determines each patch's initial state and K floor.
%
%   LB, UB  For flags 0-2, r starts at 1e-4 per observation step. The
%           peak used to scale the upper bound is at least one. With rBoundsByKernel
%           (default true), logistic and Gompertz use rRateBounds and
%           Richards uses its lower end only. For flags 1-5 each K exceeds
%           its patch's initial state by at least 1e-6*max(1,IC). K's
%           default upper bound is min(1e3*max(1,sum(abs(data))),1e9).
%           legacyBounds restores the previous nominal r and K limits.
%           Explicit bounds override defaults. All K limits are intersected
%           with the feasible domain, including those in legacy mode.
%           Equal limits fix a parameter. Reversed limits are an error.
%           Gompertz kernel (flag1 = 5): a is fixed at 1. getbounds.m let
%           it vary from 0 to 10, but the Gompertz equation does not contain
%           a, so the search had a dimension with no effect on the fit, and
%           the histogram and interval of a were noise. AICc already counted
%           two parameters per Gompertz sub-epidemic (get_nparams.m).
%   isLog   true for the coordinates searched on a log scale: r, K and
%           alpha, when the setting is on, the lower bound is positive and
%           the parameter is free.
%   z0      the legacy seed (r = 0.1, p = 0.9 or 1, a = 1, K = sum of the
%           data, alpha = 1, d = 1), projected into the bounds.
%
%   DATA is the calibration incidence as a column (the unsmoothed series the
%   drivers pass to getbounds). FLAG1 is the growth-kernel code 0 to 5 and
%   METHOD1 the estimation method 0 to 6. No global variables are used.
%   Method 6 (sum of absolute deviations) gets fixed alpha and d, like
%   methods 0 to 2; the legacy switch had no case for it.
%
%   See also subepidemicFitSettings, initializeSubepidemicState, fitSubepidemicModel

if nargin<6 || isempty(onset_fixed)
    onset_fixed = 0;
end
if nargin<5 || isempty(settings)
    settings = subepidemicFitSettings();
end
if ~(isnumeric(npatches) && isreal(npatches) && isscalar(npatches) && ...
        isfinite(npatches) && npatches>=1 && npatches==fix(npatches))
    error('SubEpiPredict:InvalidPatchCount','npatches must be a positive integer.');
end
npatches = full(double(npatches));
if ~(isnumeric(data) && isreal(data) && isvector(data) && numel(data)>=2 && all(isfinite(data(:))))
    error('SubEpiPredict:InvalidData', ...
        'data must be a finite real vector with at least two observations.');
end
data = double(data(:));
if ~(isnumeric(flag1) && isscalar(flag1) && any(flag1==0:5))
    error('SubEpiPredict:InvalidModelFlag','flag1 must be an integer from 0 to 5.');
end
if ~(isnumeric(method1) && isscalar(method1) && any(method1==0:6))
    error('SubEpiPredict:InvalidMethod','method1 must be an integer from 0 to 6.');
end

% ---- growth parameters -----------------------------------------------------
legacy = isfield(settings,'legacyBounds') && settings.legacyBounds;
% A large first count must not rule out slow growth near p = 1.
if flag1<=2 && ~legacy
    rlb = 1e-4;
else
    rlb = mean(abs(data(1:2)))/200;
end
rub = max(abs(data(1:2)))*50;
% The legacy upper bound of r depends on the first two observations only: 50
% for a series that starts with 1, 0. Late-onset candidates and bootstrap
% refits reached it, which cut the bootstrap interval of r off at the bound.
% A sub-epidemic that starts at a cumulative count of 1 or more has an
% incidence of about r or more at its start, so r far above the largest
% count cannot fit count data; a multiple of the largest count is therefore a
% bound that scales with the data and does not constrain a sensible fit.
if isfield(settings,'rUpperBoundFactor') && ~isempty(settings.rUpperBoundFactor)
    % A zero or tiny series must not give a default upper bound below rLB.
    peak = max(abs(data));
    if ~legacy, peak = max(1,peak); end
    rub = max(rub,settings.rUpperBoundFactor*peak);
end
% Kernels with p fixed at 1 (logistic, Richards, Gompertz): r is a rate per
% time step, while the bounds above are counts (r has units cases^(1-p)/time
% only when p is free). For a window that starts with large counts the
% count-based lower bound excludes every plausible rate (r >= 10 per step for
% first counts near 2000), and the fit escapes to a curve that saturates
% below the counts already observed. With settings.rBoundsByKernel these
% kernels get settings.rRateBounds instead: both ends for the logistic and
% Gompertz kernels, the lower end only for Richards, whose r trades off
% against a as a -> 0 and can exceed any per-step rate.
if isfield(settings,'rBoundsByKernel') && settings.rBoundsByKernel && any(flag1==[3 4 5])
    rlb = settings.rRateBounds(1);
    if flag1~=4
        rub = settings.rRateBounds(2);
    end
end
% GGM has no K. Keep its unused placeholder fixed unless overridden.
IC = initializeSubepidemicState(data(1),npatches,onset_fixed).';
if flag1==0
    Kmin = 20;
    Kmax = 20;
else
    feasibleK = IC + 1e-6*max(1,IC);
    if legacy
        Kmin = 20;
        Kmax = 1e10;
    else
        Kmin = feasibleK;
        Kmax = min(1e3*max(1,sum(abs(data))),1e9);
    end
end
switch flag1
    case 0 % GGM
        pb = [0 1]; ab = [1 1];
    case 1 % GLM
        pb = [0 1]; ab = [1 1];
    case 2 % GRM
        pb = [0 1]; ab = [0 10];
    case 3 % Logistic
        pb = [1 1]; ab = [1 1];
    case 4 % Richards
        pb = [1 1]; ab = [0 10];
    case 5 % Gompertz: dC/dt = r*C*log(K/C) has no a (see modifiedLogisticGrowthPatch.m)
        pb = [1 1]; ab = [1 1];
end
rLB = localBound(settings,'rLB',rlb,npatches);
rUB = localBound(settings,'rUB',rub,npatches);
pLB = localBound(settings,'pLB',pb(1),npatches);
pUB = localBound(settings,'pUB',pb(2),npatches);
aLB = localBound(settings,'aLB',ab(1),npatches);
aUB = localBound(settings,'aUB',ab(2),npatches);
KLB = localBound(settings,'KLB',Kmin,npatches);
KUB = localBound(settings,'KUB',Kmax,npatches);
if flag1~=0
    KLB = max(KLB,feasibleK);
    badK = find(KUB<feasibleK,1);
    if ~isempty(badK)
        error('SubEpiPredict:KBounds', ...
            'KUB for patch %d must be at least %.16g (initial state plus gap).', ...
            badK,feasibleK(badK));
    end
end

% ---- legacy bounds of the error-structure parameters (alpha, d) -------------
switch method1
    case {0,1,2,6}
        LBe = [0 0];      UBe = [0 0];
    case {3,4}
        LBe = [10^-8 0];  UBe = [10^5 0];
    case 5
        LBe = [10^-8 0.2]; UBe = [10^5 10^2];
end

LB = [rLB pLB aLB KLB LBe];
UB = [rUB pUB aUB KUB UBe];
if any(LB>UB)
    error('SubEpiPredict:ReversedBounds', ...
        'A lower bound exceeds its upper bound. Check the bound settings (rLB ... KUB).');
end

% ---- coordinate scales ------------------------------------------------------
isLog = false(1,4*npatches+2);
isLog(1:npatches) = settings.logScaleR;
isLog(3*npatches+1:4*npatches) = settings.logScaleK;
isLog(4*npatches+1) = settings.logScaleAlpha;
isLog = isLog & LB>0 & UB>LB;

% ---- legacy seed ------------------------------------------------------------
I0 = data(1);
total = sum(data);
rs = zeros(1,npatches)+0.1;
ps = zeros(1,npatches)+0.9;
as = ones(1,npatches);
Ks = zeros(1,npatches)+total;
if flag1==3 || flag1==4 || flag1==5 % logistic, Richards and Gompertz have p = 1
    ps(:) = 1;
end
if flag1==5
    rs(:) = 1-I0/total;
    as(:) = rs(1)/log(total/I0);
end
z0 = [rs ps as Ks 1 1];
z0 = min(max(z0,LB),UB);
z0(~isfinite(z0)) = LB(~isfinite(z0));
end

% -----------------------------------------------------------------------------
function b = localBound(settings,name,defaultValue,npatches)
% One bound per sub-epidemic: the default value, or the setting when given.
b = zeros(1,npatches)+defaultValue;
if isfield(settings,name) && ~isempty(settings.(name))
    v = double(settings.(name)(:).');
    if isscalar(v)
        b(:) = v;
    elseif numel(v)>=npatches
        b = v(1:npatches);
    else
        error('SubEpiPredict:FitSettings', ...
            'Setting %s has %d entries; %d sub-epidemics need a scalar or at least %d values.', ...
            name,numel(v),npatches,npatches);
    end
end
end
