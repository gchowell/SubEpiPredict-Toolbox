function U = options_fit_settings()
%OPTIONS_FIT_SETTINGS Active settings for the bundled MATLAB examples.
% Inspect subepidemicFitSettings() for the resolved settings. Settings
% omitted here inherit the library defaults. Refit after search changes.
% For the original grid set BOTH adaptive flags below to false.

U = struct();
U.rngSeed = 1;                      % Independent streams for fits, refits and forecasts
U.countLikelihoodOnRawData = true;  % Raw Poisson and negative binomial counts
U.dispersionMethod = 'pearson';     % LS with dist1 = 2 only
U.continuationStart = true;         % Reuse the previous threshold's fitted vector
U.adaptiveMultiStart = true;        % Enhance promising fits and verify the winner
U.enhancedStarts = 60;
U.adaptiveThreshold = true;         % Refine minima for delayed onsets
U.refineMaxRounds = 10;
U.refineMaxMinima = 3;
U.refineAICcTol = 0.01;
U.refineOnsetTol = 0.1;             % In observation steps
U.plotThresholdSensitivity = true;  % PNG only when a local profile exists
U.bootstrapStarts = 1;              % In addition to the fit and perturbed fit
U.baselineWindow = [];              % Seven daily observations or one weekly/yearly observation
U.maxSkippedRefitFraction = 0.05;
U.evidenceRatioLimit = 100;
U.notIdentifiedRatio = 0.5;
U.PIIscale = [];                    % Automatic scale for each applicable parameter

% In the ABC-ensem MAT file, multiStartDiagnostics records enhanced fits
% and independent verification. Its final stable flag is 1 for agreement.
% refinementProfile and refinementSummary describe the intermediate search.
% Only a strict improvement replaces a coarse rank candidate. New probes
% never increase the number of ensemble candidates.

% ---- bounds (empty or absent = default bound, see subepidemicSearchSpace.m) --
% Flags 0-2 use a lower bound of 1e-4 for r. To request the nominal m7
% bounds for r and K, uncomment the next option. Each K must still exceed
% the initial state of its component, and zero means remain exact.
% U.legacyBounds = true;
% To set a different lower bound for r, use
% U.rLB = 1e-3;
%
% The upper bound of r is the larger of the legacy bound, 50*max(first two
% observations), and 10 times max(1, largest count). To set a fixed upper bound, use
% U.rUB = 500;
% The legacy bound alone, as before (50 for a series that starts with 1, 0):
% U.rUpperBoundFactor = 0;
%
% Logistic, Richards and Gompertz (p = 1): r is a rate per time step and its
% bounds come from rRateBounds, default [1e-3 10] (Richards: lower end only).
% Another rate interval, or the count-based bounds of the other kernels:
% U.rRateBounds = [1e-4 20];
% U.rBoundsByKernel = false;
%
% Default K upper bound is min(1e9, 1000*max(1,sum(abs(data)))).
% To override it for every component, use
% U.KUB = 5e6;
%
% Fix p of every sub-epidemic at 1 (lower bound = upper bound):
% U.pLB = 1;  U.pUB = 1;
%
% One value per sub-epidemic:
% U.KUB = [2e6 5e6];

% ---- speed ------------------------------------------------------------------
% Local solves on a parallel pool (Parallel Computing Toolbox):
U.useParallel = true;
%
% Looser fmincon tolerances (faster, slightly less precise optima):
% U.optimOptions = struct('StepTolerance',1e-8,'FunctionTolerance',1e-8);

% To use fresh random draws set U.rngSeed = [] above. The driver saves
% the stream state. For more bootstrap searches increase U.bootstrapStarts.
% The two warning thresholds flag weak model support and wide bootstrap
% intervals. They do not filter ranks. See subepidemicIdentifiability.m.
end
