function passed = runSubEpiRegression()
%RUNSUBEPIREGRESSION Run all MATLAB regressions or the portable Octave set.
% Use a fresh session with the bundled quick-start options. A failure stops
% the run before any subsequent command (e.g. make_readme_figures) executes.
assert(isempty(findall(0,'Type','figure')), 'Use a fresh session without open figures.');
start=pwd;
oldPath=path;
state=rng;
visibility=get(0,'DefaultFigureVisible');
restoreState=onCleanup(@() restore(start,oldPath,state,visibility)); %#ok<NASGU>
cd(fileparts(mfilename('fullpath')));
addpath(pwd);
set(0,'DefaultFigureVisible','off');
if exist('OCTAVE_VERSION','builtin')
    tests={'testSubepidemicReproducibility','testRollingLeadScores', ...
        'testAdaptiveThreshold','testThresholdSensitivity','testEnsembleWeightRules', ...
        'testAnnualOrigins','testFitReaders','testParameterConstraints','testRunExports', ...
        'testSARSForecastDates','testExampleSnapshots','testExamplePresets', ...
        'testBenchmarkPointScores','testDoublingTimeCrossings','testBootstrapSmoothing'};
    if exist('nbinrnd','file') && exist('poissrnd','file')
        tests{end+1}='testConditionalRanking';
    end
    fprintf('GNU Octave portable subset. Native MATLAB checks require MATLAB.\n');
else
    listing=dir('test*.m');
    tests=cellfun(@(s) s(1:end-2),{listing.name},'UniformOutput',false);
    assert(~isempty(tests),'No regression tests found.');
end
for j=1:numel(tests)
    fprintf('[%d/%d] %s\n',j,numel(tests),tests{j});
    if strcmp(tests{j},'testAdaptiveThreshold')
        testAdaptiveThreshold(false,true);
    else
        feval(tests{j});
    end
    close all
end
passed=tests;
fprintf('Passed %d regression functions.\n',numel(tests));
end

function restore(start,oldPath,state,visibility)
cd(start);
path(oldPath);
rng(state);
set(0,'DefaultFigureVisible',visibility);
end
