function testExamplePresets()
%TESTEXAMPLEPRESETS Preflight the shipped presets without optimization.
code=fileparts(mfilename('fullpath'));
original=pwd;
back=onCleanup(@() cd(original)); %#ok<NASGU>
cd(code);
beforePath=path;
beforeRng=rng;
files={'options.m','options_fit_settings.m','options_forecast.m'};
before=cellfun(@fileread,files,'UniformOutput',false);
% name, rows after trimming, scoring, steps, weighting, rank cap
cases={
    'quickstart',               75, 1,  4, -1, 4
    'covid',                    75, 1, 30,  1, 4
    'tutorial',                 75, 1,  4, -1, 4
    'SARSsingapore2003',        70, 0,  4, -1, 2
    'ebolaCongo1995',          129, 0,  4, -1, 2
    'ebolaUganda2022',          97, 0, 30, -1, 2
    'videoYoutube_Faded',       86, 0,  4, -1, 4
    'videoYoutube_Uptown_Funk',116, 0,  4, -1, 4
    'acutelunginjury',          46, 0,  4, -1, 2
    'mpx',                      28, 1,  4,  2, 2
    'covid_wastewater',         49, 1,  4,  3, 3
    'wastewater',               40, 0,  4, -1, 4
    'measles_SC',               21, 0,  4, -1, 2
    'copd',                     21, 0,  4, -1, 4
    'diabetes',                 32, 0,  4, -1, 4
    'yearly',                   28, 1,  4, -1, 2
    };
presets=dir('examples/options_*.m');
names={presets.name};
names=names(~strncmp(names,'options_forecast_',17));
assert(isequal(sort(names(:)),sort(strcat('options_',cases(2:end,1),'.m'))), ...
    'Each bundled fit preset needs a check.');
for j=1:size(cases,1)
    name=cases{j,1};
    R=runSubEpiExample(name,'check');
    checkPresetSettings(name,R,cases(j,2:end),code);
    assert(R.rows>R.k+2 && numel(R.dates)==R.horizon && all(diff(R.dates)>0));
    assert(R.settings.rngSeed==1 && R.settings.adaptiveMultiStart && ...
        R.settings.adaptiveThreshold && R.settings.plotThresholdSensitivity);
    if R.scored
        assert(all(isfinite(R.observed)) && numel(R.observed)==R.horizon);
        assert(isfinite(R.expectedBaselineMAE));
    else
        assert(isempty(R.observed) && isempty(R.verificationFile));
        assert(strcmp(R.origin,datestr(datenum(R.last),'mm-dd-yyyy')));
    end
    switch name
        case 'quickstart'
            assert(isequal(R.observed,[1589;1735;1773;1665]) && abs(R.expectedBaselineMAE-63.5)<1e-8);
            assert(R.options.method1==3 && R.options.dist1==3 && R.settings.countLikelihoodOnRawData);
        case 'covid'
            assert(R.options.method1==0 && R.options.dist1==2 && strcmp(R.settings.dispersionMethod,'pearson'));
        case 'tutorial'
            assert(R.options.method1==0 && R.options.dist1==0);
        case 'measles_SC'
            assert(R.options.onset_fixed==1 && R.k==7);
        case 'mpx'
            assert(R.k==8 && R.dates(1)==datenum(2022,11,22) && isequal(R.observed,10*ones(4,1)));
        case 'yearly'
            assert(isequal(R.dates,datenum((2050:2053)',7,20)) && isequal(R.observed,10*ones(4,1)));
        case 'covid_wastewater'
            assert(R.options.outbreakx==4 && R.dates(1)==datenum(2022,12,10));
            later=load(fullfile('input',R.verificationFile));
            assert(isequal(R.observed,later(50:53,4)));
    end
    assert(strcmp(code,pwd) && strcmp(beforePath,path) && isequal(beforeRng,rng));
end
F=make_readme_figures('check');
assert(isequal(F.observed,[1589;1735;1773;1665]) && F.dates(end)==datenum(2020,6,10));
assert(isequal(before,cellfun(@fileread,files,'UniformOutput',false)));
fprintf('PASS testExamplePresets (%d configurations)\n',size(cases,1));
end

function checkPresetSettings(name,R,expected,code)
% Compare each scalar before concatenation so one integer cannot cast the rest.
fields={'rows','scored','horizon','weightCode','topmodelsx'};
actual={R.rows,R.scored,R.horizon,R.weightCode,R.options.topmodelsx};
differences={};
for k=1:numel(fields)
    x=actual{k};
    if ~(isnumeric(x) || islogical(x))
        found=['type ' class(x)];
    elseif isscalar(x) && isreal(x) && double(x)==expected{k}
        continue
    else
        found=mat2str(x);
    end
    differences{end+1}=sprintf('%s = %s (expected %g)', ...
        fields{k},found,expected{k}); %#ok<AGROW>
end
if isempty(differences), return, end
if strcmp(name,'quickstart')
    hint=sprintf(['Check getperformance, forecastingperiod and weight_type1 in %s.\n' ...
        'Check topmodelsx, calibrationperiod1 and the selected series in %s.'], ...
        fullfile(code,'options_forecast.m'),fullfile(code,'options.m'));
else
    hint=sprintf('Check the %s preset and its forecast settings in %s.', ...
        name,fullfile(code,'examples'));
end
error('SubEpiPredict:PresetMismatch','Unexpected settings for %s. %s.\n%s\nTraining data: %s', ...
    name,strjoin(differences,', '),hint,fullfile(code,'input',R.trainingFile));
end
