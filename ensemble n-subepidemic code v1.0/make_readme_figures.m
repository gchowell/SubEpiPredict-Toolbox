function F = make_readme_figures(reuseFit)
%MAKE_README_FIGURES Check and illustrate the bundled US example.
%   F = make_readme_figures('check') checks data and dates without fitting.
%   F = make_readme_figures() refits once and compares four weight rules.
%   F = make_readme_figures(true) requires a matching, completed working fit.
% Use a fresh MATLAB session. The drivers close figures and reset globals.
% Inspect F.folder before updating docs/images. Leave the historic m7
% sensitivity example in place unless its text and source data also change.
if nargin < 1, reuseFit = false; end
checkOnly = isequal(reuseFit,'check') || isequal(reuseFit,"check");
assert(checkOnly || (isscalar(reuseFit) && (islogical(reuseFit) || isnumeric(reuseFit)) ...
    && any(reuseFit == [0 1])), 'Use no argument, true, false or ''check''.');
codeDir = fileparts(mfilename('fullpath'));
previousDir = pwd;
restoreDir = onCleanup(@() cd(previousDir)); %#ok<NASGU>
cd(codeDir)

global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
[cumulative, area, origin, region, disease, datatype, dt, first, last, starts, requested, B, flag] = options();
settings = subepidemicFitSettings();
[score,~,~,~] = options_forecast();
assert(strcmp(region,'USA') && strcmp(disease,'coronavirus') && strcmp(datatype,'deaths') ...
    && cumulative == 1 && dt == 1 && isequal(area,52) && strcmp(origin,'05-11-2020') ...
    && isequal(first,[2020 2 27]) && isequal(last,[2022 5 9]), 'Use the bundled US deaths options.');
assert(method1 == 3 && dist1 == 3 && flag == 1 && npatches_fixed == 2 && onset_fixed == 0 ...
    && smoothfactor1 == 7 && calibrationperiod1 == 90 && starts == 20 && ismember(requested,1:4) ...
    && B == 40 && isequal(settings.rngSeed,1) && settings.countLikelihoodOnRawData ...
    && settings.adaptiveMultiStart && settings.adaptiveThreshold && settings.enhancedStarts == 60, ...
    'Restore the bundled quick-start fit settings.');
assert(score == 1 && (isempty(settings.baselineWindow) || settings.baselineWindow == 7), ...
    'Use scored forecasts and the seven-day baseline.');
training = load(fullfile('input',['cumulative-daily-coronavirus-deaths-USA-' origin '.txt']));
[dates,lookup,available] = subepidemicForecastDates(first,dt,0,size(training,1),30,origin,last);
F.dates = dates(end-29:end);
assert(available && isequal(F.dates,(datenum(2020,5,12):datenum(2020,6,10))'), ...
    'Unexpected forecast dates in the US example.');
targets = getData(cumulative,'daily',disease,datatype,region,dt,first,last,lookup,area,30);
F.observed = targets(1:4);
F.expectedBaselineMAE = mean(abs(F.observed - mean(diff(training(end-7:end,area)))));
assert(isequal(F.observed,[1589;1735;1773;1665]) && abs(F.expectedBaselineMAE-63.5)<1e-8, ...
    'Check the US origin and verification files.');
fprintf('US example verified through June 10. Four-day baseline MAE %.1f.\n',F.expectedBaselineMAE);
if checkOnly, return, end

% Construct the file key before the fit driver clears its toolbox globals.
tag = sprintf('daily-coronavirus-deaths-USA-state-%d-%s',area,origin);
files = subepidemicFitRecord('files',tag,npatches_fixed,onset_fixed,smoothfactor1, ...
    flag,method1,dist1,calibrationperiod1);
if ~isfolder('output'), mkdir('output'); end
if ~reuseFit
    status = Run_Fit_subepidemicFramework(area,origin);
    assert(status.success,'US fit skipped. %s',status.reason);
end
record = subepidemicFitRecord('read',files,area,first,dt,cumulative);
F.fitRunId = record.fitRunId;
assert(reuseFit || strcmp(status.runId,F.fitRunId), 'The working fit changed after fitting.');
assert(subepidemicFitSignature(record.fitSignature) && record.M == B && ...
    record.numstartpoints == starts && record.topmodelsRequested == requested, ...
    'The saved settings or search budget changed. Run make_readme_figures() to refit.');
ranks = record.topmodelsx;
F.fitDir = fullfile(codeDir,'output','runs',F.fitRunId,'fit');
fitInfo = jsondecode(fileread(fullfile(F.fitDir,'manifest.json')));
assert(strcmp(fitInfo.fitRunId,F.fitRunId) && strcmp(fitInfo.kind,'fit'), 'Fit archive mismatch.');
screen = load(files.screen,'RMSES','PS','fitRunId','refinementProfile','multiStartDiagnostics');
assert(strcmp(screen.fitRunId,F.fitRunId),'The ranking changed while exporting.');
% Bootstrap ranks use distinct rows. Keep estimates paired with their rows.
[~,idx] = unique(full(screen.RMSES),'rows','stable');
RMSES = full(screen.RMSES(idx(1:ranks),:));
PS = full(screen.PS(idx(1:ranks),:));
fitRevision = record.fitSignature.fitRevision;
rngSeed = settings.rngSeed;

% Each export gets a fresh directory. The manifest is published last.
F.folder = fullfile(codeDir,subepidemicRunExport('start','figures',F.fitRunId));
F.comparison = fullfile(F.folder,'ensemble_scores_4day.csv');
F.reference = fullfile(F.folder,'quickstart_matlab_reference.mat');
[comparison,F.checkDir] = compareRules(area,origin,F.fitRunId,ranks,F);
writetable(comparison,F.comparison);

% The fit plotter reports synthetic calibration samples. The forecast
% plotter supplies the predictive calibration WIS used for ensemble weights.
runDir = fileparts(F.fitDir);
before = dir(runDir);
fit = full(double(plotFit_subepidemicFramework(area,origin)));
assert(size(fit,1)==ranks && all(abs(RMSES(:,3)-fit(:,6))<1e-7), ...
    'Fit diagnostics and screen disagree.');
savePanel(F.folder,301+ranks,'model_fit',[2200 max(480,ranks*225)]);
savePanel(F.folder,301,'parameters',[2200 820]);
plotRankings_subepidemicFramework(area,origin);
after = dir(runDir);
created = setdiff({after.name},{before.name});
F.diagnosticsDir = newReport(runDir,created,'diagnostics',F.fitRunId);
F.rankingsDir = newReport(runDir,created,'rankings',F.fitRunId);
[rows,cols] = subepidemicPanelGrid(ranks);
savePanel(F.folder,99,'rankings',[1750 540]);
savePanel(F.folder,100,'ranking_profiles',[1000*cols 440*rows]);

% Use the same equal-weight rule as the historical 30-day panels.
[~,~,~,~,~,issued] = plotForecast_subepidemicFramework(area,origin,30,-1,F.fitRunId);
F.forecastDir = fullfile(codeDir,issued);
checkTargets(F.forecastDir,F.fitRunId,-1,F.dates,targets);
savePanel(F.folder,10,'ranked_forecasts',[850*cols 360*rows]);
if ranks > 1, savePanel(F.folder,500,'ensembles',[2000 560]); end

% Render directly from this screen, including on reuse when the original
% fit did not request a PNG. Never copy a prior run's sidecar image.
[sensitivity,local] = plotThresholdSensitivity(screen.refinementProfile,[],[],'off');
if ~isempty(sensitivity)
    closePlot = onCleanup(@() delete(sensitivity));
    exportgraphics(sensitivity,fullfile(F.folder,'threshold-sensitivity.png'),'Resolution',200);
    clear closePlot
end
save(F.reference,'RMSES','PS','fitRevision','rngSeed','area','origin','B','starts','flag','-v7');
info = fullfile(F.folder,'README_figures_info.txt');
fid = fopen(info,'wt');
assert(fid >= 0,'Cannot write the figure settings.');
closeInfo = onCleanup(@() fclose(fid));
fprintf(fid,'Generated by make_readme_figures.m on %s\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
fprintf(fid,'MATLAB %s | fit revision %s | fit run %s | seed %d\n',version,fitRevision,F.fitRunId,rngSeed);
fprintf(fid,'US daily coronavirus deaths, column %d, origin %s, verification 05-09-2022\n',area,origin);
fprintf(fid,'method1 = dist1 = 3, flag1 = 1, npatches_fixed = 2, onset_fixed = 0\n');
fprintf(fid,'smoothfactor1 = 7, calibrationperiod1 = 90, actual rows = %d\n',fitInfo.actualRows);
fprintf(fid,'Starts %d, enhanced starts %d, B %d, ranks retained %d of %d\n', ...
    starts,settings.enhancedStarts,B,ranks,requested);
fprintf(fid,'AICc in rank order');
fprintf(fid,' %.6f',RMSES(:,3));
F.stable = screen.multiStartDiagnostics(end,end);
fprintf(fid,'\nIndependent verification stable = %g (0 requires review)\n',F.stable);
fprintf(fid,'The diagnostics archive uses synthetic samples. Forecast archives use predictive draws for calibration WIS.\n');
fprintf(fid,'Four-day baseline MAE %.1f. See ensemble_scores_4day.csv for the rule comparison.\n',F.expectedBaselineMAE);
fprintf(fid,'model_fit.png and parameters.png show fits, residuals and rank-one parameter distributions.\n');
fprintf(fid,'rankings.png and ranking_profiles.png show model support and components.\n');
fprintf(fid,'ranked_forecasts.png shows 30-day component and total trajectories.\n');
if ranks>1, fprintf(fid,'ensembles.png shows 30-day equal-weight ensembles.\n'); end
if isempty(local)
    fprintf(fid,'No local refinement profile was available.\n');
else
    parent = local(local(:,3)==0,:);
    chosen = local(local(:,9)==1,:);
    fprintf(fid,'threshold-sensitivity.png shows %d valid fits in one local search before verification.\n',size(local,1));
    fprintf(fid,'Threshold %.6g to %.6g, last onset %.6g to %.6g, AICc %.6g to %.6g.\n', ...
        parent(4),chosen(4),parent(6),chosen(6),parent(5),chosen(5));
end
fprintf(fid,'Resolved settings %s\n',jsonencode(settings));
clear closeInfo
[~,forecastName] = fileparts(F.forecastDir);
[~,checkName] = fileparts(F.checkDir);
[~,diagnosticName] = fileparts(F.diagnosticsDir);
[~,rankingsName] = fileparts(F.rankingsDir);
entries = dir(F.folder);
meta = struct('kind','figures','fitRunId',F.fitRunId,'fitRevision',fitRevision, ...
    'area',area,'origin',origin,'B',B,'starts',starts,'settings',settings, ...
    'stable',F.stable,'ranks',ranks,'diagnostics',diagnosticName,'rankings',rankingsName, ...
    'forecast4Equal',checkName,'forecast30Equal',forecastName,'files',{{entries(~[entries.isdir]).name}});
tmp = tempname(F.folder);
fid = fopen(tmp,'wt');
assert(fid >= 0,'Cannot open the figure manifest.');
fprintf(fid,'%s\n',jsonencode(meta));
assert(fclose(fid)==0,'Cannot close the figure manifest.');
movefile(tmp,fullfile(F.folder,'manifest.json'));
copyfile(F.reference,fullfile(codeDir,'output','quickstart_matlab_reference.mat'));
disp(array2table(fit(:,[1 6]),'VariableNames',{'Rank','AICc'}));
fprintf('Review the new figures and scores in %s\n',F.folder);
end

function folder = newReport(runDir,created,kind,id)
% These two plotters do not return paths. Only accept a unique new export.
names = created(startsWith(created,[kind '-']));
assert(isscalar(names),'Expected one fresh %s archive for this fit.',kind);
folder = fullfile(runDir,names{1});
info = jsondecode(fileread(fullfile(folder,'manifest.json')));
assert(strcmp(info.kind,kind) && strcmp(info.fitRunId,id),'Unexpected %s archive.',kind);
end

function [comparison,checkDir] = compareRules(area,origin,runId,ranks,F)
% All four rules reuse the same fit and seeded forecast draws. Only
% predictive calibration scores from the four-day run inform WIS weights.
data = cell(0,10);
canWeight = true;
for code = [-1 1 2 3]
    [~,rule] = ensembleWeightRule(code);
    if code >= 2 && ~canWeight
        for k=2:ranks
            data(end+1,:) = {code,rule,k,NaN,NaN,NaN,NaN,NaN,'','Skipped. A member lacks positive finite calibration WIS.'}; %#ok<AGROW>
        end
        continue
    end
    [~,~,base,scores,~,issued] = plotForecast_subepidemicFramework(area,origin,4,code,runId);
    assert(~isempty(base) && abs(base(1)-F.expectedBaselineMAE)<1e-8,'Check four-day baseline MAE.');
    checkTargets(issued,runId,code,F.dates(1:4),F.observed);
    if code == -1
        checkDir = fullfile(pwd,issued);
        ranked = scores(scores(:,1)<=ranks & scores(:,2)==4,:);
        if ranks == 1
            data(end+1,:) = {NaN,'',NaN,NaN,NaN,NaN,NaN,NaN,'','No ensemble. One rank retained.'}; %#ok<AGROW>
            break
        end
        files = dir(fullfile(issued,'performance-calibration-topRanked-*.csv'));
        assert(isscalar(files),'Missing predictive calibration report.');
        cal = readmatrix(fullfile(issued,files.name));
        assert(isequal(cal(:,1),(1:ranks)'),'Unexpected calibration ranks.');
        canWeight = all(isfinite(cal(:,5)) & cal(:,5)>0);
    else
        assert(isequaln(ranked,scores(scores(:,1)<=ranks & scores(:,2)==4,:)), ...
            'Baseline or ranked forecast scores changed between ensemble rules.');
    end
    [~,name] = fileparts(issued);
    for k=2:ranks
        row = scores(scores(:,1)==100+k & scores(:,2)==4,3:7);
        assert(isequal(size(row),[1 5]),'Missing four-day ensemble score.');
        data(end+1,:) = [{code,rule,k} num2cell(row) {name,'Scored'}]; %#ok<AGROW>
    end
end
comparison = cell2table(data,'VariableNames',{'WeightCode','Rule','Members','MAE','MSE', ...
    'Coverage95Pct','WIS','RelativeWIS','ForecastArchive','Status'});
end

function checkTargets(folder,id,code,dates,observed)
info = jsondecode(fileread(fullfile(folder,'manifest.json')));
assert(info.scored && strcmp(info.fitRunId,id) && info.horizon==numel(dates) ...
    && info.weight_type1==code, 'Unexpected forecast archive.');
files = dir(fullfile(folder,'ranked(1)-*.csv'));
assert(isscalar(files),'Expected one first-ranked forecast in this archive.');
trajectory = readmatrix(fullfile(folder,files.name));
ymd = datevec(dates);
assert(isequal(trajectory(end-numel(dates)+1:end,1:4),[ymd(:,1:3) observed]), ...
    'Check the exported forecast dates and counts.');
end

function savePanel(stage, number, name, widthHeight)
% Export one figure as if its window were widthHeight pixels, whatever the screen.
% The plotting functions leave every figure at MATLAB's default window size, which
% is too small for these multi-panel layouts. Where the screen cannot hold the
% intended window, the window is made smaller and its text, lines and markers are
% reduced by the same factor, so the layout is the intended one; the resolution is
% raised to give the same image size.
    fig = findall(groot, 'Type','figure', 'Number',number);
    assert(isscalar(fig), 'Expected figure %d (%s).', number, name);
    screen = get(groot, 'ScreenSize');
    scale = min([1, (screen(3) - 80) / widthHeight(1), (screen(4) - 160) / widthHeight(2)]);
    if scale < 0.25, scale = 1; end % A headless session can report a 1-by-1 screen.
    set(fig, 'WindowStyle','normal', 'Units','pixels');
    set(fig, 'Position', [40 80 round(scale * widthHeight)]);
    drawnow;
    if scale < 1
        scaleProperty(fig, 'FontSize', scale);
        scaleProperty(fig, 'LineWidth', scale);
        scaleProperty(fig, 'MarkerSize', scale);
        scaleTexFontSize(fig, scale);
    end
    drawnow; pause(0.5); drawnow;
    exportgraphics(fig, fullfile(stage,[name '.png']), 'Resolution', round(200 / scale));
end

function scaleProperty(fig, property, scale)
% Read every value before setting any: labels and legends follow their axes.
    handles = findall(fig, '-property', property);
    values = get(handles, {property});
    for k = 1:numel(handles)
        if isnumeric(values{k}) && isscalar(values{k}) && values{k} > 0
            set(handles(k), property, values{k} * scale);
        end
    end
end

function scaleTexFontSize(fig, scale)
% The forecast plots write their date labels with an explicit TeX size
% (\fontsize{14}...), which the FontSize property does not change.
    pattern = '\\fontsize\{([\d.]+)\}';
    labels = findall(fig, 'Type','text');
    for k = 1:numel(labels)
        str = get(labels(k), 'String');
        if ischar(str) && size(str,1) == 1
            token = regexp(str, pattern, 'tokens', 'once');
            if ~isempty(token)
                set(labels(k), 'String', regexprep(str, pattern, ...
                    sprintf('\\\\fontsize{%.1f}', str2double(token{1}) * scale)));
            end
        end
    end
    axesList = findall(fig, 'Type','axes');
    for k = 1:numel(axesList)
        ticks = get(axesList(k), 'XTickLabel');
        if iscellstr(ticks) && ~isempty(ticks)
            token = regexp(ticks{1}, pattern, 'tokens', 'once');
            if ~isempty(token)
                set(axesList(k), 'XTickLabel', regexprep(ticks, pattern, ...
                    sprintf('\\\\fontsize{%.1f}', str2double(token{1}) * scale)));
            end
        end
    end
end
