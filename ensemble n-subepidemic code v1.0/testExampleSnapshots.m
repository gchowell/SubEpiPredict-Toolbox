function testExampleSnapshots()
% Every bundled configuration (options.m and examples/options_*.m) finds a
% header-free numeric data file in ./input whose number of rows is the one its
% date stamp (caddate1) and first date (datevecfirst1) imply. The forecast
% driver makes the same check (subepidemicForecastDates.m) and stops with
% SubEpiPredict:SnapshotDateMismatch otherwise. Runs in MATLAB and GNU Octave.
% The example files set the toolbox's global variables; the drivers set them
% again from options.m when they start.
codeDir = fileparts(mfilename('fullpath'));
exampleDir = fullfile(codeDir,'examples');
listing = dir(fullfile(exampleDir,'options_*.m'));
names = {listing.name};
names = names(cellfun(@isempty,strfind(names,'options_forecast_'))); % fit settings only
assert(numel(names) >= 15,'Expected the example option files in %s.',exampleDir);
addpath(exampleDir);
restorePath = onCleanup(@() rmpath(exampleDir)); %#ok<NASGU>

checked = 0;
for k = 0:numel(names)
    if k == 0
        label = 'options';
    else
        label = names{k}(1:end-2);
    end
    settings = str2func(label);
    source = which(label);
    if k > 0
        % The examples must come from ./examples, not from an older copy that
        % shadows them (the current folder comes before the path).
        assert(strcmp(fileparts(source),exampleDir), ...
            '%s is read from %s, not from ./examples. Remove or rename that copy.',label,source);
    end
    [cumulative1,outbreakx,caddate1,cadregion,caddisease,datatype,DT,datevecfirst1] = settings();
    switch DT
        case 1
            cadtemporal = 'daily';
        case 7
            cadtemporal = 'weekly';
        case 365
            cadtemporal = 'yearly';
        otherwise
            error('%s: DT must be 1, 7 or 365.',label);
    end
    % The file name is built as in Run_Fit_subepidemicFramework.m.
    if cumulative1 == 1
        name = strcat('cumulative-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-',caddate1,'.txt');
    else
        name = strcat(cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-',caddate1,'.txt');
    end
    file = fullfile(codeDir,'input',name);
    assert(exist(file,'file') == 2,'%s: the data file %s is not in ./input.',label,name);
    try
        data = load(file);
    catch problem
        error('%s: %s is not a header-free numeric matrix (%s).',label,name,problem.message);
    end
    assert(isnumeric(data) && ~isempty(data) && all(isfinite(data(:))), ...
        '%s: %s must hold finite numbers only.',label,name);
    assert(all(outbreakx >= 1 & outbreakx <= size(data,2)), ...
        '%s: outbreakx = %s, but %s has %d column(s).',label,mat2str(outbreakx),name,size(data,2));
    stamp = datevec(datenum(caddate1,'mm-dd-yyyy'));
    try
        subepidemicSnapshotRows(datevecfirst1,DT,stamp(1:3),size(data,1)); % error on a mismatch
    catch problem
        % Name the configuration and the file MATLAB used for it: an older copy
        % elsewhere on the path, or in the current folder, takes its place.
        error('SubEpiPredict:ExampleSnapshotMismatch','%s (settings read from %s), data file %s: %s', ...
            label,source,name,problem.message);
    end
    checked = checked + 1;
end
fprintf('Example data files and dates passed (%d configurations).\n',checked);
end
