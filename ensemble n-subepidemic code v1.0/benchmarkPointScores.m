function result = benchmarkPointScores(truthFile, forecastFiles, calibrationRows)
% Compare issued predictive medians for one series, frequency and forecast origin.
% truthFile contains data and numeric target keys. Supply a cell array of trajectory
% paths in model order and the number of leading calibration data rows in each.
% result.used indexes the truth CSV. Score vectors follow forecastFiles order.

if ~iscell(forecastFiles) || isempty(forecastFiles) || ~isvector(forecastFiles) || ...
        ~isnumeric(calibrationRows) || ~isvector(calibrationRows) || ...
        numel(calibrationRows) ~= numel(forecastFiles)
    error('Supply one calibration row count per forecast file.');
end
[truthNames, truthRows] = readNumericCSV(truthFile);
observed = getColumn(truthNames, truthRows, 'data');
predictions = nan(numel(observed), numel(forecastFiles));
for j = 1:numel(forecastFiles)
    [names, rows] = readNumericCSV(forecastFiles{j});
    n = calibrationRows(j);
    if ~isfinite(n) || n ~= fix(n) || n < 0 || n > size(rows, 1)
        error('Invalid calibration row count for %s.', forecastFiles{j});
    end
    rows = rows(n+1:end, :);
    issued = getColumn(names, rows, 'predictive_median');
    keys = targetKeys(names, truthNames);
    [~, it] = ismember(keys, truthNames);
    [~, jf] = ismember(keys, names);
    truthKeys = truthRows(:, it);
    forecastKeys = rows(:, jf);
    if any(~isfinite(truthKeys(:)))
        error('Verification targets must have finite keys.');
    end
    valid = all(isfinite(forecastKeys), 2);
    forecastKeys = forecastKeys(valid, :);
    issued = issued(valid);
    if size(unique(truthKeys, 'rows'), 1) ~= size(truthKeys, 1) || ...
            size(unique(forecastKeys, 'rows'), 1) ~= size(forecastKeys, 1)
        error('Duplicate target in verification or forecast CSV.');
    end
    [matched, idx] = ismember(truthKeys, forecastKeys, 'rows');
    predictions(matched, j) = issued(idx(matched));
end
used = isfinite(observed) & all(isfinite(predictions), 2);
if ~any(used)
    error('No shared held-out targets with finite observations and forecasts.');
end
errors = bsxfun(@minus, predictions(used, :), observed(used));
result.files = forecastFiles;
result.observed = observed;
result.predictive_median = predictions;
result.used = used;
result.n_targets = sum(used);
result.benchmark_mae = mean(abs(errors), 1);
result.benchmark_mse = mean(errors.^2, 1);
end

function keys = targetKeys(names, truthNames)
candidates = {{'target_id'}, {'year','month','day'}, {'time'}, {'year'}};
for k = 1:numel(candidates)
    keys = candidates{k};
    if isequal(keys, {'year'}) && any(ismember({'month','day'}, names))
        continue
    end
    if all(ismember(keys, names)) && all(ismember(keys, truthNames))
        return
    end
end
error('No shared target key. Supply time, year/month/day, annual year, or target_id.');
end

function column = getColumn(names, rows, name)
idx = find(strcmp(names, name), 1);
if isempty(idx)
    error('Missing column %s.', name);
end
column = rows(:, idx);
end

function [names, values] = readNumericCSV(path)
% Native trajectory exports are numeric CSVs, including blanks/NaN for missing data.
fid = fopen(path, 'rt');
if fid < 0, error('Cannot open %s.', path); end
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
header = fgetl(fid);
if ~ischar(header), error('Missing CSV header in %s.', path); end
% Accept a UTF-8 BOM in both Octave (bytes) and MATLAB (decoded character).
if strncmp(header, char([239,187,191]), 3), header = header(4:end); end
if ~isempty(header) && double(header(1)) == 65279, header = header(2:end); end
names = strtrim(strrep(strsplit(header, ',', 'CollapseDelimiters', false), '"', ''));
if numel(unique(names)) ~= numel(names), error('Expected unique column names in %s.', path); end
lines = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
lines = lines{1};
lines = lines(~cellfun(@(s) isempty(strtrim(s)), lines));
values = nan(numel(lines), numel(names));
for i = 1:numel(lines)
    fields = strtrim(strrep(strsplit(lines{i}, ',', 'CollapseDelimiters', false), '"', ''));
    if numel(fields) ~= numel(names), error('Inconsistent number of CSV fields in %s.', path); end
    nums = str2double(fields);
    invalid = isnan(nums) & ~cellfun(@isempty, fields) & ~strcmpi(fields, 'NaN');
    if any(invalid), error('Expected numeric CSV fields in %s.', path); end
    values(i, :) = nums;
end
end
