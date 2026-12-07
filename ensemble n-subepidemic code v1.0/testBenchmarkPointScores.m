function testBenchmarkPointScores()
% Run directly from the toolbox code folder in MATLAB or GNU Octave.
codeDir = fileparts(mfilename('fullpath'));
d = fullfile(fileparts(codeDir), 'docs', 'point-benchmark');
files = {fullfile(d, 'time-forecast.csv'), fullfile(d, 'calendar-forecast.csv')};
s = benchmarkPointScores(fullfile(d, 'truth.csv'), files, [2 1]);
assert(isequal(s.files, files) && s.n_targets == 3);
assert(isequal(s.used, logical([1;0;1;0;0;1])));
assert(isequal(s.observed(s.used), [0;12;9]));
assert(isequal(s.predictive_median(s.used,:), [1 0;9 14;14 8]));
assert(isequal(s.benchmark_mae, [3 1]));
assert(max(abs(s.benchmark_mse - [35/3 5/3])) < 1e-12);

d = tempname();
mkdir(d);
clean = onCleanup(@() rmdir(d,'s')); %#ok<NASGU>
truth = fullfile(d,'truth.csv');
forecast = fullfile(d,'forecast.csv');
for key = {'year', 'target_id', 'time'}
    writeCSV(truth, {[key{1} ',data'], '2020,1', '2021,4'});
    writeCSV(forecast, {[key{1} ',data,predictive_median,point_forecast'], ...
                        '2020,100,100,100', '2021,200,2,99'});
    s = benchmarkPointScores(truth, {forecast}, 1);
    assert(isequal(s.used, logical([0;1])));
    assert(s.benchmark_mae == 2 && s.benchmark_mse == 4);
end

writeCSV(truth, {'time,data', '1,2'});
writeCSV(forecast, {'time,point_forecast','1,2'});
mustFail(@() benchmarkPointScores(truth, {forecast}, 0), 'predictive_median');
writeCSV(forecast, {'time,predictive_median','1,2','1,3'});
mustFail(@() benchmarkPointScores(truth, {forecast}, 0), 'Duplicate');
writeCSV(forecast, {'time,predictive_median','2,2'});
mustFail(@() benchmarkPointScores(truth, {forecast}, 0), 'No shared held-out');
mustFail(@() benchmarkPointScores(truth, {forecast}, 2), 'calibration');
mustFail(@() benchmarkPointScores(truth, {forecast}, []), 'calibration');
writeCSV(truth, {'time,data', '1,2', '1,3'});
mustFail(@() benchmarkPointScores(truth, {forecast}, 0), 'Duplicate');
writeCSV(truth, {'year,month,day,data','2020,1,1,2'});
writeCSV(forecast, {'month,day,predictive_median','1,1,2'});
mustFail(@() benchmarkPointScores(truth, {forecast}, 0), 'No shared target key');
disp('testBenchmarkPointScores passed');
end

function writeCSV(path, lines)
fid = fopen(path, 'w');
clean = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s\n', lines{:});
end

function mustFail(fn, part)
try
    fn();
catch err
    assert(~isempty(strfind(err.message, part)), 'Unexpected error: %s', err.message);
    return
end
error('Expected an error containing %s.', part);
end
