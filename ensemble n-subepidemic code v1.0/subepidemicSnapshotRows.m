function rows = subepidemicSnapshotRows(firstDate, DT, stamp, actualRows, originError)
% Number of observations through a snapshot date, from the untrimmed first row.
% Three arguments count rows by publication date. A row-count check requires
% an exact origin by default. Pass [] for originError to allow publication lag,
% or an error identifier to validate an origin before the snapshot is read.
if nargin < 4, actualRows = []; end
if nargin < 5
    originError = [];
    if ~isempty(actualRows), originError = 'SubEpiPredict:SnapshotDateMismatch'; end
end
if DT == 365
    try
        if ischar(stamp) || isstring(stamp)
            number = datenum(char(stamp),'mm-dd-yyyy');
            valid = strcmp(datestr(number,'mm-dd-yyyy'),char(stamp));
        elseif isscalar(stamp)
            number = stamp;
            valid = isfinite(number) && number == fix(number);
        else
            number = datenum(stamp(1:3));
            back = datevec(number);
            valid = isequal(back(1:3),reshape(stamp(1:3),1,3));
        end
        first = datevec(datenum(firstDate));
        valid = valid && isequal(first(1:3),reshape(firstDate(1:3),1,3));
        calendarDate = datevec(number);
    catch
        valid = false;
    end
    if ~valid
        if isempty(originError), originError = 'SubEpiPredict:SnapshotDateMismatch'; end
        error(originError,'Annual dates must be valid calendar dates.');
    end
    % Use the original month and day every year, including after a leap day.
    yr = calendarDate(1);
    anniversary = datenum(yr,first(2),min(first(3),eomday(yr,first(2))));
    if ~isempty(originError) && number ~= anniversary
        error(originError,'Forecast date %s is outside the annual observation grid. Use %s for this year.', ...
            datestr(number,'mm-dd-yyyy'),datestr(anniversary,'mm-dd-yyyy'));
    end
    rows = yr - first(1) + 1 - (number < anniversary);
else
    number = datenum(stamp);
    rows = floor((number - datenum(firstDate)) / DT) + 1;
end
if ~isempty(actualRows) && (actualRows > rows || (~isempty(originError) && rows ~= actualRows))
    error('SubEpiPredict:SnapshotDateMismatch', ...
        ['Snapshot %s contains %d rows, but its date and the series start %s imply %d. ', ...
         'Check the first date and use a snapshot containing observations through the declared origin.'], ...
        datestr(number,'mm-dd-yyyy'),actualRows,datestr(datenum(firstDate),'mm-dd-yyyy'),rows);
end
end
