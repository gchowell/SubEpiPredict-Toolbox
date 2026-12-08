function rows = subepidemicSnapshotRows(firstDate, DT, stamp, actualRows)
% Number of observations through a snapshot's date, from the untrimmed first row.
if DT == 365
    rows = stamp(1) - firstDate(1) + 1;
else
    rows = floor((datenum(stamp) - datenum(firstDate)) / DT) + 1;
end
if nargin == 4 && rows ~= actualRows
    error('SubEpiPredict:SnapshotDateMismatch', ...
        ['Snapshot %s contains %d rows, but its date and the series start %s imply %d. ', ...
         'Check the first date and use a snapshot containing observations through the declared origin.'], ...
        datestr(datenum(stamp),'mm-dd-yyyy'),actualRows,datestr(datenum(firstDate),'mm-dd-yyyy'),rows);
end
end
