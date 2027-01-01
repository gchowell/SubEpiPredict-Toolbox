function [dates, lookupDate, hasFollowup] = subepidemicForecastDates(firstDate,DT,timelags,nFit,horizon,stamp,verificationDate)
% Calendar for plots, CSV rows and verification of a saved fit.
% timelags counts all rows removed by the calibration window and leading zeros.
stampDate = stamp;
if DT ~= 365, stampDate = datevec(datenum(stamp,'mm-dd-yyyy')); end
subepidemicSnapshotRows(firstDate,DT,stampDate,timelags + nFit);
indices = timelags + (0:nFit+horizon-1)';
if DT == 365
    years = firstDate(1) + indices;
    months = repmat(firstDate(2),size(years));
    dates = datenum(years,months,min(firstDate(3),eomday(years,months)));
else
    dates = datenum(firstDate) + DT * indices;
end
hasFollowup = horizon > 0 && subepidemicSnapshotRows(firstDate,DT,verificationDate) > timelags + nFit;
lookupDate = [];
if horizon > 0
    % getData takes the first target for daily/weekly data and the preceding year for annual data.
    lookupDate = datevec(dates(nFit + (DT ~= 365)));
end
end
