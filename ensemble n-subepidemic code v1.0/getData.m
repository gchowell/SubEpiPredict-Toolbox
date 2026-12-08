function data2=getData(cumulative1,cadtemporal,caddisease,datatype,cadregion,DT,datevecfirst1,datevecend1,date1,outbreak1,forecastingperiod,allowNoFollowup)
% An optional true allowNoFollowup returns [] if the file contains no target.
% A partial horizon still raises ForecastTooLong. Daily and weekly lookups use the
% first target date; annual lookups use the year immediately preceding the targets.


if nargin < 12, allowNoFollowup = false; end
if forecastingperiod==0
    data2=NaN;
else
    if cumulative1==1
        filename1=strcat('./input/cumulative-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-',datestr(datenum(datevecend1),'mm-dd-yyyy'),'.txt');
    else
        filename1=strcat('./input/',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-',datestr(datenum(datevecend1),'mm-dd-yyyy'),'.txt');
    end

    data=load(filename1);

    % A verification file can be published after its last observation.
    if size(data,1) > subepidemicSnapshotRows(datevecfirst1,DT,datevecend1)
        subepidemicSnapshotRows(datevecfirst1,DT,datevecend1,size(data,1));
    end

    dataprov=data';

    data1=dataprov(outbreak1,:)';

    if cumulative1==1
        data1=[data1(1);diff(data1)];
    end

    if DT==365
        first = date1(1) - datevecfirst1(1) + 2;
        if first < 2
            error('SubEpiPredict:TargetDate','The origin precedes the first observation.');
        end
    else
        offset = datenum(date1) - datenum(datevecfirst1);
        if offset < 0 || mod(offset,DT) ~= 0
            error('SubEpiPredict:TargetDate','The first forecast date is outside the observation grid.');
        end
        first = offset/DT + 1;
    end
    if allowNoFollowup && first > numel(data1)
        data2 = [];
    elseif first + forecastingperiod - 1 > numel(data1)
        error('SubEpiPredict:ForecastTooLong','Forecasting period is too long and cannot be evaluated with the available data.');
    else
        data2 = data1(first:first+forecastingperiod-1);
    end
end
