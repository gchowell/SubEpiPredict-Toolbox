

function [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1 WISC RMSEFS_model1 MSEFS_model1 MAEFS_model1 PIFS_model1 MISFS_model1 WISFS forecast1 quantilesc quantilesf pointForecast]=getensemblesubepidemicmodels(cumulative1,cadfilename1,datevecfirst1,npatches_fixed,onset_fixed,smoothfactor1,outbreakx,cadregion,caddate1,caddisease,datatype,flag1,method1,dist1,calibrationperiod1,topmodels1,forecastingperiod,getperformance,weight_type1,WISC_hash,WISF_hash,printscreen1,ensemblePanelGrid,verifiedObservations,expectedRunId,exportFolder)

if isempty(topmodels1) || any(~isfinite(topmodels1) | topmodels1<1 | topmodels1~=fix(topmodels1))
    error('SubEpiPredict:InvalidSettings','Ranks must be positive integers.');
end
fitFiles=subepidemicFitRecord('files',cadfilename1,npatches_fixed,onset_fixed,smoothfactor1, ...
    flag1,method1,dist1,calibrationperiod1);
fitRunId=[];
load(fitFiles.screen,'-mat','RMSES','data1','DT','fitRunId');
if nargin<25
    % A direct call has no enclosing forecast driver to verify the full run.
    acceptedFit=subepidemicFitRecord('read',fitFiles,outbreakx,datevecfirst1,DT,cumulative1);
    expectedRunId=acceptedFit.fitRunId;
    if max(topmodels1)>acceptedFit.topmodelsx
        error('SubEpiPredict:IncompleteFit','Ensemble rank outside the completed fit.');
    end
end
if isempty(fitRunId) || ~isequal(expectedRunId,fitRunId)
    error('SubEpiPredict:IncompleteFit','The ABC screen changed while forecasting.');
end


% remove any repeated rows
% [npatches onset_thr AICc];

RMSES=unique(RMSES,'rows','stable');
timevect=data1(:,1);

%RMSES(:,1) %npatches
%RMSES(:,2) %onset_thr
%RMSES(:,3) % AICc


% Calibration WIS uses only the observations available at this origin.
weight_type1 = ensembleWeightRule(weight_type1);
standaloneExport=nargin<26;
if standaloneExport
    exportFolder=subepidemicRunExport('start','ensemble',expectedRunId);
    drawsDir='./output';
    expectedExportId='';
else
    drawsDir=exportFolder;
    [~,expectedExportId]=fileparts(exportFolder);
end
calibrationWIS = NaN(size(topmodels1));
if ~isempty(WISC_hash), calibrationWIS = WISC_hash(topmodels1); end
aicc = RMSES(topmodels1,3);
weights1 = subepidemicEnsembleWeights(weight_type1,aicc,calibrationWIS);

% weight_type1
% weights1
% sum(weights1)
% pause

%relativelik_i

%min1=min(AICc_best);
%weights1=exp(-(AICc_best-min1)/2)./(sum(exp(-(AICc_best-min1)/2)));


%%

% Revision of 2026-11-24. The ensemble is the mixture of its members. Member k
% with weight weights1(k) gives ALL its curves, and each of its M curves
% carries the weight weights1(k)/M; medians, intervals, quantiles and scores
% of the ensemble are weighted quantiles (subepidemicWeightedQuantile.m).
% Before, member k gave round(M*weights1(k)) curves drawn at random, so
% Ensemble(4) with equal weights used a quarter of the curves of each member,
% the rounding changed the weights (a member below 1/(2M) gave no curve), and
% the ensemble changed with the random seed. With equal weights and the same
% number of curves per member, the ensemble is now simply all curves together.
ensCurves1=[];   % model trajectories of the members, side by side
ensCurves2=[];   % predictive curves (trajectory plus noise) of the members
ensWeights1=[];  % one weight per column of ensCurves1
ensWeights2=[];  % one weight per column of ensCurves2

'ensemble';
topmodels1;

for memberIndex=1:numel(topmodels1)
    rank1=[];

    % Resetting the quantile array
    combinedQuantiles = [];

    fitRunId=[];
    forecastExportId='';
    load(strcat(drawsDir,filesep,'Forecast-modifiedLogisticPatch-ensem-npatchesfixed-',num2str(npatches_fixed),'-onsetfixed-',num2str(onset_fixed),'-smoothing-',num2str(smoothfactor1),'-',cadfilename1,'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(calibrationperiod1),'-forecastingperiod-',num2str(forecastingperiod),'-rank-',num2str(topmodels1(memberIndex)),'.mat'),'curvesforecasts1','curvesforecasts2','datevecfirst1','datevecend1','timevect2','timelags','cadtemporal','fitRunId','forecastExportId','rank1');
    if isempty(expectedExportId), expectedExportId=forecastExportId; end
    if isempty(forecastExportId) || ~isequal(forecastExportId,expectedExportId)
        error('SubEpiPredict:IncompleteFit','Forecast draws came from different exports.');
    end
    if ~isequal(expectedRunId,fitRunId) || ~isequal(rank1,topmodels1(memberIndex))
        error('SubEpiPredict:IncompleteFit','Forecast draw file mismatch for rank %d.',topmodels1(memberIndex));
    end
    rank1=topmodels1(memberIndex);

    M1=length(curvesforecasts1(1,:));

    M2=length(curvesforecasts2(1,:));

    if weights1(memberIndex)>0 && (M1==0 || M2==0)
        error('SubEpiPredict:EnsembleEmpty','A positive-weight member has no forecast curves.');
    end
    if weights1(memberIndex)>0
        ensCurves1=[ensCurves1 curvesforecasts1];
        ensWeights1=[ensWeights1 repmat(weights1(memberIndex)/M1,1,M1)];

        ensCurves2=[ensCurves2 curvesforecasts2];
        ensWeights2=[ensWeights2 repmat(weights1(memberIndex)/M2,1,M2)];
    end

end

[forecastDates,lookupDate,hasFollowup] = subepidemicForecastDates( ...
    datevecfirst1,DT,timelags,size(data1,1),forecastingperiod,caddate1,datevecend1);
getperformance = getperformance && hasFollowup;
if getperformance
    if nargin < 24
        verifiedObservations = getData(cumulative1,cadtemporal,caddisease,datatype,cadregion,DT, ...
            datevecfirst1,datevecend1,lookupDate,outbreakx,forecastingperiod,true);
    end
    getperformance = ~isempty(verifiedObservations);
end
if ~getperformance
    % Direct calls without scoring can omit the verification argument.
    verifiedObservations=[];
end
dateColumns = datevec(forecastDates);
dateColumns = dateColumns(:,1:3);

if isempty(ensCurves1) || isempty(ensCurves2)
    error('SubEpiPredict:EnsembleEmpty', ...
        'Ensemble of %d models: no member with a positive weight has forecast curves.',numel(topmodels1));
end

curvesforecasts1=ensCurves1;

curvesforecasts2=ensCurves2;

% the weights sum to 1 (they already do unless a member was left out above)
ensWeights1=ensWeights1/sum(ensWeights1);
ensWeights2=ensWeights2/sum(ensWeights2);

% Median and 95% limits of the ensemble. They are computed here, not in the
% plot section, because the forecast files below need them with or without plots.
[issuedPoint,predictiveMean,ensLimits]=subepidemicPointForecast(curvesforecasts2,ensWeights2);
ensMedian=ensLimits(:,2);

LB1=ensLimits(:,1)';
LB1=(LB1>=0).*LB1;

UB1=ensLimits(:,3)';
UB1=(UB1>=0).*UB1;

% store forecast curves
forecast1=[issuedPoint UB1' LB1'];

modelMedian = subepidemicWeightedQuantile(curvesforecasts1,0.5,ensWeights1);
pointForecast = [];
if nargout >= 16 && getperformance && forecastingperiod>0
    rows = size(data1,1)+(1:forecastingperiod);
    pointForecast = issuedPoint(rows);
end
[quantilesc,quantilesf]=computeQuantiles(data1,curvesforecasts2,forecastingperiod,ensWeights2);

% Names for quantile forecast table
quantNamesRanked = {'Q_0.010', 'Q_0.025', 'Q_0.050', 'Q_0.100', 'Q_0.150', 'Q_0.200', 'Q_0.250', 'Q_0.300', 'Q_0.350', 'Q_0.400', 'Q_0.450', 'Q_0.500', 'Q_0.550', 'Q_0.600', 'Q_0.650', 'Q_0.700', 'Q_0.750', 'Q_0.800', 'Q_0.850', 'Q_0.900', 'Q_0.950', 'Q_0.975', 'Q_0.990'};

% Quantile forecast array
combinedQuantiles = [quantilesc; quantilesf];
combinedQuantilesTable = array2table(combinedQuantiles, 'VariableNames', quantNamesRanked);
if DT == 365
    combinedQuantilesTable.year = dateColumns(:,1);
end

% Exporting the quantile forecasts
writetable(combinedQuantilesTable,strcat(exportFolder,filesep,'quantileTimes-Ensemble(',num2str(topmodels1(end)),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weighttype-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))
writeEnsembleWeights(strcat(exportFolder,filesep,'ensemble-weights(',num2str(topmodels1(end)),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weighttype-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'),topmodels1,weight_type1,weights1,aicc,calibrationWIS);


if printscreen1

    figure(500)

    % One panel per ensemble, Ensemble(2) in panel 1. The grid was fixed at
    % 1 by 3, so the ensemble of five models asked for a fourth panel and the
    % run stopped. The forecast script now passes the grid for all ensembles;
    % without it, three panels as before, or as many as this ensemble needs.
    if nargin<23 || isempty(ensemblePanelGrid)
        ensemblePanelGrid=[1 max(3,topmodels1(end)-1)];
    end
    if ensemblePanelGrid(1)*ensemblePanelGrid(2)<topmodels1(end)-1
        ensemblePanelGrid=[ceil((topmodels1(end)-1)/3) 3];
    end
    subplot(ensemblePanelGrid(1),ensemblePanelGrid(2),topmodels1(end)-1)

    hold on

    size(LB1);
    size(timevect2);

    h=area(timevect2',[LB1' UB1'-LB1']);
    hold on

    set(h(1),'FaceColor',[1 1 1]);
    set(h(2),'FaceColor',[0.8 0.8 0.8]);

    %line1=plot(timevect2,quantile(curvesforecasts2',0.5),'r-')

    line1=plot(timevect2,issuedPoint,'r-');

    set(line1,'LineWidth',2)

    if  1
        line1=plot(timevect2,LB1,'k--');
        set(line1,'LineWidth',2)

        line1=plot(timevect2,UB1,'k--');
        set(line1,'LineWidth',2)
    end

    gray1=gray(10);

    % plot time series datalatest
    line1=plot(data1(:,1),data1(:,2),'ko');
    set(line1,'LineWidth',2)


    yBounds=subepidemicForecastYLimits(data1(:,2),verifiedObservations,LB1,issuedPoint,UB1);
    axis([0 length(timevect2)-1 yBounds])

    line2=[timevect(end) yBounds(1);timevect(end) yBounds(2)];

    box on

    line1=plot(line2(:,1),line2(:,2),'k--');
    set(line1,'LineWidth',2)


    % plot dates in x axis
    'day=';
    dates1=datestr(forecastDates,'mm-dd');

    if DT==1

        set(gca, 'XTick', 0:3:length(dates1(:,1))-1);
        set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:3:end,:)));

    elseif DT==7

        set(gca, 'XTick', 0:2:length(dates1(:,1))-1);
        set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:2:end,:)));

    elseif DT==365

        years1=dateColumns(:,1)';

        set(gca,'XTick',0:1:length(years1)-1);
        set(gca, 'XTickLabel', strcat('\fontsize{14}',num2str(years1')));

    end

    xticklabel_rotate;

    ylabel(strcat(caddisease,{' '},datatype))

    %title(strcat('Ensemble Model Forecast -',{' '},getUSstateName(outbreakx),{' '},'- Reported by',{' '},caddate1))
    title(strcat('Ensemble(',num2str(topmodels1(end)),')'))

    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')

end


% compute doubling times

% Revision 2026-11-16: meandoublingtime starts empty. It used to start as M zeros
% and the M values were appended after them, which halved the mean and put the
% lower limit at 0. Curves with no doubling give NaN and are left out.
% Revision of 2026-11-24: every curve of every member enters with its weight
% (ensWeights1), so the mean, the limits and the probability of the i-th
% doubling are weighted. The arrays are sized after the number of curves of
% the ensemble; they were sized after the last member loaded.
M1=length(curvesforecasts1(1,:));

meandoublingtime=zeros(M1,1)+NaN;

doublingtimess=zeros(30,M1)+NaN;

maxd=1;

for j=1:M1

    [tds,C0data,curve,doublingtimes]=getDoublingTimeCurve(max(curvesforecasts1(:,j),0),DT,0);

    doublingtimess(1:length(doublingtimes),j)=doublingtimes;

    if maxd<length(doublingtimes)
        maxd=length(doublingtimes);
    end

    meandoublingtime(j)=mean(doublingtimes);
end

doublingtimess=doublingtimess(1:maxd,1:M1);

seq_doublingtimes=[];

for j=1:maxd

    index1=find(~isnan(doublingtimess(j,:)));

    if isempty(index1)
        seq_doublingtimes=[seq_doublingtimes;[j NaN NaN NaN 0]];
    else
        weightsj=ensWeights1(index1);
        limitsj=subepidemicWeightedQuantile(doublingtimess(j,index1),[0.025 0.975],weightsj);
        seq_doublingtimes=[seq_doublingtimes;[j sum(weightsj.*doublingtimess(j,index1))/sum(weightsj) limitsj(1) limitsj(2) sum(weightsj)/sum(ensWeights1)]];
    end

end

seq_doublingtimes; % [ith doubling, mean, 95%CI LB, 95%CI UB, prob. i_th doubling]

% Mean doubling times
index1=find(~isnan(meandoublingtime));
if isempty(index1) % no curve doubled
    dmean=NaN;
    dLB=NaN;
    dUB=NaN;
else
    weightsj=ensWeights1(index1);
    dmean=sum(weightsj.*meandoublingtime(index1)')/sum(weightsj);
    limitsj=subepidemicWeightedQuantile(meandoublingtime(index1)',[0.025 0.975],weightsj);
    dLB=limitsj(1);
    dUB=limitsj(2);
end

param_doubling=[dmean dLB dUB]

% <=============================================================================================>
% <============================== Save file with doubling time estimates =======================>
% <=============================================================================================>

T = array2table(seq_doublingtimes);
T.Properties.VariableNames(1:5) = {'i_th doubling','db mean','db 95%CI LB','db 95% CI UB','prob. i_th doubling'};
writetable(T,strcat(exportFolder,filesep,'doublingTimes-Ensemble(',num2str(topmodels1(end)),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weighttype-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))


if getperformance

    % plot most recent data

    data2=verifiedObservations;

    timevect2=(data1(end,1)+1:(data1(end,1)+1+getperformance*forecastingperiod-1));

    if printscreen1
        line2=plot(timevect2,data2,'ro');
        set(line2,'LineWidth',2)
    end

    datalatest2=[data1;[timevect2' data2]];

    % <=============================================================================================>
    % <============================== Save file with forecast ======================================>
    % <=============================================================================================>
    observed = [data1(:,2);data2];

    %%  compute performance metrics

    [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1 RMSEFS_model1 MSEFS_model1 MAEFS_model1 PIFS_model1 MISFS_model1]=computeforecastperformance(data1,datalatest2,issuedPoint,curvesforecasts2,forecastingperiod*getperformance,[],ensWeights2);

    [WISC,WISFS]=computeWIS(data1,datalatest2,curvesforecasts2,forecastingperiod*getperformance,ensWeights2);

else

    % No later observations: the forecast is not scored, but the calibration
    % scores need only the calibration data. (They were NaN before, so the file
    % performance-calibration-Ensemble-... of a forecast issued without scores
    % was empty.) The forecast scores stay NaN.
    [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1]=computeforecastperformance(data1,data1,issuedPoint,curvesforecasts2,0,[],ensWeights2);

    RMSEFS_model1=NaN; MSEFS_model1=NaN; MAEFS_model1=NaN; PIFS_model1=NaN; MISFS_model1=NaN;

    WISC=computeWIS(data1,data1,curvesforecasts2,0,ensWeights2);

    WISFS=NaN;


    % <=============================================================================================>
    % <============================== Save file with forecast ======================================>
    % <=============================================================================================>
    observed = [data1(:,2);NaN(forecastingperiod,1)];
end

T = subepidemicForecastTable(dateColumns,DT,observed,ensMedian,LB1,UB1,modelMedian,predictiveMean);
writetable(T,strcat(exportFolder,filesep,'Ensemble(',num2str(topmodels1(end)),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weighttype-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

if standaloneExport
    subepidemicRunExport('finish',exportFolder,'ensemble',expectedRunId, ...
        struct('area',outbreakx,'origin',caddate1,'calibrationperiod1',calibrationperiod1, ...
        'horizon',forecastingperiod,'weight_type1',weight_type1,'ranks',topmodels1, ...
        'scored',logical(getperformance && forecastingperiod>0)));
end
