% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

function [performanceTop, performanceEns, performanceBaseline, scoresByHorizonOut]=plotForecast_subepidemicFramework(outbreakx_pass,caddate1_pass,forecastingperiod_pass,weight_type1_pass)

% Revision 2026-11-16: both outputs always have a value. Before, performanceEns
% was never assigned (the ensemble table is built as performanceEnsF), so a
% call with two outputs ended in an error after all the work was done, and
% neither output was assigned when no forecast performance was requested.
performanceTop=[];
performanceEns=[];

% Revision j: fourth output, the scores at every horizon as written to the file
% performance-forecasting-byHorizon-...csv. Columns: model (0 = baseline, k =
% ranked k, 100+k = Ensemble(k)), horizon, MAE, MSE, coverage of the 95% PI,
% WIS, WIS relative to the baseline. Used by subepidemicRollingForecast.m.
scoresByHorizonOut=[];

% generate short-term forecasts using best fitting models and derive ensemble model


% <============================================================================>
% <=================== Declare global variables =======================================>
% <============================================================================>

global invasions
global timeinvasions
global Cinvasions
global npatches_fixed
global onset_fixed

global method1 dist1 factor1

global smoothfactor1

global calibrationperiod1

% <============================================================================>
% <================== Load the parameter values ===============================>
% <============================================================================>

% options.m
[cumulative1_INP, outbreakx_INP, caddate1_INP, cadregion_INP, caddisease_INP, datatype_INP, DT_INP, datevecfirst1_INP2, datevecend1_INP, numstartpoints_INP, topmodelsx_INP, M_INP, flag1_INP]=options;

% options_forecast.m
[getperformance_INP2, deletetempfiles_INP, forecastingperiod_INP, weight_type1_INP]=options_forecast;


% <============================================================================>
% <================================ Dataset ===================================>
% <============================================================================>

if exist('outbreakx_pass','var')==1 & isempty(outbreakx_pass)==0

    outbreakx=outbreakx_pass;

else
    outbreakx=outbreakx_INP;

end

if exist('caddate1_pass','var')==1 & isempty(caddate1_pass)==0

    caddate1=caddate1_pass;
else
    caddate1=caddate1_INP;
end


cumulative1=cumulative1_INP;

cadregion=cadregion_INP;

caddisease=caddisease_INP;

datatype=datatype_INP;

datevecfirst1=datevecfirst1_INP2;

datevecend1=datevecend1_INP;


DT=DT_INP; % temporal resolution in days (1=daily data, 7=weekly data, 365=yearly data).

if DT==1
    cadtemporal='daily';
elseif DT==7
    cadtemporal='weekly';
elseif DT==365
    cadtemporal='yearly';
end


% <============================================================================>
% <============================Adjustments to data ============================>
% <============================================================================>

%smoothfactor1=7; % <smoothfactor1>-day rolling average smoothing of the case series

%calibrationperiod1=90; % calibrates model using the most recent <calibrationperiod1> days  where calibrationperiod1<length(data1)

% <=============================================================================>
% <=========================== Statistical method ==============================>
% <=============================================================================>

%method1=0;  % Type of estimation method: 0 = LSQ

%dist1=0; % Normnal distribution to model error structure

M=M_INP; %number of bootstrap realizations to generate uncertainty estimates

% <==============================================================================>
% <========================= Growth model ==========================================>
% <==============================================================================>

%npatches_fixed=2; % maximum number of subepidemics considered in epidemic trajectory fit

GGM=0;  % 0 = GGM
GLM=1;  % 1 = GLM
GRM=2;  % 2 = GRM
LM=3;   % 3 = LM
RICH=4; % 4 = Richards

flagx=flag1_INP; % Sequence of subepidemic growth models considered in epidemic trajectory

%flagx=[RICH RICH]

% <===============================================================================================>
% <============= Number of best fitting models used to generate ensemble model ===================>
% <===============================================================================================>

topmodels1=1:topmodelsx_INP;

if npatches_fixed==1
    topmodels1=1;
end

% Revision i: warnings of this run are collected and listed at its end.
subepidemicWarningLog('start');

% Revision h: use the ranked models the saved fit holds, if options.m asks for
% more (subepidemicAvailableTopModels.m).
topmodels1=subepidemicAvailableTopModels(topmodels1,npatches_fixed,onset_fixed,smoothfactor1, ...
    strcat(cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-state-',num2str(outbreakx),'-',caddate1), ...
    flag1_INP,method1,dist1,calibrationperiod1);

% Random seed, if the setting rngSeed is given (subepidemicSeed.m).
rngInfo=subepidemicSeed('plotForecast_subepidemicFramework');

% Panel grid for the ranked models. subepidemicPanelGrid.m gives the grid
% used before whenever that grid has enough panels; for 16, 24, 32, ... top
% models the earlier rule returned too few and the script stopped.
[rows,cols]=subepidemicPanelGrid(length(topmodels1));

% Grid of the ensemble figure (figure 500), one panel per ensemble: 1 by 3 as
% before for up to four top models, more rows of three beyond that. It was
% fixed at 1 by 3, so a fifth top model stopped the run.
ensemblePanelGrid=[max(1,ceil((length(topmodels1)-1)/3)) 3];


% <==============================================================================>
% <========================== Forecasting parameters ===================================>
% <==============================================================================>

getperformance=getperformance_INP2; % flag or indicator variable (1/0) to calculate forecasting performance or not

deletetempfiles=deletetempfiles_INP; %flag or indicator variable (1/0) to delete Forecast..mat files after use

if exist('forecastingperiod_pass','var')==1 & isempty(forecastingperiod_pass)==0
    forecastingperiod=forecastingperiod_pass; %forecast horizon (number of data points ahead)
else
    forecastingperiod=forecastingperiod_INP; %forecast horizon (number of data points ahead)
end

printscreen1=1;  % print plots with the results

% <==============================================================================>
% <====================== weighting scheme for ensemble model ============================>
% <==============================================================================>


if exist('weight_type1_pass','var')==1 & isempty(weight_type1_pass)==0
    weight_type1=weight_type1_pass;

else
    weight_type1=weight_type1_INP;
end


weight_type1=ensembleWeightRule(weight_type1);
WISC_hash=NaN(length(topmodels1),1); % Calibration WIS for each rank.



% <=================================================================================>
% <========== Initialize variables to store forecast metrics across models =============================>
% <=================================================================================>

RMSECSS=[];
MSECSS=[];
MAECSS=[];
PICSS=[];
MISCSS=[];
RMSEFSS=[];
MSEFSS=[];
MAEFSS=[];
PIFSS=[];
MISFSS=[];

WISCSS=[];

% Revision i: forecast scores of every horizon, one row per model and horizon:
% [model horizon MAE MSE coverage WIS], model = rank, or 100 + k for Ensemble(k).
scoresByHorizon=[];
performanceBaseline=[];
WISFSS=[];

quantilescs=[];
quantilesfs=[];

% <==================================================================================================>
% <========== plot short-term forecasts for top-ranking subepidemic models and the ensemble models =========================>
% <==================================================================================================>

forecasts_best=[];
forecasts_ENS2=[];
forecasts_ENS3=[];
forecasts_ENS4=[];

%for run_id=0:1:52*ndays-1
for run_id=-1

    cc1=1;

    close all

    run_id=0;

    cadfilename2=strcat(cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-state-',num2str(outbreakx),'-',caddate1);

    AICc_rank1=[];
    relativelik_rank1=[];

    %figure(10)
    %tiledlayout(rows,cols)

    %figure(11)
    %tiledlayout(rows,cols)


    for rankx=topmodels1

        rankx;

        % Resetting the array for quantiles
        combinedQuantiles = [];

        npatches=npatches_fixed;

        %caddate1='04-05-21';

        % <========================================================================================>
        % <================================ Load model results ==========================================>
        % <========================================================================================>

        %strcat('./output/modifiedLogisticPatch-ensem-npatchesfixed-',num2str(npatches_fixed),'-onsetfixed-',num2str(onset_fixed),'-smoothing-',num2str(smoothfactor1),'-',cadfilename2,'-flag1-',num2str(flagx(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(calibrationperiod1),'-rank-',num2str(rankx),'.mat')

        load (strcat('./output/modifiedLogisticPatch-ensem-npatchesfixed-',num2str(npatches_fixed),'-onsetfixed-',num2str(onset_fixed),'-smoothing-',num2str(smoothfactor1),'-',cadfilename2,'-flag1-',num2str(flagx(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(calibrationperiod1),'-rank-',num2str(rankx),'.mat'))


        datevecfirst1=datevecfirst1_INP2;

        getperformance=getperformance_INP2;


        rankx;
        AICc_rank1=[AICc_rank1;[rank1 AICc_best]];
        relativelik_rank1=[relativelik_rank1;[rank1 relativelik_i(rankx)]];


        d_hat=1;

        cc3=1;

        % <========================================================================================>
        % <================================ Compute short-term forecast ===================================>
        % <========================================================================================>

        timevect=(data1(:,1));

        timevect2=(0:t_window(end)-1+forecastingperiod);

        % vector to store forecast mean curves
        curvesforecasts1=[];

        % vector to store forecast prediction curves
        curvesforecasts2=[];

        color1=['r-';'b-';'g-';'m-';'c-';'k-';'y-';'r-';'b-';'g-';'m-';'c-';'k-';'y-';'r-';'b-';'g-';'m-';'c-';'k-';'y-';'r-';'b-';'g-';'m-';'c-';'k-';'y-';'r-';'b-';'g-';'m-';'c-';'k-';'y-';];


        if printscreen1
            figure(10)

            subplot(rows,cols,cc1)

        end

        % generate forecast curves from each bootstrap realization

        nSimulationsSkipped=0; % refits left out because their curve could not be simulated
        firstSkipMessage='';

        for realization=1:M

            rs_hat=Phatss(realization,1:npatches);
            ps_hat=Phatss(realization,npatches+1:2*npatches);
            as_hat=Phatss(realization,2*npatches+1:3*npatches);
            Ks_hat=Phatss(realization,3*npatches+1:4*npatches);




            if (method1==3) | (method1==4)

                factor1=Phatss(realization,end-1);

            elseif (method1==5)

                factor1=Phatss(realization,end-1);

                d_hat=Phatss(realization,end);

            end


            % Shared initialization, activation reset, and incidence conversion.
            % A refit whose curve cannot be simulated to the end of the forecast
            % period is left out and counted (subepidemicSimulateRefit.m); what
            % happens then is decided after the loop (subepidemicSkippedRefits.m).
            [simulated,x,totinc,patchIncidence,skipMessage]=subepidemicSimulateRefit(timevect2,data1(1,2),npatches,onset_fixed, ...
                onset_thr,flag1,rs_hat,ps_hat,as_hat,Ks_hat);

            if ~simulated
                nSimulationsSkipped=nSimulationsSkipped+1;
                if isempty(firstSkipMessage)
                    firstSkipMessage=sprintf('refit %d: %s',realization,skipMessage);
                end
                continue
            end

            totinc=real(totinc);
            patchIncidence=real(patchIncidence);

            for j=1:npatches

                incidence1=patchIncidence(:,j);

                if printscreen1
                    plot(timevect2,incidence1,color1(j,:))
                    hold on
                end

            end



            bestfit=totinc;

            gray1=gray(10);

            if printscreen1
                plot(timevect2,totinc,'color',gray1(7,:))

            end

            curvesforecasts1=[curvesforecasts1 totinc];

            forecasts2=AddPoissonError(cumsum(totinc),20,dist1,factor1,d_hat);

            curvesforecasts2=[curvesforecasts2 forecasts2];

        end


        % Number of refits the forecast of this ranked model rests on, and the
        % policy for those left out: warning up to the share allowed by the
        % setting maxSkippedRefitFraction, error beyond it or when none is left.
        nForecastCurves=size(curvesforecasts1,2);
        subepidemicSkippedRefits('Forecast',rank1,nSimulationsSkipped,M,firstSkipMessage);

        [quantilesc,quantilesf]=computeQuantiles(data1,curvesforecasts2,forecastingperiod);

        quantilescs=[quantilescs;quantilesc];

        quantilesfs=[quantilesfs;quantilesf];

        % Names for quantile forecast table
        quantNamesRanked = {'Q_0.010', 'Q_0.025', 'Q_0.050', 'Q_0.100', 'Q_0.150', 'Q_0.200', 'Q_0.250', 'Q_0.300', 'Q_0.350', 'Q_0.400', 'Q_0.450', 'Q_0.500', 'Q_0.550', 'Q_0.600', 'Q_0.650', 'Q_0.700', 'Q_0.750', 'Q_0.800', 'Q_0.850', 'Q_0.900', 'Q_0.950', 'Q_0.975', 'Q_0.990'};

        % Quantile forecast array
        combinedQuantiles = [quantilesc; quantilesf];
        combinedQuantilesTable = array2table(combinedQuantiles, 'VariableNames', quantNamesRanked);

        % Exporting the quantile forecasts
        writetable(combinedQuantilesTable,strcat('./output/quantile-ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))


        % compute doubling times

        % Revision 2026-11-16: meandoublingtime starts empty. It used to start as M zeros
        % and the M values were appended after them, which halved the mean and put the
        % lower limit at 0. Curves with no doubling give NaN and are left out.
        meandoublingtime=[];

        doublingtimess=zeros(30,nForecastCurves)+NaN; % one column per curve (revision g: was M)

        maxd=1;



        for j=1:nForecastCurves

            [tds,C0data,curve,doublingtimes]=getDoublingTimeCurve(max(curvesforecasts1(:,j),0),DT,0);

            doublingtimess(1:length(doublingtimes),j)=doublingtimes;

            if maxd<length(doublingtimes)
                maxd=length(doublingtimes);
            end

            meandoublingtime=[meandoublingtime;mean(doublingtimes)];
        end

        doublingtimess=doublingtimess(1:maxd,1:nForecastCurves);

        seq_doublingtimes=[];

        for j=1:maxd

            index1=find(~isnan(doublingtimess(j,:)));

            seq_doublingtimes=[seq_doublingtimes;[j mean(doublingtimess(j,index1)) quantile(doublingtimess(j,index1),0.025) quantile(doublingtimess(j,index1),0.975) length(index1)./M]];

        end

        seq_doublingtimes; % [ith doubling, mean, 95%CI LB, 95%CI UB, prob. i_th doubling]

        % Mean doubling times
        meandoublingtime=meandoublingtime(~isnan(meandoublingtime));
        if isempty(meandoublingtime) % no curve doubled
            dmean=NaN;
            dLB=NaN;
            dUB=NaN;
        else
            dmean=mean(meandoublingtime);
            dLB=quantile(meandoublingtime,0.025);
            dUB=quantile(meandoublingtime,0.975);
        end

        param_doubling=[dmean dLB dUB]

        % <=============================================================================================>
        % <============================== Save file with doubling time estimates =======================>
        % <=============================================================================================>

        T = array2table(seq_doublingtimes);
        T.Properties.VariableNames(1:5) = {'i_th doubling','db mean','db 95%CI LB','db 95% CI UB','prob. i_th doubling'};
        writetable(T,strcat('./output/doublingTimes-ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))



        % <==============================================================================================>
        % <================================ Plot short-term forecast ============================================>
        % <==============================================================================================>


        if printscreen1

            title(strcat(num2ordinal(rank1),' Ranked Model'))

            line1=plot(data1(:,1),data1(:,2),'ko');
            set(line1,'LineWidth',2)


            %title(getUSstateName(outbreak2))


            axis([0 length(timevect2)-1 0 max(data1(:,2))*2])


            line2=[timevect(end) 0;timevect(end) max(data1(:,2))*2];


            line1=plot(line2(:,1),line2(:,2),'k--');
            set(line1,'LineWidth',2)

            caddate1=datestr(datenum(caddate1),'mm-dd-yyyy');

            datenum1=datenum([str2num(caddate1(7:10)) str2num(caddate1(1:2)) str2num(caddate1(4:5))]);


            datevec1=datevec(datenum1+forecastingperiod*DT);

            wave=[datevecfirst1 datevec1(1:3)];

            % plot dates in x axis
            'day=';
            datenum1=datenum(wave(1:3))+timelags*DT; % start of fall wave (reference date)
            datestr(datenum1);

            datenumIni=datenum1;
            datenumEnd=datenum(wave(4:6));

            dates1=datestr(datenumIni:DT:datenumEnd,'mm-dd');

            if DT==1

                set(gca, 'XTick', 0:3:length(dates1(:,1))-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:3:end,:)));

                xticklabel_rotate;
                xtickangle(45)

            elseif DT==7

                set(gca, 'XTick', 0:2:length(dates1(:,1))-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:2:end,:)));

                xticklabel_rotate;

            elseif DT==365

                years1=wave(1)+timelags:wave(1)+timelags+length(dates1(:,1))-1;

                set(gca,'XTick',0:1:length(years1)-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',num2str(years1')));

            end


            line1=plot(line2(:,1),line2(:,2),'k--');
            set(line1,'LineWidth',2)


            ylabel(strcat(caddisease,{' '},datatype))

            %title(strcat('Sub-epidemic Model Forecast',{' '},getUSstateName(outbreakx),{' '},'- Reported by',{' '},caddate1))

            set(gca,'FontSize',GetAdjustedFontSize)
            set(gcf,'color','white')


        end

        LB1=quantile(curvesforecasts2',0.025);
        LB1=(LB1>=0).*LB1;

        UB1=quantile(curvesforecasts2',0.975);
        UB1=(UB1>=0).*UB1;

        if rank1==1 %top model
            %store forecast for top-ranking subepidemic model
            forecasts_best=[forecasts_best;[median(curvesforecasts2(end-forecastingperiod+1:end,:),2) LB1(end-forecastingperiod+1:end)' UB1(end-forecastingperiod+1:end)']];
        end

        if printscreen1

            figure(11)

            subplot(rows,cols,cc1)


            hold on

            h=area(timevect2',[LB1' UB1'-LB1']);
            hold on

            h(1).FaceColor = [1 1 1];
            h(2).FaceColor = [0.8 0.8 0.8];

            line1=plot(timevect2,median(curvesforecasts2,2),'r-');

            set(line1,'LineWidth',2)

            line1=plot(timevect2,LB1,'k--');
            set(line1,'LineWidth',2)

            line1=plot(timevect2,UB1,'k--');
            set(line1,'LineWidth',2)

            % plot time series datalatest
            line1=plot(data1(:,1),data1(:,2),'ko');
            set(line1,'LineWidth',2)

            axis([0 length(timevect2)-1 0 max(UB1)*1.2])

            line2=[timevect(end) 0;timevect(end) max(UB1)*1.20];

            box on

            line1=plot(line2(:,1),line2(:,2),'k--');
            set(line1,'LineWidth',2)


            % plot dates in x axis
            'day=';
            datenum1=datenum(wave(1:3))+timelags*DT; % start of fall wave (reference date)
            datestr(datenum1);

            datenumIni=datenum1;
            datenumEnd=datenum(wave(4:6));

            dates1=datestr(datenumIni:DT:datenumEnd,'mm-dd');

            if DT==1

                set(gca, 'XTick', 0:3:length(dates1(:,1))-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:3:end,:)));

                xticklabel_rotate;

            elseif DT==7

                set(gca, 'XTick', 0:2:length(dates1(:,1))-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',dates1(1:2:end,:)));

                xticklabel_rotate;

            elseif DT==365

                %years1=wave(1)+timelags:wave(4);

                years1=wave(1)+timelags:wave(1)+timelags+length(dates1(:,1))-1;

                set(gca,'XTick',0:1:length(years1)-1);
                set(gca, 'XTickLabel', strcat('\fontsize{14}',num2str(years1')));

            end


            line1=plot(line2(:,1),line2(:,2),'k--');
            set(line1,'LineWidth',2)

            ylabel(strcat(caddisease,{' '},datatype))

            title(strcat(num2ordinal(rank1),' Ranked Model'))

            %title(strcat('Sub-epidemic Model Forecast-',{' '},getUSstateName(outbreakx),{' '},'- Reported by',{' '},caddate1))

            set(gca,'FontSize',GetAdjustedFontSize)
            set(gcf,'color','white')

        end

        % <=========================================================================================>
        % <================================ Save short-term forecast results ==================================>
        % <=========================================================================================>

        save(strcat('./output/Forecast-modifiedLogisticPatch-ensem-npatchesfixed-',num2str(npatches_fixed),'-onsetfixed-',num2str(onset_fixed),'-smoothing-',num2str(smoothfactor1),'-',cadfilename2,'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(calibrationperiod1),'-forecastingperiod-',num2str(forecastingperiod),'-rank-',num2str(rankx),'.mat'),'curvesforecasts1','curvesforecasts2','datevecfirst1','datevecend1','timevect2','timelags','cadtemporal','nSimulationsSkipped','nForecastCurves')

        % <=============================================================================================>
        % <=================== Plot data for the forecast period (if getperformance=1) ===================================>
        % <=============================================================================================>

        datenum1=datenum([str2num(caddate1(7:10)) str2num(caddate1(1:2)) str2num(caddate1(4:5))]);

        if (DT~=365)

            datenum1=datenum1+DT;

        end


        if getperformance & forecastingperiod>0

            data2=getData(cumulative1,cadtemporal,caddisease,datatype,cadregion,DT,datevecfirst1,datevecend1,datevec(datenum1),outbreak1,forecastingperiod);

            timevect2=(data1(end,1)+1:(data1(end,1)+1+forecastingperiod-1));

            if printscreen1

                line2=plot(timevect2,data2,'ro');
                set(line2,'LineWidth',2)

            end

            % <=============================================================================================>
            % <============================== Save file with forecast ======================================>
            % <=============================================================================================>

            if DT==365

                forecastdata=[(1:1:length([data1(:,2);data2]))' [data1(:,2);data2] median(curvesforecasts2,2) LB1' UB1'];

                T = array2table(forecastdata);
                T.Properties.VariableNames(1:5) = {'year','data','median','LB','UB'};
                T = addForecastMedians(T,median(curvesforecasts1,2),true);
                writetable(T,strcat('./output/ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))


            else

                forecastdata=[str2num(datestr((datenumIni:DT:datenumEnd)','yyyy')) str2num(datestr((datenumIni:DT:datenumEnd)','mm')) str2num(datestr((datenumIni:DT:datenumEnd)','dd')) [data1(:,2);data2] median(curvesforecasts2,2) LB1' UB1'];


                T = array2table(forecastdata);
                T.Properties.VariableNames(1:7) = {'year','month','day','data','median','LB','UB'};
                T = addForecastMedians(T,median(curvesforecasts1,2),true);
                writetable(T,strcat('./output/ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

            end

        else

            timevect2=[];

            data2=[];

            % <=============================================================================================>
            % <============================== Save file with forecast ======================================>
            % <=============================================================================================>

            if DT==365

                forecastdata=[(1:1:length([data1(:,2);zeros(forecastingperiod,1)+NaN]))' [data1(:,2);zeros(forecastingperiod,1)+NaN] median(curvesforecasts2,2) LB1' UB1'];

                T = array2table(forecastdata);
                T.Properties.VariableNames(1:5) = {'year','data','median','LB','UB'};
                T = addForecastMedians(T,median(curvesforecasts1,2),true);
                writetable(T,strcat('./output/ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))


            else

                length([str2num(datestr((datenumIni:DT:datenumEnd)','yyyy')) str2num(datestr((datenumIni:DT:datenumEnd)','mm')) str2num(datestr((datenumIni:DT:datenumEnd)','dd'))]);

                length([data1(:,2);zeros(forecastingperiod,1)+NaN]);

                length(LB1);


                forecastdata=[str2num(datestr((datenumIni:DT:datenumEnd)','yyyy')) str2num(datestr((datenumIni:DT:datenumEnd)','mm')) str2num(datestr((datenumIni:DT:datenumEnd)','dd')) [data1(:,2);zeros(forecastingperiod,1)+NaN] median(curvesforecasts2,2) LB1' UB1'];

                T = array2table(forecastdata);
                T.Properties.VariableNames(1:7) = {'year','month','day','data','median','LB','UB'};
                T = addForecastMedians(T,median(curvesforecasts1,2),true);
                writetable(T,strcat('./output/ranked(', num2str(rank1),')-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))
            end

        end

        datalatest2=[data1;[timevect2' data2]];

        % <==================================================================================================>
        % <========== Get forecast performance metrics for the model (if getperformance=1) =====================================>
        % <==================================================================================================>

        [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1 RMSEFS_model1 MSEFS_model1 MAEFS_model1 PIFS_model1 MISFS_model1]=computeforecastperformance(data1,datalatest2,curvesforecasts1,curvesforecasts2,forecastingperiod*getperformance);

        [WISC,WISFS,~,~,wisAtModel]=computeWIS(data1,datalatest2,curvesforecasts2,forecastingperiod*getperformance);

        WISC_hash(rankx,1)=WISC;  %save WISC for the model to be used to weight the models in the ensemble in function getensemblesubepidemics


        % store metrics for calibration
        RMSECSS=[RMSECSS;[rankx outbreakx datenum(caddate1) RMSECS_model1(end,end)]];
        MSECSS=[MSECSS;[rankx outbreakx datenum(caddate1) MSECS_model1(end,end)]];
        MAECSS=[MAECSS;[rankx outbreakx datenum(caddate1) MAECS_model1(end,end)]];
        PICSS=[PICSS;[rankx outbreakx datenum(caddate1) PICS_model1(end,end)]];
        MISCSS=[MISCSS;[rankx outbreakx datenum(caddate1) MISCS_model1(end,end)]];

        WISCSS=[WISCSS;[rankx outbreakx datenum(caddate1) WISC(end,end)]];


        % store metrics for short-term forecasts
        if getperformance && forecastingperiod>0

            RMSEFSS=[RMSEFSS;[rankx outbreakx datenum(caddate1) RMSEFS_model1(end,end)]];
            MSEFSS=[MSEFSS;[rankx outbreakx datenum(caddate1) MSEFS_model1(end,end)]];
            MAEFSS=[MAEFSS;[rankx outbreakx datenum(caddate1) MAEFS_model1(end,end)]];
            PIFSS=[PIFSS;[rankx outbreakx datenum(caddate1) PIFS_model1(end,end)]];
            MISFSS=[MISFSS;[rankx outbreakx datenum(caddate1) MISFS_model1(end,end)]];

            WISFSS=[WISFSS;[rankx outbreakx datenum(caddate1) WISFS(end,end)]];

            % every horizon, not only the last (revision i)
            scoreRows = size(data1,1)+(1:forecastingperiod);
            modelSteps = pointCoverageAtLead(quantilesf,datalatest2(scoreRows,2),median(curvesforecasts1(scoreRows,:),2));
            scoresByHorizon=[scoresByHorizon;[rankx+zeros(forecastingperiod,1) MAEFS_model1(:,1) MAEFS_model1(:,2) MSEFS_model1(:,2) PIFS_model1(:,2) WISFS(:,2) wisAtModel modelSteps]]; %#ok<AGROW>

        end


        cc1=cc1+1;


        % <=============================================================================================>
        % <=================== Get performance metrics for ensemble model, Ensemble(K) ===============================>
        % <=============================================================================================>

        if rankx>1

            [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1 WISC RMSEFS_model1 MSEFS_model1 MAEFS_model1 PIFS_model1 MISFS_model1 WISFS forecast1 quantilesc quantilesf ensemblePoint]=getensemblesubepidemicmodels(cumulative1,cadfilename2,datevecfirst1,npatches_fixed,onset_fixed,smoothfactor1,outbreakx,cadregion,caddate1,caddisease,datatype,flag1,method1,dist1,calibrationperiod1,1:rankx,forecastingperiod,getperformance,weight_type1,WISC_hash,[],printscreen1,ensemblePanelGrid);

            quantilescs=[quantilescs;quantilesc];

            quantilesfs=[quantilesfs;quantilesf];


            %store calibration performance metrics
            RMSECSS=[RMSECSS;[100+rankx outbreakx datenum(caddate1) RMSECS_model1(end,end)]];
            MSECSS=[MSECSS;[100+rankx outbreakx datenum(caddate1) MSECS_model1(end,end)]];
            MAECSS=[MAECSS;[100+rankx outbreakx datenum(caddate1) MAECS_model1(end,end)]];
            PICSS=[PICSS;[100+rankx outbreakx datenum(caddate1) PICS_model1(end,end)]];
            MISCSS=[MISCSS;[100+rankx outbreakx datenum(caddate1) MISCS_model1(end,end)]];

            WISCSS=[WISCSS;[100+rankx outbreakx datenum(caddate1) WISC(end,end)]];


            if getperformance && forecastingperiod>0

                %store metrics for short-term forecasts
                RMSEFSS=[RMSEFSS;[100+rankx outbreakx datenum(caddate1) RMSEFS_model1(end,end)]];
                MSEFSS=[MSEFSS;[100+rankx outbreakx datenum(caddate1) MSEFS_model1(end,end)]];
                MAEFSS=[MAEFSS;[100+rankx outbreakx datenum(caddate1) MAEFS_model1(end,end)]];
                PIFSS=[PIFSS;[100+rankx outbreakx datenum(caddate1) PIFS_model1(end,end)]];
                MISFSS=[MISFSS;[100+rankx outbreakx datenum(caddate1) MISFS_model1(end,end)]];

                WISFSS=[WISFSS;[100+rankx outbreakx datenum(caddate1) WISFS(end,end)]];

                % every horizon, not only the last (revision i)
                ensembleSteps = pointCoverageAtLead(quantilesf,datalatest2(size(data1,1)+(1:forecastingperiod),2),ensemblePoint);
                wisAtEnsemble = wisFromQuantiles(quantilesf,datalatest2(size(data1,1)+(1:forecastingperiod),2),[0.01 0.025 0.05:0.05:0.95 0.975 0.99]);
                scoresByHorizon=[scoresByHorizon;[100+rankx+zeros(forecastingperiod,1) MAEFS_model1(:,1) MAEFS_model1(:,2) MSEFS_model1(:,2) PIFS_model1(:,2) WISFS(:,2) wisAtEnsemble ensembleSteps]]; %#ok<AGROW>
            end


            % store the first 3 ensemble forecasts including the 95% Prediction interval.
            switch rankx
                case 2
                    forecasts_ENS2=[forecasts_ENS2;[forecast1(end-forecastingperiod+1:end,:)]];

                case 3
                    forecasts_ENS3=[forecasts_ENS3;[forecast1(end-forecastingperiod+1:end,:)]];

                case 4
                    forecasts_ENS4=[forecasts_ENS4;[forecast1(end-forecastingperiod+1:end,:)]];

            end

        end

    end

    if deletetempfiles %flag or indicator variable (1/0) to delete Forecast..mat files after use
        for j=topmodels1

            delete(strcat('./output/Forecast-modifiedLogisticPatch-ensem-npatchesfixed-',num2str(npatches_fixed),'-onsetfixed-',num2str(onset_fixed),'-smoothing-',num2str(smoothfactor1),'-',cadfilename2,'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(calibrationperiod1),'-forecastingperiod-',num2str(forecastingperiod),'-rank-',num2str(j),'.mat'))
        end
    end

    %pause

end

if getperformance

    % <============================================================================>
    % <=================plot forecasting performance metrics for the top-ranked models ==============>
    % <============================================================================>

    index1=find(MAEFSS(:,1)>=100);

    index2=setdiff(1:length(MAEFSS(:,1)),index1);

    figure(400)

    tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

    nexttile(1)
    line1=plot(MAEFSS(index2,1),MAEFSS(index2,4),'k-o');
    set(line1,'linewidth',2)
    xlabel('i_{th}Ranked Model')
    ylabel('MAE')

    set(gca,'FontSize', 16);
    set(gcf,'color','white')

    nexttile(2)
    line1=plot(MSEFSS(index2,1),MSEFSS(index2,4),'k-o');
    set(line1,'linewidth',2)
    xlabel('i_{th}Ranked Model')
    ylabel('MSE')

    set(gca,'FontSize', 16);
    set(gcf,'color','white')

    nexttile(3)
    line1=plot(PIFSS(index2,1),PIFSS(index2,4),'k-o');
    set(line1,'linewidth',2)
    xlabel('i_{th}Ranked Model')
    ylabel('Coverage of the 95% PI')

    set(gca,'FontSize', 16);
    set(gcf,'color','white')

    nexttile(4)

    line1=plot(WISFSS(index2,1),WISFSS(index2,4),'k-o');
    set(line1,'linewidth',2)
    xlabel('i_{th}Ranked Model')
    ylabel('WIS')

    set(gca,'FontSize', 16);
    set(gcf,'color','white')

    % <=============================================================================================>
    % <============================== Save file with top-ranked models' performance metrics =======================>
    % <=============================================================================================>

    performanceTop=[topmodels1' MAEFSS(index2,4) MSEFSS(index2,4) PIFSS(index2,4) WISFSS(index2,4) AICc_rank1(:,2) relativelik_rank1(:,2)];

    T = array2table(performanceTop);
    T.Properties.VariableNames(1:7) = {'i_th-ranked model','MAE','MSE','Coverage 95%PI','WIS','AICc','RelativeLikelihood'};
    writetable(T,strcat('./output/performance-forecasting-topRanked-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

    % <===========================================================================================>
    % <=================plot forecasting performance metrics of the ensemble models ==============>
    % <===========================================================================================>

    if  isempty(index1)~=1
        figure(401)

        tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

        nexttile(1)

        line1=plot((1+(1:length(index1)))',MAEFSS(index1,4),'k-o');
        set(line1,'linewidth',2)
        xlabel('Ensemble(i) model')
        ylabel('MAE')

        set(gca,'FontSize', 16);
        set(gcf,'color','white')

        nexttile(2)
        line1=plot((1+(1:length(index1)))',MSEFSS(index1,4),'k-o');
        set(line1,'linewidth',2)
        xlabel('Ensemble(i) model')
        ylabel('MSE')

        set(gca,'FontSize', 16);
        set(gcf,'color','white')

        nexttile(3)
        line1=plot((1+(1:length(index1)))',PIFSS(index1,4),'k-o');
        set(line1,'linewidth',2)
        xlabel('Ensemble(i) model')
        ylabel('Coverage of the 95% PI')

        set(gca,'FontSize', 16);
        set(gcf,'color','white')

        nexttile(4)

        line1=plot((1+(1:length(index1)))',WISFSS(index1,4),'k-o');
        set(line1,'linewidth',2)
        xlabel('Ensemble(i) model')
        ylabel('WIS')

        set(gca,'FontSize', 16);
        set(gcf,'color','white')

    end

    % <=============================================================================================>
    % <============================== Save file with ensemble performance metrics ==============================>
    % <=============================================================================================>

    performanceEnsF=[(1+(1:length(index1)))' MAEFSS(index1,4) MSEFSS(index1,4) PIFSS(index1,4) WISFSS(index1,4)];
    performanceEns=performanceEnsF; % second output of the function

    T = array2table(performanceEnsF);
    T.Properties.VariableNames(1:5) = {'Ensemble(i) model','MAE','MSE','Coverage 95%PI','WIS'};
    writetable(T,strcat('./output/performance-forecasting-Ensemble-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weight_type-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

    % <=============================================================================================>
    % <======= Revision i: flat baseline, and the forecast scores of every horizon ====================>
    % <=============================================================================================>
    % The baseline (subepidemicBaselineForecast.m) repeats the mean of the last
    % observations, with uncertainty from the errors the same rule made earlier
    % in the calibration data. It is scored with the functions that score the
    % models, so its rows can be compared with theirs. A model is worth using at
    % a horizon when its WIS there is below the baseline's.
    if forecastingperiod>0

        baselineSettings=subepidemicFitSettings();
        baselineWindow=baselineSettings.baselineWindow;
        if isempty(baselineWindow)
            if DT==1
                baselineWindow=7; % daily data: one week, to average the weekly reporting cycle
            else
                baselineWindow=1; % weekly or yearly data: the last observation
            end
        end

        baseline=subepidemicBaselineForecast(data1(:,2),forecastingperiod,baselineWindow);

        % curves in the layout of the model curves: calibration rows hold the data
        % (they are not scored), forecast rows hold the baseline
        baselineCurves1=[data1(:,2);baseline.point];
        baselineCurves2=[repmat(data1(:,2),1,size(baseline.samples,2));baseline.samples];

        [~,~,~,~,~,~,MSEFS_base,MAEFS_base,PIFS_base]=computeforecastperformance(data1,datalatest2,baselineCurves1,baselineCurves2,forecastingperiod);

        if all(isfinite(baseline.samples(:)))
            [~,WISFS_base,~,quantilesfBase,wisAtBase]=computeWIS(data1,datalatest2,baselineCurves2,forecastingperiod);
        else
            wisAtBase=NaN(forecastingperiod,1);
            quantilesfBase=NaN(forecastingperiod,23);
            % too few past errors for an interval: point scores only
            WISFS_base=[(1:forecastingperiod)' NaN(forecastingperiod,1)];
            PIFS_base(:,2)=NaN;
            subepidemicWarning('SubEpiPredict:BaselineWithoutInterval', ...
                ['The calibration series is too short to give the flat baseline an interval at every horizon ', ...
                 '(%d observations, window %d, horizon %d). Its MAE and MSE are reported; its WIS and coverage are not.'], ...
                size(data1,1),baseline.window,forecastingperiod);
        end

        % model code 0 = baseline; then the ranked models, then the ensembles (100 + k)
        baseSteps=pointCoverageAtLead(quantilesfBase,datalatest2(size(data1,1)+(1:forecastingperiod),2),baseline.point);
        scoresByHorizon=[[zeros(forecastingperiod,1) MAEFS_base(:,1) MAEFS_base(:,2) MSEFS_base(:,2) PIFS_base(:,2) WISFS_base(:,2) wisAtBase baseSteps];scoresByHorizon];
        scoresByHorizon=sortrows(scoresByHorizon,[1 2]);
        wisAtLead=scoresByHorizon(:,7);
        absError=scoresByHorizon(:,8);
        coverage=scoresByHorizon(:,9);
        scoresByHorizon=scoresByHorizon(:,1:6);

        % WIS of each row relative to the baseline at the same horizon (below 1 = better than the baseline)
        denominator = WISFS_base(scoresByHorizon(:,2),2);
        denominator(denominator <= 0) = NaN;
        relativeWIS = scoresByHorizon(:,6)./denominator;

        T = array2table([scoresByHorizon relativeWIS]);
        T.Properties.VariableNames(1:7) = {'model','horizon','MAE','MSE','Coverage 95%PI','WIS','WIS relative to baseline'};
        T.baseline_window = repmat(baseline.window,height(T),1);
        T = addLeadScoreColumns(T,[absError absError.^2 coverage wisAtLead],scoresByHorizon(:,3:6));
        writetable(T,strcat('./output/performance-forecasting-byHorizon-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weight_type-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

        % fourth output of the function: the table just written
        scoresByHorizonOut=[scoresByHorizon relativeWIS];

        % third output of the function: the baseline at the full horizon
        performanceBaseline=[MAEFS_base(end,2) MSEFS_base(end,2) PIFS_base(end,2) WISFS_base(end,2)];

        % the full horizon on the screen: baseline first, then the models
        atEnd=scoresByHorizon(:,2)==forecastingperiod;
        rowsEnd=[scoresByHorizon(atEnd,:) relativeWIS(atEnd)];
        fprintf('\nForecast scores over %d time unit(s). Baseline: flat at %.6g, the mean of the last %d observation(s).\n', ...
            forecastingperiod,baseline.level,baseline.window);
        fprintf('  %-14s %10s %10s %10s %14s\n','model','MAE','coverage','WIS','WIS/baseline');
        for rowEnd=1:size(rowsEnd,1)
            if rowsEnd(rowEnd,1)==0
                modelLabel='baseline';
            elseif rowsEnd(rowEnd,1)>100
                modelLabel=sprintf('Ensemble(%d)',rowsEnd(rowEnd,1)-100);
            else
                modelLabel=sprintf('ranked %d',rowsEnd(rowEnd,1));
            end
            fprintf('  %-14s %10.2f %10.1f %10.2f %14.2f\n',modelLabel,rowsEnd(rowEnd,3),rowsEnd(rowEnd,5),rowsEnd(rowEnd,6),rowsEnd(rowEnd,7));
        end
        fprintf('  (scores of every horizon from 1 to %d are in the file performance-forecasting-byHorizon-... in ./output)\n',forecastingperiod);

    end

end

% <=============================================================================================>
% <============================== Save file with top-ranked performance metrics (calibration) ====================>
% <=============================================================================================>

MAECSS(:,1);

index2=find(MAECSS(:,1)<100);

performanceC=[topmodels1' MAECSS(index2,4) MSECSS(index2,4) PICSS(index2,4) WISCSS(index2,4)]

T = array2table(performanceC);
T.Properties.VariableNames(1:5) = {'i_th-ranked model','MAE','MSE','Coverage 95%PI','WIS'};
writetable(T,strcat('./output/performance-calibration-topRanked-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

index1=find(MAECSS(:,1)>100);


performanceEnsC=[MAECSS(index1,1)-100 MAECSS(index1,4) MSECSS(index1,4) PICSS(index1,4) WISCSS(index1,4)]

T = array2table(performanceEnsC);
T.Properties.VariableNames(1:5) = {'Ensemble(i) model','MAE','MSE','Coverage 95%PI','WIS'};
writetable(T,strcat('./output/performance-calibration-Ensemble-onsetfixed-',num2str(onset_fixed),'-flag1-',num2str(flag1(1)),'-method-',num2str(method1),'-dist-',num2str(dist1),'-horizon-',num2str(forecastingperiod),'-weight_type-',num2str(weight_type1),'-',cadtemporal,'-',caddisease,'-',datatype,'-',cadregion,'-area-',num2str(outbreakx),'-',caddate1,'.csv'))

% Revision i: list the toolbox's warnings of this run once more (subepidemicWarningLog.m).
subepidemicWarningLog('summary','plotForecast_subepidemicFramework');
