 
function [getperformance, deletetempfiles, forecastingperiod, weight_type1]=options_forecast

% <==============================================================================>
% <========================== Forecasting parameters ===================================>
% <==============================================================================>

getperformance=0; % flag or indicator variable (1/0) to calculate forecasting performance metrics or not

deletetempfiles=1; %flag or indicator variable (1/0) to indicate whether we wan to delete Forecast..mat files after use

forecastingperiod=30; % forecast horizon (number of time units ahead)

% <==============================================================================>
% <====================== weighting scheme for ensemble model ============================>
% <==============================================================================>

weight_type1=-1; % Equal weights when at least two ranks are available.
