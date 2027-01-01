function [getperformance, deletetempfiles, forecastingperiod, weight_type1] = options_forecast
% Four held-out weeks with inverse calibration WIS for weekly U.S. mpox counts.
% Weights require finite, positive calibration WIS for every member.
getperformance = 1;
deletetempfiles = 1;
forecastingperiod = 4;
weight_type1 = 2;
end
