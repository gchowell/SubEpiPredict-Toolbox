function [getperformance, deletetempfiles, forecastingperiod, weight_type1] = options_forecast
% Four held-out weeks with softmax calibration WIS for weekly wastewater measurements.
% Weights require finite, positive calibration WIS for every member.
getperformance = 1;
deletetempfiles = 1;
forecastingperiod = 4;
weight_type1 = 3;
end
