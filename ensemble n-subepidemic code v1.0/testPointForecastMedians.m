function testPointForecastMedians()
% Recompute point errors from the exported fields for a deliberately asymmetric example.
model = [5 6 7; 0 2 4; 5 6 7];
predictive = [-3 -1 1; -4 -2 1; 10 12 15];
obs = [1 3; 2 1; 3 4];
cal = obs(1,:);
[qc,qf] = computeQuantiles(cal,predictive,2);
raw = median(predictive,2);
T = addForecastMedians(table(raw,'VariableNames',{'median'}),median(model,2),true);
assert(isequal(T.predictive_median,[qc(:,12);qf(:,12)]));
assert(isequal(T.model_median,[6;2;6]));
assert(isequal(T.point_score_uses_model_median,1*ones(3,1)));
assert(isequal(T.point_forecast,[6;2;6]));
% The scores are assigned inside evalc (which hides the printed output), so the
% variables are declared first. MATLAB otherwise reads the names as function
% calls; mae and mse are Deep Learning Toolbox functions, hence other names.
pointMSE = []; pointMAE = [];
evalc('[~,~,~,~,~,~,pointMSE,pointMAE]=computeforecastperformance(cal,obs,model,predictive,2);');
err=obs(2:end,2)-T.point_forecast(2:end);
assert(max(abs(pointMAE(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
assert(max(abs(pointMSE(:,2)-cumsum(err.^2)./(1:2)'))<1e-12);
% Separate weights for the trajectory and observation pools as in ensemble forecasts.
w1 = [0.1 0.2 0.7]; w2 = [0.7 0.2 0.1];
pm=subepidemicWeightedQuantile(predictive,0.5,w2);
mm=subepidemicWeightedQuantile(model,0.5,w1);
E=addForecastMedians(table(pm,'VariableNames',{'median'}),mm,true);
evalc('[~,~,~,~,~,~,pointMSE,pointMAE]=computeforecastperformance(cal,obs,model,predictive,2,w1,w2);');
err=obs(2:end,2)-E.point_forecast(2:end);
assert(max(abs(pointMAE(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
assert(max(abs(pointMSE(:,2)-cumsum(err.^2)./(1:2)'))<1e-12);
assert(any(abs(E.model_median-E.predictive_median)>1));
end
