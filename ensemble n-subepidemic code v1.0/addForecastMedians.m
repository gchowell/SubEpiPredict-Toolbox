function T = addForecastMedians(T,modelMedian,useModel)
% Document the point forecast used for MAE, MSE and RMSE on each target.
predictive = T.median;
predictive(predictive < 0) = 0;  % same nonnegative median as the issued quantiles
T.predictive_median = predictive;
T.model_median = modelMedian(:);
if useModel
    T.point_forecast = T.model_median;
else
    T.point_forecast = T.predictive_median;
end
T.point_score_uses_model_median = repmat(double(useModel),height(T),1);
end
