function T = addLeadScoreColumns(T,atLead,throughLead)
% Each input row holds absolute error, squared error, 95% coverage (%) and WIS.
T.WIS_at_lead = atLead(:,4);
T.WIS_through_lead = throughLead(:,4);
T.absolute_error_at_lead = atLead(:,1);
T.MAE_through_lead = throughLead(:,1);
T.squared_error_at_lead = atLead(:,2);
T.MSE_through_lead = throughLead(:,2);
T.coverage95_pct_at_lead = atLead(:,3);
T.coverage95_pct_through_lead = throughLead(:,3);
end
