function T = subepidemicRankingTable(performanceTop,components)
T=array2table([performanceTop components],'VariableNames', ...
    {'i_th-ranked model','AICc','RelativeLikelihood','neg2_log_likelihood','complexity_penalty'});
end
