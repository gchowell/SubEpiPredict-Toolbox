function subepidemicWriteSensitivity(abcMatFile,profile,enabled)
%SUBEPIDEMICWRITESENSITIVITY Export the best local profile on a fresh fit.
% The companion belongs to the current ABC file. No new window is left
% open and later bootstrap or forecast plots cannot close the saved image.
target=[abcMatFile(1:end-4) '-thresholdSensitivity.png'];
try
    if isfile(target), delete(target); end
    if ~enabled || isempty(profile), return; end
    state=rng;
    restoreState=onCleanup(@() rng(state)); %#ok<NASGU>
    fig=plotThresholdSensitivity(profile,[],[],'off');
    closePlot=onCleanup(@() delete(fig)); %#ok<NASGU>
    print(fig,target,'-dpng','-r160');
catch err
    % The saved numerical results and subsequent refits remain usable.
    subepidemicWarning('SubEpiPredict:SensitivityExport', ...
        'Could not export %s (%s).',target,err.message);
end
end
