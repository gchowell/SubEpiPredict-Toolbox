function [topmodels,acceptedFit,fitFiles] = subepidemicAvailableTopModels(topmodels,npatches_fixed,onset_fixed,smoothfactor1,cadfilename2,flag1,method1,dist1,calibrationperiod1,varargin)
%SUBEPIDEMICAVAILABLETOPMODELS Limit reports to ranks in the completed run.
%   Validate all members, including those beyond a requested display subset.
%   Callers may pass area, first date, DT and cumulative after the file key
%   to compare the current options with the original calibration calendar.
fitFiles=subepidemicFitRecord('files',cadfilename2,npatches_fixed,onset_fixed, ...
    smoothfactor1,flag1,method1,dist1,calibrationperiod1);
acceptedFit=subepidemicFitRecord('read',fitFiles,varargin{:});
if isempty(topmodels) || any(~isfinite(topmodels) | topmodels<1 | topmodels~=fix(topmodels))
    error('SubEpiPredict:InvalidSettings','Ranks must be positive integers.');
end
retained=topmodels(topmodels<=acceptedFit.topmodelsx);
if isempty(retained)
    error('SubEpiPredict:IncompleteFit','The fit has none of the requested ranks.');
end
if numel(retained)<numel(topmodels)
    subepidemicWarning('SubEpiPredict:TopModelsCapped', ...
        'The highest requested rank is %d, but the completed fit has %d.',max(topmodels),acceptedFit.topmodelsx);
end
topmodels=retained;
end
