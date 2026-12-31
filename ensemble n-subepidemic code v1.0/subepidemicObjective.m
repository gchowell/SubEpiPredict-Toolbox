function [value,detail] = subepidemicObjective(z,context)
%SUBEPIDEMICOBJECTIVE Fitting objective with an explicit context, no globals.
%   [value,detail] = subepidemicObjective(z,context)
%
%   z        parameter vector [r(1:n), p(1:n), a(1:n), K(1:n), alpha, d]
%   context  struct with fields
%              timevect, ydata   observation times and the series fitted
%              I0                initial value (first observation)
%              npatches          number of sub-epidemics n
%              onset_fixed       0 asynchronous, 1 synchronous
%              onset_thr         onset threshold C_thr
%              flag1             growth-kernel code 0 to 5
%              method1           0 least squares, 1 Poisson, 3/4/5 negative
%                                binomial, 6 sum of absolute deviations
%              odeOptions        odeset structure (subepidemicOdeOptions)
%
%   value    SSE, sum of absolute deviations, or negative log-likelihood
%            without the data-only constant. Negative-binomial fits condition
%            on I0 and use observations 2:end, including bootstrap refits.
%   detail   struct: success, message, nActive (sub-epidemics active by the
%            end of the grid), activation (fifth output of
%            simulateSubepidemic), curve (fitted incidence).
%
%   A parameter vector is INVALID (detail.success = false, value = 1e10, the
%   legacy penalty) when the simulation fails, a wholly zero trajectory
%   contradicts a positive initial observation, or the score is nonfinite.
%   A zero expected count contributes zero for a zero count and invalidates
%   a count likelihood for a positive observation. Unlike the legacy
%   wrapper, a valid trajectory with a very large SSE is not penalized, so
%   the optimizer keeps a slope to follow from a poor start point.
%
%   The legacy wrappers are unchanged and still read their globals; the
%   fitting drivers no longer call them.
%
%   See also fitSubepidemicModel, simulateSubepidemic, subepidemicNegativeBinomialNLL

value = 1e10;
detail = struct('success',false,'message','','nActive',0,'activation',[],'curve',[]);
try
    n = context.npatches;
    if ~(isnumeric(z) && isreal(z) && numel(z)==4*n+2 && all(isfinite(z(:))))
        detail.message = 'Parameter vector has the wrong size or nonfinite values.';
        return
    end
    [rs1,ps1,as1,Ks1,alpha,d] = unpackSubepidemicParameters(z,n);
    [~,~,yfit,~,activation] = simulateSubepidemic(context.timevect,context.I0,n, ...
        context.onset_fixed,context.onset_thr,context.flag1,rs1,ps1,as1,Ks1, ...
        context.odeOptions);
    detail.activation = activation;
    detail.nActive = sum(activation.active);
    ydata = context.ydata(:);
    yfit = yfit(:);
    if numel(ydata)~=numel(yfit) || ~isreal(ydata) || any(~isfinite(ydata)) || ...
            ~isreal(yfit) || any(~isfinite(yfit) | yfit<0)
        detail.message = 'Expected finite data and matching finite, nonnegative incidence.';
        return
    end
    if ydata(1)>0 && all(yfit==0)
        detail.message = 'The fitted trajectory is identically zero despite a positive initial observation.';
        return
    end
    switch context.method1
        case 0
            v = sum((ydata-yfit).^2);
        case 1
            % A zero count contributes its mean, including at a zero mean.
            if any(ydata<0) || any(ydata>0 & yfit==0)
                detail.message = 'Invalid Poisson count or zero mean for a positive count.';
                return
            end
            positive = yfit>0;
            v = sum(yfit(positive)-ydata(positive).*log(yfit(positive)));
        case {3,4,5}
            v = subepidemicNegativeBinomialNLL(ydata(2:end),yfit(2:end),alpha,d,context.method1);
        case 6
            v = sum(abs(ydata-yfit));
        otherwise
            error('SubEpiPredict:InvalidMethod','method1 must be 0, 1, 3, 4, 5 or 6.');
    end
    if ~(isscalar(v) && isreal(v) && isfinite(v))
        detail.message = 'The objective is not a finite real number at this parameter vector.';
        return
    end
    value = v;
    detail.success = true;
    detail.curve = yfit;
catch ME
    value = 1e10;
    detail.success = false;
    detail.message = sprintf('%s: %s',ME.identifier,ME.message);
end
end
