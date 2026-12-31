function [fvalAdjust,info] = subepidemicAICcAdjustment(method1,ydata,firstFitted,alpha,d)
%SUBEPIDEMICAICCADJUSTMENT Complete the fitting objective to the likelihood AICc needs.
%   [fvalAdjust,info] = subepidemicAICcAdjustment(method1,ydata,firstFitted,alpha,d)
%
%   method1      estimation method (0, 1, 3, 4, 5 or 6)
%   ydata        the series the objective was fitted to (subepidemicFitSeries.m):
%                the raw counts for the count likelihoods, the moving average
%                for least squares and absolute deviations
%   firstFitted  first value of the fitted curve. The model starts at the
%                first observation, so this is I0 for every parameter vector
%                (subepidemicIncidence.m).
%   alpha, d     accepted for compatibility with earlier callers.
%
%   Poisson and negative-binomial AICc restore sum(log(y!)) on rows 2:end,
%   using floor(y) for fractional observations under the toolbox convention.
%   For methods 0, 1 and 6, subtract the first point included by the
%   fitting objective. The negative-binomial objective already conditions
%   on the first observation, so its firstPointTerm is zero.
%
%   info contains logFactorialTerm, firstPointTerm and nInformative.
%   See also getAICc, subepidemicObjective

if ~(isnumeric(method1) && isreal(method1) && isscalar(method1) && any(method1==[0 1 3 4 5 6]))
    error('SubEpiPredict:AICcAdjustment','method1 must be 0, 1, 3, 4, 5 or 6.');
end
if ~(isnumeric(ydata) && isreal(ydata) && isvector(ydata) && ~isempty(ydata) && all(isfinite(ydata(:))))
    error('SubEpiPredict:AICcAdjustment','ydata must be a nonempty finite real vector.');
end
if ~(isnumeric(firstFitted) && isreal(firstFitted) && isscalar(firstFitted) && isfinite(firstFitted) && firstFitted>=0)
    error('SubEpiPredict:AICcAdjustment','firstFitted must be finite and nonnegative.');
end

y=double(full(ydata(:)));
y1=y(1);
f1=double(full(firstFitted));

logFactorialTerm=0;
if any(method1==[1 3 4 5])
    logFactorialTerm=sum(gammaln(max(floor(y(2:end)),0)+1));
end

switch method1
    case 0
        firstPointTerm=(y1-f1)^2;
    case 6
        firstPointTerm=abs(y1-f1);
    case 1
        if y1==0
            firstPointTerm=f1; % includes y1=f1=0
        elseif f1==0 || y1<0
            error('SubEpiPredict:AICcAdjustment','Invalid first Poisson count or zero mean for a positive count.');
        else
            firstPointTerm=f1-y1*log(f1);
        end
    otherwise
        firstPointTerm=0; % the NB objective already starts at row 2
end
if ~(isreal(firstPointTerm) && isfinite(firstPointTerm))
    error('SubEpiPredict:AICcAdjustment', ...
        ['The term of the first point is not a finite real number (method1 = %d, first value %g, ', ...
         'first fitted value %g).'],method1,y1,f1);
end

fvalAdjust=logFactorialTerm-firstPointTerm;
info=struct('logFactorialTerm',logFactorialTerm,'firstPointTerm',firstPointTerm, ...
    'nInformative',numel(y)-1);
end
