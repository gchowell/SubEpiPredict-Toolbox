function [used,placeholder] = subepidemicParameterMask(npatches,flag1,method1)
%SUBEPIDEMICPARAMETERMASK Parameters present in the growth model and likelihood.
%   Layout [r, p, a, K, alpha, d]. A fixed, applicable parameter still has
%   used=true. Intersect with UB>LB to obtain the estimated coordinates.
%   Absent columns retain finite placeholders for storage and simulation.
%   Applicable entries have no placeholder (NaN).
validateattributes(npatches,{'numeric'},{'real','finite','integer','positive','scalar'});
npatches=full(double(npatches));
if ~(isnumeric(flag1) && isscalar(flag1) && any(flag1==0:5))
    error('SubEpiPredict:InvalidModelFlag','flag1 must be an integer from 0 to 5.');
end
if ~(isnumeric(method1) && isscalar(method1) && any(method1==0:6))
    error('SubEpiPredict:InvalidMethod','method1 must be an integer from 0 to 6.');
end
growth = [true, ismember(flag1,[0 1 2]), ismember(flag1,[2 4]), flag1~=0];
used = [repelem(growth,npatches), ismember(method1,[3 4 5]), method1==5];
if nargout>1
    placeholder = [repelem([NaN,1,1,20],npatches), 0, 0];
    placeholder(used) = NaN;
end
end
