function [totinc,patchIncidence,x]=subepidemicIncidence(x,onset_fixed)
%SUBEPIDEMICINCIDENCE Convert a full raw ODE trajectory to interval incidence.
%   X must begin at the calibration initial time and contain the raw states
%   returned by the ODE solver, not an already seed-corrected cumulative curve
%   or a forecast-only tail. Columns are patches; rows are observation times.
%   Later rows are interval increments (not instantaneous derivatives).
%   Only the first row is corrected for the artificial one-case seeds in
%   asynchronous patches 2..n. Synchronous models have no artificial seeds.
%   Sum(PATCHINCIDENCE,2) is TOTINC at every row, including the first.
%   With initializeSubepidemicState, TOTINC(1) equals I0 up to roundoff.
%   The optional third output is the cumulative state after correcting
%   numerical dips. A material decrease in any patch is invalid.

if ~(isnumeric(x) && ismatrix(x) && ~isempty(x))
    error('SubEpiPredict:InvalidTrajectory','x must be a nonempty numeric matrix.');
end
if ~((isnumeric(onset_fixed) || islogical(onset_fixed)) && ...
        isreal(onset_fixed) && isscalar(onset_fixed) && ...
        (onset_fixed==0 || onset_fixed==1))
    error('SubEpiPredict:InvalidOnsetMode','onset_fixed must be 0 (asynchronous) or 1 (synchronous).');
end

if ~isreal(x) || any(~isfinite(x(:))) || any(x(:)<0)
    error('SubEpiPredict:InvalidTrajectory','Cumulative states must be real, finite and nonnegative.');
end
% Test each patch against its own running maximum at the default solver
% tolerances. A rebound from a tiny dip must not create extra cases.
x=double(x);
peak=cummax(x,1);
if any(peak(:)-x(:) > 1e-10 + 1e-8*peak(:))
    error('SubEpiPredict:InvalidTrajectory','A cumulative patch trajectory decreases beyond solver tolerance.');
end
x=peak;
patchIncidence=[x(1,:);diff(x,1,1)];
if onset_fixed==0
    patchIncidence(1,2:end)=patchIncidence(1,2:end)-1;
end
totinc=sum(patchIncidence,2);
if any(patchIncidence(1,:)<0) || any(~isfinite(totinc))
    error('SubEpiPredict:InvalidTrajectory','Seed-corrected incidence must be finite and nonnegative.');
end
end
