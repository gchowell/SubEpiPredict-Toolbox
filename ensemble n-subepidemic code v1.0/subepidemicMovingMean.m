function y=subepidemicMovingMean(x,span)
%SUBEPIDEMICMOVINGMEAN Use MATLAB's existing moving mean or its Octave equivalent.
% This helper is for the screen's finite input column, with truncated edges.
if ~exist('OCTAVE_VERSION','builtin')
    y=smoothdata(x,'movmean',span);
elseif span==1
    y=x;
else
    % Octave movmean rejects a window wider than the data. Handle shortened
    % windows directly, including MATLAB's left bias for even window lengths.
    y=zeros(size(x));
    for j=1:numel(x)
        y(j)=mean(x(max(1,j-floor(span/2)):min(numel(x),j+ceil(span/2)-1)));
    end
end
end
