function [tds,C0data,curve2,doublingtimes] = getDoublingTimeCurve(curve,DT,print1)
% Successive first crossings of 2*C0, 4*C0, ... on the cumulative incidence curve.
% DT is the time between observations. Interpolate between observed counts.
% A nonpositive starting count has no defined relative doubling.
if nargin < 3, print1 = 0; end
tds = [];
C0data = [];
curve2 = [];
doublingtimes = [];
if numel(curve) <= 1, return; end

cumulative = cumsum(curve(:));
times = (0:numel(curve)-1)' * DT;
C0data = cumulative(1);
tds = [0 C0data];
target = C0data;
if C0data > 0
    for k = 1:30
        target = 2 * target;
        if ~isfinite(target), break; end
        right = find(cumulative >= target,1,'first');
        if isempty(right), break; end
        left = right - 1;
        fraction = (target - cumulative(left)) / (cumulative(right) - cumulative(left));
        tds(end+1,:) = [times(left) + fraction * DT, target];
    end
end

doublingtimes = diff(tds(:,1));
if ~isempty(doublingtimes)
    days = (0:times(end))';
    curve2 = [days interp1(times,cumulative,days,'linear')];
end
if print1
    subplot(1,2,1)
    plot(times,cumulative,'-')
    xlabel('Time')
    ylabel('Cumulative cases')
    subplot(1,2,2)
    plot(tds(:,2),[0; doublingtimes(:)],'ro--')
    ylabel('Doubling time')
    xlabel('Doubling cumulative incidence')
end
end
