function testIssuedWIS()
% Run testIssuedWIS from the toolbox code folder in MATLAB.
data = [0 0; 1 0; 2 1];
draws = [-3 -2 -1 0 1; -3 -2 -1 0 1; 0 0 0 0 0];
[~,issued,levels] = computeQuantiles(data(1,:),draws,2);
[calibration,through,~,scored,atLead] = computeWIS(data(1,:),data,draws,2);
assert(isequal(issued,scored) && issued(1,12)==0);
% Independent check using central interval scores and the issued median.
y = data(2:3,2);
alpha = 2*levels(1:11);
lower = issued(:,1:11);
upper = issued(:,23:-1:13);
intervals = upper-lower + (2./alpha).*(max(lower-y,0) + max(y-upper,0));
oracle = (0.5*abs(y-issued(:,12)) + sum((alpha/2).*intervals,2))/11.5;
assert(max(abs(oracle-[0.04;1]))<1e-12);
assert(abs(calibration-0.04)<1e-12);
assert(max(abs(atLead-oracle))<1e-12);
assert(max(abs(through(:,2)-[0.04;0.52]))<1e-12);
T = table((1:2)','VariableNames',{'horizon'});
pointErrors = [0;1]; coverage = [100;0];
T = addLeadScoreColumns(T,[pointErrors pointErrors coverage atLead], ...
    [[0;0.5] [0;0.5] [100;50] through(:,2)]);
assert(max(abs(T.WIS_at_lead-[0.04;1]))<1e-12);
assert(max(abs(T.WIS_through_lead-[0.04;0.52]))<1e-12);
assert(isequal(T.coverage95_pct_at_lead,[100;0]) && isequal(T.coverage95_pct_through_lead,[100;50]));
weights = [0.4 0.2 0.2 0.1 0.1];
weightedDraws = repmat([-4 -2 -1 3 8],2,1);
[~,issued,levels] = computeQuantiles(data(1,:),weightedDraws,1,weights);
[~,score] = computeWIS(data(1,:),data(1:2,:),weightedDraws,1,weights);
assert(issued(1,12)==0 && issued(1,end)>0);
assert(abs(score(1,2)-2*mean((1-levels).*issued))<1e-12);
crossing = repmat([-4 -2 -1 3 8],2,1);
[~,issued,levels] = computeQuantiles(data(1,:),crossing,1);
[~,score] = computeWIS(data(1,:),data(1:2,:),crossing,1);
assert(abs(issued(abs(levels-0.6)<1e-12)-1)<1e-12);
assert(abs(score(1,2)-2*mean((1-levels).*issued))<1e-12);
end
