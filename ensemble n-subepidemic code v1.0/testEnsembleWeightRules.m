function testEnsembleWeightRules()
% Matched three-member fixture with distinct scores and unequal draw counts.
aicc = [2;6;4];
getWeights = @(code,wis) subepidemicEnsembleWeights(code,aicc,wis,[99 98 1]);
wis = [1;2;4];
soft = exp(-wis/2);
expected = [[4;2;1]/7 soft/sum(soft)];
rules = {'inverse_calibration_wis','softmax_calibration_wis'};
curves = {[1 1],10,[20 20 20]};
expectedQuantiles = [5.140000000000003 5.467098151155807];
for k=1:2
    w = getWeights(rules{k},wis);
    w = w(:);
    assert(max(abs(w-expected(:,k)))<1e-14);
    scaled = getWeights(k+1,wis*100);
    assert(max(abs(w-scaled(:)))<1e-14);
    actual = subepidemicWeightedQuantile([curves{:}],0.56,[w(1)/2 w(1)/2 w(2) repmat(w(3)/3,1,3)]);
    assert(abs(actual-expectedQuantiles(k))<1e-12);
    file = [tempname '.csv'];
    clean = onCleanup(@() delete(file));
    writeEnsembleWeights(file,{'first','second','third'},k+1,w,aicc,wis);
    fid = fopen(file,'rt');
    rows = textscan(fid,'%s%f%s%f%f%f','Delimiter',',','HeaderLines',1);
    fclose(fid);
    assert(all(strcmp(rows{3},rules{k})) && max(abs(rows{4}-expected(:,k)))<1e-14);
    clear clean
end
assert(max(abs(getWeights('equal',wis)-1/3))<1e-14);
assert(isequal(getWeights('akaike',wis),getWeights(1,wis)));
assert(max(abs(getWeights(3,wis*0+4)-1/3))<1e-14);
failed = false;
try, getWeights(3,[NaN;1;2]); catch, failed=true; end
assert(failed);
end
