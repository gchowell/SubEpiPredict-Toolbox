function testAICcLabels()
% Common fixture with 20 informative observations and two fitted growth parameters.
for method = [0 1 3 4 5 6]
    adjust=3*ismember(method,[1 2 3 4 5]);
    [score,first,second,k]=getAICc(method, method, 1, 3, 1, 40, 21, 0, adjust);
    expectedK=2+ismember(method,[0 3 4 6])+2*(method==5);
    penalty=2*expectedK+2*expectedK*(expectedK+1)/(20-expectedK-1);
    fit=86;
    if method==0, fit=20*(log(2)+log(2*pi)+1); end
    if method==6, fit=40*(log(4)+1); end
    assert(k==expectedK && abs(score-fit-penalty)<1e-10);
    T=subepidemicRankingTable([1 score 1],[first second]);
    field='neg2_log_likelihood';
    if method==2, field='twice_adjusted_pearson_chi2'; end
    assert(abs(T.(field)-fit)<1e-10 && abs(T.complexity_penalty-penalty)<1e-10);
end
end
