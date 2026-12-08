function testDoublingTimeCrossings()
% Exercise the same incidence cases as the Python first-crossing tests.
check([5 3 2],1,2);
check([5 5 0 0 10 1],1,[1;3]);
check([5 12],7,35/12);
check([1 8],1,[1/8;2/8;4/8]);
check([5 7 -5],1,5/7);
check([0 5 5],1,[]);
check([10 1 1 1],1,[]);
check([5],1,[]);
fprintf('Doubling-time first crossings passed.\n');
end

function check(inc,DT,expected)
[tds,~,~,durations] = getDoublingTimeCurve(inc,DT,0);
assert(numel(durations)==numel(expected));
if ~isempty(expected)
    assert(all(abs(durations(:)-expected(:))<1e-12));
    assert(all(abs(tds(2:end,1)-cumsum(expected(:)))<1e-12));
    assert(isequal(tds(2:end,2),inc(1)*2.^(1:numel(expected))'));
end
end
