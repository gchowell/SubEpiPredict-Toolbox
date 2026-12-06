function [code,rule] = ensembleWeightRule(value)
% Resolve a numeric ensemble weight code or a canonical rule name.
codes = [-1 1 2 3];
rules = {'equal','akaike','inverse_calibration_wis','softmax_calibration_wis'};
if ischar(value) || (isstring(value) && isscalar(value))
    index = find(strcmp(value,rules),1);
    if ~isempty(index)
        code = codes(index);
        rule = rules{index};
        return
    end
elseif isnumeric(value) && isscalar(value) && isreal(value)
    code = value;
    if code == 0, rule = 'akaike'; return; end
    index = find(code==codes,1);
    if ~isempty(index), rule = rules{index}; return; end
end
error('SubEpiPredict:EnsembleWeights','Choose equal, akaike, inverse_calibration_wis, softmax_calibration_wis or a valid weight code.');
end
