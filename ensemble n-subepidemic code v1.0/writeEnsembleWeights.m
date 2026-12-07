function writeEnsembleWeights(path,members,code,weights,aicc,calibrationWIS)
% Record the weights in the order used by the pool.
[~,rule] = ensembleWeightRule(code);
fid = fopen(path,'wt');
if fid < 0, error('writeEnsembleWeights:open','Could not open %s',path); end
closeFile = onCleanup(@() fclose(fid));
fprintf(fid,'member,weight_code,weight_rule,weight,aicc,calibration_wis\n');
for k=1:numel(weights)
    if isnumeric(members), name = num2str(members(k)); else, name = char(members{k}); end
    fprintf(fid,'"%s",%d,%s,%.17g,%.17g,%.17g\n',strrep(name,'"','""'), ...
        code,rule,weights(k),full(aicc(k)),calibrationWIS(k));
end
end
