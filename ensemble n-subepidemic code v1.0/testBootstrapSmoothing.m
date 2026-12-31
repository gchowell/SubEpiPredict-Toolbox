function testBootstrapSmoothing()
%TESTBOOTSTRAPSMOOTHING Compare actual refit objectives to direct calculations.
% Fixed GGM increments let MATLAB and Octave run the screen and bootstrap
% without an optimizer. Load Octave's statistics package for Poisson cases.
previous=pwd;
oldPath=path;
state=rng;
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
global flag1 timevect ydata I0 npatches onset_thr factor1 LBe UBe
global invasions timeinvasions Cinvasions
saved={method1,dist1,npatches_fixed,onset_fixed,smoothfactor1,calibrationperiod1, ...
    flag1,timevect,ydata,I0,npatches,onset_thr,factor1,LBe,UBe,invasions,timeinvasions,Cinvasions};
folder=tempname;
mkdir(folder);
cleanup=onCleanup(@() restore(previous,oldPath,state,folder,saved)); %#ok<NASGU>
addpath(fileparts(mfilename('fullpath')));
cd(folder);
mkdir output
fid=fopen('options_fit_settings.m','w');
assert(fid>=0);
fprintf(fid,'function U=options_fit_settings()\nload(''controls.mat'',''U'');\nend\n');
fclose(fid);
clear options_fit_settings
rehash

npatches_fixed=1;
onset_fixed=0;
y=[4;11;3;17;5;13;4;12;15;9;6;11];
calibrationperiod1=numel(y);
data=[(0:numel(y)-1)' y];
rows=1:numel(y);
% Leave the caller's stream active to compare the direct draw under rng(17).
U=struct('rngSeed',[],'rLB',10,'rUB',10,'pLB',0,'pUB',0,'useParallel',false);
% Columns are method, configured span, raw-count setting, effective span.
cases=[0 7 1 7; 6 7 1 7; 0 1 1 1; 6 1 1 1];
if exist('poissrnd','file')
    cases=[cases; 1 7 1 1; 1 7 0 7];
end
for j=1:size(cases,1)
    method1=cases(j,1);
    dist1=method1;
    smoothfactor1=cases(j,2);
    U.countLikelihoodOnRawData=logical(cases(j,3));
    save('controls.mat','U','-mat');
    [ranking,params]=fittingModifiedLogisticFunctionPatchABC( ...
        'smoothing.txt',data,1,rows,1,0,1,false);
    % Run one draw per case. No interval resampling or RandStream is needed.
    rng(17);
    [P,~,~,raw,fit,~,~,~,scale,~,info]=fittingModifiedLogisticFunctionPatchMultiple( ...
        ranking,params,data,1,rows,1,0,1,1,false);
    assert(info.success && ~info.usedFallback && isequal(P,full(params)));
    assert(raw(1)==y(1) && fit(1)==y(1) && all(abs(fit(2:end)-10)<1e-7));
    if method1==1
        assert(all(raw==round(raw)));
    else
        rng(17);
        assert(isequal(raw,AddPoissonError(cumsum(fit),1,dist1,scale)));
    end

    % Independent seven-point centered mean, shortened at both edges.
    target=raw;
    if cases(j,4)==7
        for i=rows
            target(i)=mean(raw(max(1,i-3):min(numel(y),i+3)));
        end
    end
    if method1==0
        expected=sum((target-fit).^2);
    elseif method1==6
        expected=sum(abs(target-fit));
    else
        expected=sum(fit-target.*log(fit));
    end
    assert(abs(info.fval-expected)<1e-9*max(1,abs(expected)), ...
        'Bootstrap target mismatch for method %d, span %d.',method1,smoothfactor1);
end
fprintf('Bootstrap smoothing passed for %d cases.\n',size(cases,1));
end

function restore(previous,oldPath,state,folder,saved)
global method1 dist1 npatches_fixed onset_fixed smoothfactor1 calibrationperiod1
global flag1 timevect ydata I0 npatches onset_thr factor1 LBe UBe
global invasions timeinvasions Cinvasions
[method1,dist1,npatches_fixed,onset_fixed,smoothfactor1,calibrationperiod1, ...
    flag1,timevect,ydata,I0,npatches,onset_thr,factor1,LBe,UBe,invasions,timeinvasions,Cinvasions]=deal(saved{:});
cd(previous);
clear options_fit_settings
path(oldPath);
rng(state);
rmdir(folder,'s');
end
