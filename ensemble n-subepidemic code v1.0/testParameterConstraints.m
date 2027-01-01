function testParameterConstraints()
%TESTPARAMETERCONSTRAINTS Protect named growth bounds and omit unused parameters.
% Fixed rates keep the full screen and refit check usable in GNU Octave.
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
% Isolate the search from any personal options file on the MATLAB path.
fid=fopen('options_fit_settings.m','w');
assert(fid>=0);
fprintf(fid,'function U=options_fit_settings()\nload(''controls.mat'',''U'');\nend\n');
fclose(fid);
U=struct();
save('controls.mat','U','-mat');
clear options_fit_settings
rehash

% Every kernel with all override blocks supplied. Applicable block bounds
% are retained. Unused coordinates are pinned even in generated starts.
y=[2;5;4;6;5;6;4;5;6;4;6;4;5];
settings=subepidemicFitSettings();
settings.pLB=.2; settings.pUB=.8;
settings.aLB=.3; settings.aUB=2;
settings.KLB=10; settings.KUB=1000;
growth=logical([1 1 0 0; 1 1 0 1; 1 1 1 1; 1 0 0 1; 1 0 1 1; 1 0 0 1]);
for flag=0:5
    for method=[0 1 3 4 5 6]
        [used,placeholder]=subepidemicParameterMask(2,flag,method);
        expected=[repelem(growth(flag+1,:),2), ismember(method,[3 4 5]), method==5];
        assert(isequal(used,expected));
        [lb,ub,logScale,seed]=subepidemicSearchSpace(2,y,flag,method,settings,1);
        assert(isequal(ub>lb,expected) && isequal(seed(~used),placeholder(~used)));
        assert(all(~logScale(~used)));
        map=subepidemicUnitMap('make',struct('z0',seed,'LB',lb,'UB',ub,'isLog',logScale));
        starts=subepidemicStartPoints(map,2,1);
        assert(isequal(starts(:,~used),repmat(placeholder(~used),size(starts,1),1)));
        assert(get_nparams(method,method,2,flag,1,1,ub>lb)==nnz(expected)+ismember(method,[0 6]));
    end
end

% Only a group with the same activation, state and bounds may be sorted.
p=[4 1 .8 .7 1 1 80 90 0 0];
lo=[.01 .01 0 0 1 1 10 10 0 0];
hi=[5 5 1 1 1 1 100 100 0 0];
[q,group,changed]=subepidemicOrderLabels(p,2,1,0,2,lo,hi);
assert(isequal(group,1:2) && changed && isequal(q,[1 4 .7 .8 1 1 90 80 0 0]));
% Even an overlapping box must preserve the two named slots.
different=hi; different(8)=110;
[q,group,changed]=subepidemicOrderLabels(p,2,1,0,2,lo,different);
assert(isempty(group) && ~changed && isequal(q,p));
lo(1)=4; hi(1:2)=[4 3];
assert(isequal(p,subepidemicOrderLabels(p,2,0,0,1,lo,hi)));

% The solver also masks arbitrary boxes passed directly by a caller.
ctx=struct('npatches',1,'flag1',0,'method1',0,'onset_fixed',1,'onset_thr',0, ...
    'I0',y(1),'timevect',(0:numel(y)-1)','ydata',y,'odeOptions',subepidemicOdeOptions());
z=[4 0 1 20 0 0];
[q,~,info]=fitSubepidemicModel(ctx,z,z,[4 0 6 1000 1 1],false(size(z)));
assert(info.success && info.nFree==0 && isequal(q,z));

% Force synchronous, oppositely ordered rates through the production drivers.
U=struct('rLB',[4 1],'rUB',[4 1],'pLB',0,'pUB',0,'KLB',10,'KUB',1000, ...
    'aLB',0,'aUB',9,'enhancedStarts',2,'useParallel',false);
save('controls.mat','U','-mat');
method1=0; dist1=0; npatches_fixed=2; onset_fixed=1;
smoothfactor1=1; calibrationperiod1=numel(y);
data=[ctx.timevect y];
rows=1:numel(y);
[ranking,params]=fittingModifiedLogisticFunctionPatchABC('bounds.txt',data,1,rows,3,0,1,false);
assert(ranking(1,1)==2 && isequal(full(params(1,1:2)),[4 1]));
[P,~,~,~,~,~,P0,~,~,~,diag]=fittingModifiedLogisticFunctionPatchMultiple( ...
    ranking,params,data,1,rows,3,0,1,1,false);
assert(isequal(P,repmat(P0,3,1)) && isequal(P0,[4 1 0 0 1 1 20 20 0 0]));
assert(isequal(diag.parameterMask,logical([1 1 1 1 0 0 0 0 0 0])));
assert(isequal(diag.identifiability.name(:),{'r_1';'r_2';'p_1';'p_2'}));
assert(all(diag.identifiability.fixed) && isempty(diag.notIdentified));
% Exercise the original fixed/free regression under native MATLAB MultiStart.
if ~exist('OCTAVE_VERSION','builtin') && exist('MultiStart','class')==8
    U.rLB=[4 .01]; U.rUB=[4 3];
    save('controls.mat','U','-mat');
    [ranking,params]=fittingModifiedLogisticFunctionPatchABC('bounds.txt',data,1,rows,5,0,1,false);
    assert(ranking(1,1)==2 && params(1,1)==4 && abs(params(1,2)-1)<1e-3);
    [P,~,~,~,~,~,~,~,~,~,diag]=fittingModifiedLogisticFunctionPatchMultiple( ...
        ranking,params,data,1,rows,5,0,1,1,false);
    assert(all(P(:,1)==4 & P(:,2)>=.01 & P(:,2)<=3));
    assert(isequal(diag.identifiability.fixed(:),logical([1;0;1;1])));
end
fprintf('PASS Component labels, parameter masks, AICc and bootstrap diagnostics.\n');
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
