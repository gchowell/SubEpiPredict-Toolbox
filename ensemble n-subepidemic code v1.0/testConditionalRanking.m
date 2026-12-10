function testConditionalRanking()
% Regressions for conditional NB fitting and AICc under fixed bounds.
% In Octave, load the statistics package before running this function.
y = [10;2;18;4;16;2;18;5;15;5];
ctx = struct('timevect',(0:9)','ydata',y,'I0',y(1),'npatches',1, ...
    'onset_fixed',1,'onset_thr',0,'flag1',0,'method1',3,'odeOptions',subepidemicOdeOptions());
opt = optimset('TolX',1e-7,'Display','off');
allAlpha = fminbnd(@(a) nbReference(y,10,a,1),0.001,50,opt);
alpha = fminbnd(@(a) subepidemicObjective([10 0 1 20 a 0],ctx),0.001,50,opt);
assert(abs(allAlpha-4.19433)<2e-5 && abs(alpha-4.82287)<2e-5);

% Check the actual fitting objective and the completed likelihood for NB1,
% NB2 and NB-power. The fixed vector path of the toolbox fitter is also
% available on Octave without MATLAB's MultiStart.
for method=[3 4 5]
    ctx.method1=method;
    power=[1 2 1.4];
    d=power(method-2);
    z=[10 0 1 20 alpha d];
    [~,fval,info]=fitSubepidemicModel(ctx,z,z,z,false(size(z)));
    assert(info.success);
    adjust=subepidemicAICcAdjustment(method,y,ctx.I0);
    freeMask=[false false false false true method==5];
    [score,fitTerm,penalty,k,nEff]=getAICc(method,method,1,0,1,fval,10,1,adjust,freeMask);
    assert(abs(fitTerm-2*nbReference(y(2:end),10,alpha,d))<1e-7);
    assert(k==1+(method==5) && nEff==9 && abs(score-fitTerm-penalty)<1e-10);
end

% Refit a bootstrap curve from the package, holding its first count fixed.
ctx.method1=3;
rng(17);
boot=AddPoissonError(cumsum(repmat(10,10,1)),1,3,alpha,1);
assert(boot(1)==ctx.I0);
ctx.ydata=boot;
bootAlpha=fminbnd(@(a) subepidemicObjective([10 0 1 20 a 0],ctx),0.001,50,opt);
refAlpha=fminbnd(@(a) nbReference(boot(2:end),10,a,1),0.001,50,opt);
assert(abs(bootAlpha-refAlpha)<1e-4);

% Same 30-day window used in the review. Fit r and K separately for each
% kernel using the native optimizer and each kernel's toolbox objective.
input=fullfile(fileparts(mfilename('fullpath')),'input','cumulative-daily-coronavirus-deaths-USA-04-20-2020.txt');
c=load(input);
y=diff(c(end-30:end,52));
ctx.timevect=(0:29)';
ctx.ydata=y;
ctx.I0=y(1);
ctx.method1=0;
settings=subepidemicFitSettings();
settings.rLB=.01; settings.rUB=10; settings.pLB=1; settings.pUB=1;
scores=zeros(1,2); estimates=zeros(2,2);
flags=[3 1];
for i=1:2
    ctx.flag1=flags(i);
    [lb,ub]=subepidemicSearchSpace(1,y,ctx.flag1,0,settings);
    start=[0.25 35000];
    [offset,sse]=fminsearch(@(v) subepidemicObjective([start(1)*exp(v(1)) 1 1 start(2)*exp(v(2)) 0 0],ctx), ...
        [0 0],opt);
    estimates(i,:)=start.*exp(offset);
    [scores(i),~,penalty,k,nEff]=getAICc(0,0,1,ctx.flag1,1,sse,30,1,0,ub>lb);
    assert(k==3 && nEff==29 && abs(penalty-6.96)<1e-10);
end
assert(max(abs(log(estimates(1,:)./estimates(2,:))))<1e-6);
assert(abs(scores(1)-scores(2))<1e-7 && abs(scores(1)-456.59474)<2e-4);
fprintf('NB alpha (all, conditional): %.5f, %.5f. Logistic and fixed-p GLM AICc: %.6f, %.6f.\n', ...
    allAlpha,alpha,scores(1),scores(2));
end

function nll=nbReference(y,mu,alpha,d)
% Direct NB log PMF for the constant-mean fixture, including log(y!).
sz=mu^(2-d)/alpha;
nll=-sum(gammaln(y+sz)-gammaln(sz)-gammaln(y+1) ...
    +sz*log(sz/(sz+mu))+y*log(mu/(sz+mu)));
end
