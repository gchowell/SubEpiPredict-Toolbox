function testSubepidemicReproducibility()
% Test the production search and random streams without an optimizer.
saved=rng;
guard=onCleanup(@() rng(saved)); %#ok<NASGU>
sig=subepidemicFitSignature(); assert(strcmp(sig.fitRevision,'m13'));
% The first observation is fixed. Skip any remaining mean below 0.5.
y=[8;1;4;8;10]; mu=[8;.1;1;4;10];
[scale,info]=rankedBootstrapDispersion(y,mu,2);
assert(strcmp(info.method,'pearson') && info.nUsed==3 && info.dof==2);
assert(scale==6.5 && ~info.poissonFallback && info.excludedSmallMean==1);
[scale,info]=rankedBootstrapDispersion(y,mu,4);
assert(scale==1 && info.poissonFallback && isnan(info.phi));
[scale,info]=rankedBootstrapDispersion(y,y,1);
assert(scale==1 && info.poissonFallback && info.phi==0);
[scale,info]=rankedBootstrapDispersion((1:8)',(1:8)',1,'legacy');
assert(strcmp(info.method,'legacy') && abs(scale-7/6)<1e-12);
clear y
% Inserting fixed coordinates, including a zero, must leave both kinds
% of perturbation and all subsequent random draws unchanged.
compact=struct('z0',[0 2],'LB',[-1 0],'UB',[1 6],'isLog',false(1,2));
padded=struct('z0',[1 0 0 2],'LB',[1 -1 0 0],'UB',[1 1 0 6],'isLog',false(1,4));
a=subepidemicUnitMap('make',compact);
b=subepidemicUnitMap('make',padded);
for n=[0 1 3]
    rng(1307,'twister');
    A=subepidemicStartPoints(a,n,1);
    u=randn(1,8);
    rng(1307,'twister');
    B=subepidemicStartPoints(b,n,1);
    assert(isequal(A,B(:,[2 4])) && isequal(u,randn(1,8)));
    assert(size(A,1)==n+2 && all(B(:,1)==1) && all(B(:,3)==0));
end
% Bootstrap data, refit starts and forecast draws are indexed by rank
% and replicate. Reordering requests must leave every sample intact.
draw=@subepidemicRandomDraw;
state=rng;
for j=3:-1:1
    y(:,j)=draw(1307,'bootstrap',1,j,@randn,12,1); %#ok<AGROW>
end
for j=1:3
    draw(1307,'refit',1,j,@randn,12*j,1);
    assert(isequal(y(:,j),draw(1307,'bootstrap',1,j,@randn,12,1)));
end
assert(~isequal(y(:,1),y(:,2)));
for stage={'refit','forecast'}
    assert(~isequal(y(:,1),draw(1307,stage{1},1,1,@randn,12,1)));
end
assert(~isequal(y(:,1),draw(1307,'bootstrap',2,1,@randn,12,1)));
assert(~isequal(y(:,1),draw(1308,'bootstrap',1,1,@randn,12,1)));
assert(isequal(rng,state));
% Empty seeds continue drawing from the caller's generator.
reference=rand(3,2); rng(state);
assert(isequal(reference,draw([],'bootstrap',1,1,@rand,3,2)));
% All six growth laws, including the data-based Gompertz guess.
data=[2;4;7;15;22;14;7;3];
S=subepidemicFitSettings();

for flag=0:5
    [lo,hi,~,z]=subepidemicSearchSpace(1,data,flag,5,S,0);
    rate=0.1;
    if flag==5, rate=1-data(1)/sum(data); end
    assert(abs(z(1)-rate)<1e-12 && z(2)==min(1,0.9+double(flag>=3)));
    assert(all(z>=lo & z<=hi) && z(3)==1);
    if flag>0, assert(z(4)==sum(data)); end
end
fprintf('PASS Subepidemic starts and independent random streams.\n');
end
