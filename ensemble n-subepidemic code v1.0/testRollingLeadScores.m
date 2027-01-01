function testRollingLeadScores()
% A gap at lead 2 cannot remove an observed miss at lead 3.
% Run from the code folder in MATLAB or GNU Octave.
scores=zeros(0,10);
for origin=1:2
    y=[2;2;2];
    if origin==2, y=[2;NaN;10]; end
    data=[(0:4)' [2;2;y]];
    train=data(1:2,:);
    for model=0:1
        % A point distribution has WIS equal to absolute error.
        point=[2;2;repmat(6-4*model,3,1)];
        draws=repmat(point,1,5);
        [~,through,~,issued,wis]=computeWIS(train,data,draws,3);
        [~,~,~,~,~,~,mse,mae,coverage]=computeforecastperformance(train,data,point,draws,3);
        steps=pointCoverageAtLead(issued,y,point(3:5));
        if model==0, base=through(:,2); end
        keys=[repmat([origin model],3,1) (1:3)'];
        scores=[scores;keys mae(:,2) mse(:,2) coverage(:,2) through(:,2) base wis steps(:,2)]; %#ok<AGROW>
    end
end

% At lead 3 the model has WIS values 0 and 8, both baselines have WIS 4.
% Only the first origin has a complete prefix through lead 3.
[summary,names]=subepidemicRollingSummary(flipud(scores),3);
assert(isequal(names(14:16),{'dates_WIS_at_lead','dates_WIS_relative_at_lead','dates_coverage95_at_lead'}));
row=summary(summary(:,1)==1 & summary(:,2)==3,:);
assert(isequal(row([3 5 6 7]),[1 100 0 0]));
assert(all(abs(row(11:16)-[4 1 50 2 2 2])<1e-10));
assert(isequal(summary(summary(:,1)==1 & summary(:,2)==2,14:16),[1 1 1]));

% The lead still gets a summary when no date has a complete prefix.
gap=subepidemicRollingSummary(scores(scores(:,1)==2,:),3);
row=gap(gap(:,1)==1 & gap(:,2)==3,:);
assert(~any(gap(:,2)==2) && row(3)==0 && all(isnan(row(4:10))));
assert(all(abs(row(11:16)-[8 2 0 1 1 1])<1e-10));

% The lead ratio uses only matched origins, and coverage has its own count.
partial=scores;
partial(scores(:,1)==1 & scores(:,2)==0 & scores(:,3)==3,9)=NaN;
partial(scores(:,1)==2 & scores(:,2)==1 & scores(:,3)==3,10)=NaN;
paired=subepidemicRollingSummary(partial,3);
row=paired(paired(:,1)==1 & paired(:,2)==3,:);
assert(all(abs(row(11:16)-[4 2 100 2 1 1])<1e-10));

% Historical matrices with cumulative scores only retain their old layout.
full=scores(scores(:,1)==1,:);
legacy=subepidemicRollingSummary(full(:,1:8),3);
direct=subepidemicRollingSummary(full,3);
previous=direct(:,1:13);
assert(isequal(isnan(legacy),isnan(previous)));
valid=isfinite(previous);
assert(all(abs(legacy(valid)-previous(valid))<1e-10));
assert(isequal(size(subepidemicRollingSummary(zeros(0,10),3)),[0 16]));

disp('Rolling lead score checks passed.');
end
