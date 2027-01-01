function [ranks,params,parts,coarseRMSES,profile,profileColumns,summary,summaryColumns]= ...
    subepidemicRefineThresholds(ranks,params,parts,coarseTrials,ctx,settings)
%SUBEPIDEMICREFINETHRESHOLDS Refine asynchronous AICc minima after the screen.
% Each minimum keeps at most one ranking slot. The tested thresholds, including
% rejected probes, are diagnostics only. Ranks, parameters and score components
% remain paired, in their original order, for the caller to sort together.
%
% Profile round 0 is the parent. A failed or partially active probe has a
% missing AICc and lastOnset. The selected row marks the winning point in each
% bracket, not necessarily the overall winner. Summary stopCode is 1 when both
% tolerances are met, 2 at the round limit and 3 if no new midpoint exists.
% Thresholds and activation times are distinct. lastOnset is the latest
% activation on the observation time axis. A profile is not a confidence set.
%
% See also fittingModifiedLogisticFunctionPatchABC, subepidemicFitSettings

profileColumns={'nCandidate','parentThreshold','round','onset_thr','AICc', ...
    'lastOnset','success','nActive','selected'};
summaryColumns={'nCandidate','parentThreshold','threshold','coarseAICc', ...
    'AICc','rounds','stopCode'};
profile=zeros(0,numel(profileColumns));
summary=zeros(0,numel(summaryColumns));
coarseRMSES=sortrows(full(ranks),[3 1]);
if ~settings.adaptiveThreshold || ctx.onset_fixed~=0
    return
end

% Keep original neighbors immutable while replacing individual ranking rows.
coarse=full(ranks);
coarseP=full(params);
% Probes reuse accepted fits and the original seed. Disable random retries to
% keep the bootstrap random stream independent of how many probes run.
settings.fitMaxAttempts=1;
adjust=subepidemicAICcAdjustment(ctx.method1,ctx.ydata,ctx.I0);
counts=unique(coarse(coarse(:,1)>1,1));
for n=counts(:).'
    ctx.npatches=n;
    [lb,ub,isLog,z0]=subepidemicSearchSpace(n,ctx.data,ctx.flag1,ctx.method1,settings);
    cutoff=ctx.I0;
    if n>2, cutoff=min(ctx.I0,1); end
    % Unsuccessful and partially active trials are bracket boundaries too.
    q=unique(coarseTrials(coarseTrials(:,1)==n,2));
    q=q(isfinite(q) & (q==0 | q>cutoff));
    if isempty(q), continue; end
    score=inf(size(q));
    idx=zeros(size(q));
    for row=find(coarse(:,1)==n & isfinite(coarse(:,3))).'
        k=find(q==coarse(row,2),1);
        if ~isempty(k) && coarse(row,3)<score(k)
            idx(k)=row;
            score(k)=coarse(row,3);
        end
    end
    local=find(isfinite(score) & score<[Inf;score(1:end-1)] ...
        & score<=[score(2:end);Inf]);
    [~,order]=sortrows([score(local) q(local)],[1 2]);
    for k=local(order(1:min(end,settings.refineMaxMinima))).'
        owner=idx(k);
        % A missing endpoint has no parameter vector for a warm start.
        lo=boundary(0,[]);
        hi=boundary(max(q(k),ctx.upper),[]);
        if k>1, lo=endpoint(k-1,q,idx,coarseP,numel(z0)); end
        if k<numel(q), hi=endpoint(k+1,q,idx,coarseP,numel(z0)); end
        best=endpoint(k,q,idx,coarseP,numel(z0));
        best.score=score(k);
        best.parts=parts(owner,:);
        ctx.onset_thr=best.q;
        [~,detail]=subepidemicObjective(best.p,ctx);
        if ~detail.success || detail.nActive~=n
            error('SubEpiPredict:RefinementParentMismatch', ...
                'Could not reconstruct the fully active %d-component parent at %g.',n,best.q);
        end
        best.onset=max(detail.activation.time);
        profile(end+1,:)=[n q(k) 0 best.q best.score best.onset 1 n 0]; %#ok<AGROW>
        best.row=size(profile,1);
        stopCode=2;
        rounds=0;
        for step=1:settings.refineMaxRounds
            left=midpoint(lo.q,best.q,cutoff);
            right=midpoint(best.q,hi.q,cutoff);
            probes=[left right];
            probes=probes(isfinite(probes));
            if isempty(probes)
                stopCode=3;
                break
            end
            rounds=step;
            starts=unique([best.p;lo.p;hi.p;z0],'rows','stable');
            old=best;
            nextLo=lo;
            nextHi=hi;
            onsetShift=0;
            for threshold=probes
                ctx.onset_thr=threshold;
                probe=boundary(threshold,[]);
                [p,fval,info]=fitSubepidemicModel(ctx,z0,lb,ub,isLog,starts,0,settings);
                active=NaN;
                if info.success, active=info.nActive; end
                if active==n
                    [aic,fitTerm,penalty]=getAICc(ctx.method1,ctx.dist1,n,ctx.flag1,1, ...
                        fval,numel(ctx.ydata),0,adjust,ub>lb);
                    if isfinite(aic)
                        probe.score=aic;
                        probe.parts=[fitTerm penalty];
                        probe.p=subepidemicOrderLabels(p,n,0,threshold,ctx.I0,lb,ub);
                        probe.onset=info.lastOnset;
                    end
                end
                profile(end+1,:)=[n q(k) step threshold probe.score probe.onset ...
                    double(info.success) active 0]; %#ok<AGROW>
                probe.row=size(profile,1);
                if isempty(probe.p)
                    onsetShift=Inf; % invalid probes cannot certify convergence
                else
                    onsetShift=max(onsetShift,abs(probe.onset-old.onset));
                    if probe.score<best.score, best=probe; end
                end
                if threshold<old.q
                    nextLo=probe;
                else
                    nextHi=probe;
                end
            end
            % Keep the tested neighbors immediately around the winning point.
            if best.q<old.q
                hi=old;
            elseif best.q>old.q
                lo=old;
            else
                lo=nextLo;
                hi=nextHi;
            end
            if old.score-best.score<=settings.refineAICcTol && onsetShift<=settings.refineOnsetTol
                stopCode=1;
                break
            end
        end
        profile(best.row,9)=1;
        summary(end+1,:)=[n q(k) best.q score(k) best.score rounds stopCode]; %#ok<AGROW>
        if best.score<score(k)
            ranks(owner,:)=[n best.q best.score];
            params(owner,1:numel(z0))=best.p;
            parts(owner,:)=best.parts;
        end
    end
end
end

function b=boundary(q,p)
b=struct('q',q,'p',p,'score',NaN,'onset',NaN,'parts',[],'row',0);
end

function b=endpoint(k,q,idx,params,width)
b=boundary(q(k),[]);
if idx(k)>0, b.p=params(idx(k),1:width); end
end

function mid=midpoint(a,b,cutoff)
% Zero represents all thresholds already met at time zero. When the ordinary
% midpoint belongs to this class, bisect the remaining positive range.
mid=a+(b-a)/2;
if mid<=cutoff, mid=cutoff+(b-cutoff)/2; end
if ~(mid>a && mid<b && mid>cutoff), mid=NaN; end
end
