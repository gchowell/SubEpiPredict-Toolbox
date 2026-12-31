function [t,x,totinc,patchIncidence,activation]=simulateSubepidemic(timevect,I0,npatches,onset_fixed,onset_thr,flag1,rs1,ps1,as1,Ks1,odeOptions)
%SIMULATESUBEPIDEMIC Shared event-driven simulation for fit and forecast paths.
%   Initial states and incidence conventions are unchanged from the initial-
%   condition patch. Every integration segment uses a fixed, explicit active
%   mask. At the first upward threshold crossing, activate the corresponding
%   patch(es) OUTSIDE the derivative and restart from the event state.
%
%   Returns exactly TIMEVECT(:), including for a two-point grid. Event times
%   are not inserted into the incidence grid. States remain continuous across
%   events; no seeds are added or removed at an activation. The full requested
%   grid must start at the calibration initial time (not a forecast-only tail).
%
%   Optional odeOptions sets ode15s tolerances and step controls; when it is
%   omitted or empty, subepidemicOdeOptions() is used (RelTol 1e-8, AbsTol
%   1e-10), so fits, forecasts and plots share one setting. Events is
%   reserved for activation; nonempty custom Events, Mass, Jacobian, and
%   Vectorized='on' are rejected rather than silently misapplied to a changing
%   activation mask. The default solver remains ode15s. On Octave builds
%   without SUNDIALS IDA support, ode45 runs with the same options and
%   emits a one-time warning. This explicit solver is intended for
%   nonstiff diagnostic fixtures.
%
%   Optional fifth output ACTIVATION contains:
%     active           final logical activation mask;
%     time             initial time for initially active patches, crossing
%                      time for triggered patches, NaN for never activated;
%     predecessorCount predecessor state at triggering, otherwise NaN;
%     initialActive    mask BEFORE threshold-at-start processing;
%     nSegments        number of smooth-segment integration calls.
%
%   Compatibility: legacy globals invasions, timeinvasions, Cinvasions are
%   output-only summaries, published AFTER a successful solve. They are never
%   read by the derivative, events, or integration control. Initially active
%   and never-active entries retain legacy zero times/counts in those globals;
%   use ACTIVATION to distinguish them. On entry globals are cleared, so a
%   failed call cannot leave a previous successful activation summary behind.
%   The surrounding optimizer still has other globals; this is not a claim
%   that the whole toolbox is thread-safe.
%
%   See also initializeSubepidemicState, modifiedLogisticGrowthPatch,
%            subepidemicActivationEvents, subepidemicIncidence

global invasions timeinvasions Cinvasions
invasions=[]; timeinvasions=[]; Cinvasions=[];

if nargin<11 || isempty(odeOptions)
    % Revision 2026-11: one shared setting instead of the odeset defaults
    % (RelTol 1e-3, AbsTol 1e-6). See subepidemicOdeOptions.m.
    odeOptions=subepidemicOdeOptions();
end
[IC,active0,legacyTimes,legacyCounts]= ...
    initializeSubepidemicState(I0,npatches,onset_fixed);
if ~(isnumeric(timevect) && isreal(timevect) && isvector(timevect) && ...
        ~isempty(timevect) && all(isfinite(timevect(:))) && ...
        all(diff(timevect(:))>0))
    error('SubEpiPredict:InvalidTimeGrid', ...
        'timevect must be a finite, real, strictly increasing time vector.');
end
if ~(isnumeric(onset_thr) && isreal(onset_thr) && isscalar(onset_thr) && ...
        isfinite(onset_thr) && onset_thr>=0)
    error('SubEpiPredict:InvalidThreshold','onset_thr must be finite and nonnegative.');
end
if ~(isnumeric(flag1) && isreal(flag1) && isscalar(flag1) && ...
        isfinite(flag1) && flag1==fix(flag1) && flag1>=0 && flag1<=5)
    error('SubEpiPredict:InvalidModelFlag','flag1 must be an integer from 0 to 5.');
end
if any([numel(rs1),numel(ps1),numel(as1),numel(Ks1)]~=npatches)
    error('SubEpiPredict:ParameterDimensionMismatch', ...
        'Each growth-parameter vector must contain exactly npatches entries.');
end
parameters={rs1,ps1,as1,Ks1};
for j=1:numel(parameters)
    v=parameters{j};
    if ~(isnumeric(v) && isreal(v) && isvector(v) && all(isfinite(v(:))))
        error('SubEpiPredict:InvalidGrowthParameters', ...
            'Growth parameters must be finite, real numeric vectors.');
    end
end
if flag1~=0 && any(Ks1(:)<=IC(:))
    error('SubEpiPredict:InvalidTrajectory','Each carrying capacity must exceed its patch initial state.');
end
if ~(isstruct(odeOptions) && isscalar(odeOptions))
    error('SubEpiPredict:InvalidOdeOptions','odeOptions must be an odeset structure.');
end
if ~isempty(odeget(odeOptions,'Events',[]))
    error('SubEpiPredict:ReservedEventsOption', ...
        'The simulator manages Events internally for subepidemic activation.');
end
if ~isempty(odeget(odeOptions,'Mass',[])) || ...
        ~isempty(odeget(odeOptions,'Jacobian',[])) || ...
        strcmpi(odeget(odeOptions,'Vectorized','off'),'on')
    error('SubEpiPredict:UnsupportedOdeOption', ...
        'Custom Mass/Jacobian and Vectorized=''on'' are not supported by this simulator.');
end

t=double(timevect(:));
x=nan(numel(t),npatches);
x(1,:)=IC.';
active=logical(active0);
initialActive=active;
activationTimes=nan(npatches,1);
activationTimes(active)=t(1);
activationCounts=nan(npatches,1);
currentTime=t(1);
currentState=double(IC);
nSegments=0;

% Preserve the literal original rule: x(j-1)>=threshold, including when a
% predecessor is a dormant one-case seed. No new predecessor-active condition
% is imposed. In particular, a zero threshold activates all eligible patches
% at t(1), without redistributing the asynchronous initial states.
activateAtBoundary();

while currentTime<t(end)
    nSegments=nSegments+1;
    if nSegments>npatches
        error('SubEpiPredict:ActivationProgressFailure', ...
            'Too many segments: every restart must activate a new patch.');
    end
    segmentActive=active; % anonymous callbacks capture this fixed VALUE
    watched=find(~segmentActive);
    watched=watched(watched>=2);
    rhs=@(tt,xx)modifiedLogisticGrowthPatch(tt,xx,rs1,ps1,as1,Ks1, ...
        npatches,onset_thr,flag1,segmentActive);
    if isempty(watched)
        segmentOptions=odeset(odeOptions,'Events',[]);
    else
        eventFcn=@(tt,xx)subepidemicActivationEvents(tt,xx,onset_thr,watched);
        segmentOptions=odeset(odeOptions,'Events',eventFcn);
    end
    segmentGrid=[currentTime;t(t>currentTime)];
    if exist('OCTAVE_VERSION','builtin') && octaveNeedsExplicitSolver()
        % Obtain output at the requested observations, not the internal
        % mesh returned by the single-output form of Octave ode45.
        [ts,ys,te,ye,ie]=ode45(rhs,segmentGrid,currentState,segmentOptions);
        sol=struct('x',ts.','y',ys.','xe',te.','ye',ye.','ie',ie.');
    else
        sol=ode15s(rhs,segmentGrid,currentState,segmentOptions);
    end

    hasEvent=isfield(sol,'xe') && ~isempty(sol.xe);
    triggered=[];
    if hasEvent
        % MATLAB can report a first-step terminal event as nonterminal.
        % Always cut at the EARLIEST recorded event, discard any later old-
        % mask continuation, and restart from its event state, not sol.y(end).
        eventTimes=sol.xe(:);
        [stopTime,firstEvent]=min(eventTimes);
        stopState=sol.ye(:,firstEvent);
        eventRoundoff=8*eps(max(1,abs(stopTime)));
        simultaneous=abs(eventTimes-stopTime)<=eventRoundoff;
        eventIndices=sol.ie(simultaneous);
        triggered=unique(watched(eventIndices));
    else
        stopTime=sol.x(end);
        stopState=sol.y(:,end);
        if stopTime~=t(end)
            error('SubEpiPredict:IncompleteIntegration', ...
                'Integrator stopped before the requested endpoint without an activation event.');
        end
    end
    if ~(isfinite(stopTime) && stopTime>=currentTime && stopTime<=t(end)) || ...
            ~isreal(stopState) || any(~isfinite(stopState(:)))
        error('SubEpiPredict:InvalidSegment','Invalid event/segment endpoint.');
    end

    % Dense output is evaluated only within this smooth segment. Never
    % interpolate across a switch, insert event rows, or advance by an epsilon.
    rows=find(t>currentTime & t<=stopTime);
    if ~isempty(rows)
        if exist('OCTAVE_VERSION','builtin')
            [found,cols]=ismember(t(rows),sol.x);
            if ~all(found)
                error('SubEpiPredict:IncompleteIntegration','Integrator omitted a requested observation time.');
            end
            x(rows,:)=sol.y(:,cols).';
        else
            x(rows,:)=deval(sol,t(rows).').';
        end
    end
    % Interpolation can introduce small *positive* increments even when
    % the derivative is identically zero. Preserve these known constants
    % exactly, including dormant seeds up to their activation time.
    stationary=~segmentActive(:) | rs1(:)==0 | ((flag1==2 || flag1==4) & as1(:)==0);
    if any(stationary)
        x(rows,stationary)=repmat(currentState(stationary).',numel(rows),1);
        stopState(stationary)=currentState(stationary);
    end
    currentTime=stopTime;
    currentState=stopState(:);

    if hasEvent
        oldCount=sum(active);
        activatePatches(triggered);
        activateAtBoundary(); % simultaneous or already-satisfied conditions
        if sum(active)<=oldCount
            error('SubEpiPredict:ActivationProgressFailure', ...
                'An event did not activate a previously dormant patch.');
        end
    else
        % A crossed threshold without a recorded event must not be silently
        % treated as a late activation at the final observation.
        dormant=find(~active);
        dormant=dormant(dormant>=2);
        if any(currentState(dormant-1)>=onset_thr)
            error('SubEpiPredict:MissedActivationEvent', ...
                'A threshold was passed without a located activation event.');
        end
    end
end

[totinc,patchIncidence,x]=subepidemicIncidence(x,onset_fixed);
if nargout>4
    activation=struct('active',active,'time',activationTimes, ...
        'predecessorCount',activationCounts,'initialActive',initialActive, ...
        'nSegments',nSegments);
end
% Preserve existing sum(invasions) callers without using globals as inputs.
invasions=double(active);
timeinvasions=legacyTimes;
Cinvasions=legacyCounts;

    function activateAtBoundary()
        dormant=find(~active);
        dormant=dormant(dormant>=2);
        eligible=dormant(currentState(dormant-1)>=onset_thr);
        activatePatches(eligible);
    end

    function activatePatches(indices)
        indices=indices(:);
        indices=indices(~active(indices));
        if isempty(indices)
            return
        end
        active(indices)=true;
        activationTimes(indices)=currentTime;
        activationCounts(indices)=currentState(indices-1);
        legacyTimes(indices)=currentTime;
        legacyCounts(indices)=currentState(indices-1);
    end
end

function useExplicit=octaveNeedsExplicitSolver()
% Only a missing build dependency triggers the fallback. Do not conceal
% integration failures by retrying with another solver.
persistent explicit
if isempty(explicit)
    f=feval('__octave_config_info__','build_features');
    explicit=(isfield(f,'SUNDIALS_IDA') && ~f.SUNDIALS_IDA) || ...
        (isfield(f,'SUNDIALS_NVECSERIAL') && ~f.SUNDIALS_NVECSERIAL);
    if explicit
        warning('SubEpiPredict:OctaveNoIDA', ...
            'Octave lacks SUNDIALS IDA. Using ode45 for nonstiff diagnostic runs.');
    end
end
useExplicit=explicit;
end
