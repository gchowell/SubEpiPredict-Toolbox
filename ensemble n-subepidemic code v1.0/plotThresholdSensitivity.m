function [fig,rows] = plotThresholdSensitivity(source,nCandidate,parentThreshold,visible)
%PLOTTHRESHOLDSENSITIVITY Compare the threshold and onset in one local search.
%   fig = plotThresholdSensitivity(source) accepts an ABC MAT filename,
%   a refinementProfile CSV filename, a struct with refinementProfile,
%   or the nine-column numeric profile matrix.
%   [fig,rows] = plotThresholdSensitivity(source,n,parent,'off') selects a
%   component count and its exact coarse threshold and renders off screen.
%   Use [] for either selector to choose the lowest AICc among the matching
%   local winners. A tie favors fewer components, then the lower parent.
%   rows contains the fully active, finite fits in their original order.
%   Empty profiles return no figure and an empty matrix. For example,
%
%       [f,rows] = plotThresholdSensitivity(S,2,[],'off');
%       if ~isempty(f), print(f,'sensitivity.png','-dpng','-r150'); end
%
%   AICc differences are relative to the selected fit in this bracket.
%   The dashed line at 2 is a visual reference, not a confidence bound.
%   Last onset is measured on the fit time axis, ordinarily in observation
%   intervals. Other minima and failed or partial trials are omitted.
%
% See also subepidemicRefineThresholds, subepidemicFitSettings

if nargin<2, nCandidate=[]; end
if nargin<3, parentThreshold=[]; end
if nargin<4 || isempty(visible), visible='on'; end
if isstring(visible) && isscalar(visible), visible=char(visible); end
if ~ischar(visible) || ~any(strcmpi(visible,{'on','off'}))
    error('SubEpiPredict:SensitivityVisibility','Use ''on'' or ''off'' for visibility.')
end
if ~isempty(nCandidate)
    validateattributes(nCandidate,{'numeric'},{'scalar','real','finite','integer','>=',2});
    nCandidate=double(nCandidate);
end
if ~isempty(parentThreshold)
    validateattributes(parentThreshold,{'numeric'},{'scalar','real','finite','nonnegative'});
    parentThreshold=double(parentThreshold);
end
fig=[];
rows=zeros(0,9);
profile=readProfile(source);
if isempty(profile), return; end

% A bracket is identified by BOTH its component count and parent threshold.
valid=all(isfinite(profile),2) & profile(:,1)>=2 & profile(:,7)==1 & profile(:,8)==profile(:,1);
match=valid & profile(:,9)==1;
if ~isempty(nCandidate), match=match & profile(:,1)==nCandidate; end
if ~isempty(parentThreshold)
    % Allow for the 15-significant-digit CSV export when a parent from
    % a full-precision MAT file is supplied. Never pool distinct parents.
    same=profile(:,2)==parentThreshold;
    if ~any(match & same)
        same=abs(profile(:,2)-parentThreshold)<=1e-13*max(abs(profile(:,2)),abs(parentThreshold));
    end
    match=match & same;
end
winners=sortrows(profile(match,:),[5 1 2]);
if isempty(winners)
    error('SubEpiPredict:SensitivitySelection', ...
        'No fully active selected fit matches. Use nCandidate and the exact parentThreshold from refinementSummary.')
end
n=winners(1,1);
inBracket=profile(:,1)==n & profile(:,2)==winners(1,2);
rows=profile(inBracket & valid,:);
coarse=rows(:,3)==0;
chosen=rows(:,9)==1;
if sum(chosen)~=1 || sum(coarse)~=1 || rows(chosen,5)~=min(rows(:,5)) || rows(coarse,4)~=rows(coarse,2)
    error('SubEpiPredict:SensitivityProfile', ...
        'Each local profile must contain one coarse parent and one selected minimum.')
end
delta=rows(:,5)-rows(chosen,5);
previous=get(0,'CurrentFigure');
fig=figure('Name','Threshold and onset sensitivity','NumberTitle','off', ...
    'Visible',visible,'Color','w','Units','pixels','Position',[80 90 1120 500], ...
    'PaperPositionMode','auto','Tag','ThresholdSensitivity');
try
    drawPanels(fig,rows,delta,coarse,chosen,n,sum(inBracket)==size(rows,1));
catch err
    delete(fig);
    rethrow(err)
end
if strcmpi(visible,'off') && ~isempty(previous) && ishghandle(previous)
    set(0,'CurrentFigure',previous);
end
end

function profile=readProfile(source)
if isstring(source) && isscalar(source), source=char(source); end
if ischar(source)
    if ~isfile(source)
        error('SubEpiPredict:SensitivitySource','Profile file not found: %s',source)
    end
    [folder,name,ext]=fileparts(source);
    csvSource=strcmpi(ext,'.csv');
    if csvSource
        source=readCSV(source);
        suffix='-refinementProfile';
        if ~endsWith(name,suffix), profile=source; return; end
        matPath=fullfile(folder,[name(1:end-numel(suffix)) '.mat']);
        if ~isfile(matPath), profile=source; return; end
    else
        matPath=source;
    end
    try
        saved=load(matPath,'refinementProfile','fitRunId');
    catch err
        error('SubEpiPredict:SensitivitySource','Unable to read the ABC refinement profile. %s',err.message)
    end
    % A standalone profile has no run ID. Driver-generated profiles must
    % belong to a complete run, and a CSV must agree with its sibling MAT.
    if isfield(saved,'fitRunId') && ~isempty(saved.fitRunId)
        acceptedFit=subepidemicFitRecord('read',matPath);
        if ~isequal(acceptedFit.fitRunId,saved.fitRunId) || ...
                (csvSource && ~isequaln(source,saved.refinementProfile))
            error('SubEpiPredict:IncompleteFit','Threshold profile disagrees with its completed fit.');
        end
    end
    if ~csvSource, source=saved; end
end
if isstruct(source)
    if ~isscalar(source) || ~isfield(source,'refinementProfile')
        error('SubEpiPredict:SensitivitySource', ...
            'Expected an ABC file or struct containing refinementProfile. For the U.S. test result, pass R.profile.')
    end
    source=source.refinementProfile;
end
if ~isnumeric(source) || ~isreal(source) || ~ismatrix(source) || ...
        ~(size(source,2)==9 || isequal(size(source),[0 0]))
    error('SubEpiPredict:SensitivityProfile','Expected a numeric refinementProfile matrix with nine columns.')
end
profile=full(double(source));
end

function values=readCSV(file)
fid=fopen(file,'r');
if fid<0, error('SubEpiPredict:SensitivitySource','Cannot open %s.',file); end
closeFile=onCleanup(@() fclose(fid)); %#ok<NASGU>
expected='nCandidate,parentThreshold,round,onset_thr,AICc,lastOnset,success,nActive,selected';
if ~strcmp(fgetl(fid),expected)
    error('SubEpiPredict:SensitivityProfile','Expected the nine-column refinementProfile CSV header.')
end
values=zeros(0,9);
while true
    record=fgetl(fid);
    if ~ischar(record), break; end
    if isempty(strtrim(record)), continue; end
    fields=strsplit(record,',','CollapseDelimiters',false);
    row=str2double(fields);
    if numel(fields)~=9 || any(isnan(row) & ~strcmpi(fields,'NaN'))
        error('SubEpiPredict:SensitivityProfile','Expected nine numeric fields in each profile row.')
    end
    values(end+1,:)=row; %#ok<AGROW>
end
end

function drawPanels(fig,rows,delta,coarse,chosen,n,complete)
navy=[24 52 75]/255;
teal=[8 126 131]/255;
orange=[213 82 46]/255;
gray=[100 119 135]/255;
height=max(2,max(delta));
yl=[-0.075 1.1]*height;
names={'Onset threshold','Last onset (observation intervals)'};
if n==2, names{2}='Second onset (observation intervals)'; end
[~,order]=sort(rows(:,4));
columns=[4 6];
for k=1:2
    x=rows(:,columns(k));
    margin=0.07*(max(x)-min(x));
    if margin==0, margin=max(0.5,abs(x(1))*0.05); end
    xl=[min(x)-margin max(x)+margin];
    ax=axes('Parent',fig,'Units','normalized', ...
        'Position',[0.078+0.478*(k-1) 0.225 0.406 0.555], ...
        'Color','w','XColor',navy,'YColor',navy,'FontSize',11, ...
        'Box','off','TickDir','out','XLim',xl,'YLim',yl,'Tag',sprintf('SensitivityPanel%d',k));
    xlabel(ax,names{k},'FontSize',12,'FontWeight','bold','Color',navy)
    ylabel(ax,'\DeltaAICc','FontSize',12,'Color',navy)
    if exist('OCTAVE_VERSION','builtin')
        % Gnuplot can draw the grid in the foreground axis color.
        for tick=get(ax,'YTick')
            if tick~=2
                line(ax,xl,[tick tick],'Color',[0.89 0.92 0.94],'LineWidth',0.8);
            end
        end
    else
        set(ax,'YGrid','on','GridColor',gray,'GridAlpha',0.17);
    end
    ref=line(ax,xl,[2 2],'LineStyle','--','Color',gray,'LineWidth',1.1, ...
        'Tag','SensitivityReference');
    % Avoid interpolating across missing fits or a reversal in onset order.
    if complete && numel(order)>1 && (all(diff(x(order))>0) || all(diff(x(order))<0))
        line(ax,x(order),delta(order),'Color',[0.48 0.74 0.75],'LineWidth',1.3, ...
            'Tag','SensitivityTrace');
    end
    probe=line(ax,x,delta,'LineStyle','none','Marker','o','MarkerSize',6, ...
        'MarkerEdgeColor','w','MarkerFaceColor',teal,'Tag','SensitivityProbes');
    first=line(ax,x(coarse),delta(coarse),'LineStyle','none','Marker','s', ...
        'MarkerSize',12,'MarkerEdgeColor',navy,'MarkerFaceColor','w', ...
        'LineWidth',1.8,'Tag','SensitivityParent');
    best=line(ax,x(chosen),delta(chosen),'LineStyle','none','Marker','d', ...
        'MarkerSize',9,'MarkerEdgeColor','w','MarkerFaceColor',orange, ...
        'Tag','SensitivitySelected');
    text(ax,0,1.105,sprintf('Coarse   %.6g',x(coarse)),'Units','normalized', ...
        'Color',navy,'FontSize',12,'FontWeight','bold');
    text(ax,0.5,1.105,sprintf('Selected   %.6g',x(chosen)),'Units','normalized', ...
        'Color',orange,'FontSize',12,'FontWeight','bold');
    if k==1
        text(ax,0,1.28,sprintf('Local AICc sensitivity for %d sub-epidemics',n), ...
            'Units','normalized','Color',navy,'FontSize',16,'FontWeight','bold');
    end
end
labels={'Evaluated fit','Coarse parent','Selected fit','\DeltaAICc = 2'};
if exist('OCTAVE_VERSION','builtin')
    % A shared key avoids gnuplot's automatic placement over data points.
    key=axes('Parent',fig,'Position',[0.2 0.027 0.65 0.056], ...
        'Visible','off','XLim',[0 4],'YLim',[0 1],'Tag','SensitivityLegend');
    symbols=[probe first best ref];
    for k=1:4
        sample=copyobj(symbols(k),key);
        if k<4
            set(sample,'XData',k-0.95,'YData',0.5,'Tag','')
        else
            set(sample,'XData',[3 3.1],'YData',[0.5 0.5],'Tag','')
        end
        text(key,k-0.85,0.5,labels{k},'Color',navy,'FontSize',11);
    end
else
    key=legend(ax,[probe first best ref],labels, ...
        'Orientation','horizontal','Box','off','FontSize',10);
    set(key,'Units','normalized','Position',[0.21 0.027 0.58 0.056])
end
end
