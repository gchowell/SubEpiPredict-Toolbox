function testThresholdSensitivity()
%TESTTHRESHOLDSENSITIVITY Verify plotted numbers, inputs and headless PNG export.
% Run from the code directory in MATLAB or Octave with a graphics toolkit.
folder=tempname;
mkdir(folder)
original=get(0,'CurrentFigure');
before=findall(0,'Type','figure');
cleanup=onCleanup(@() restore(folder,before,original)); %#ok<NASGU>
sentinel=figure('Visible','off');
% Two counts share a parent. The best local AICc is tied across three
% brackets. Invalid and partial probes must not contribute to either axis.
refinementProfile=[ ...
    3  8 0  8 11 6 1 3 0
    3  8 1  7 10 5 1 3 1
    2 12 0 12 10 9 1 2 1
    2  8 0  8 13 6 1 2 0
    2  8 1  7 10 5 1 2 1
    2  8 1  9 12 4 1 2 0
    2  8 2  6  3 1 0 2 0
    2  8 2  5  2 1 1 1 0
    2  8 3  4 NaN NaN 1 2 0
    2  0 0  0 17 0 1 2 1];
mat=fullfile(folder,'ABC-check.mat');
save(mat,'refinementProfile','-mat')
[fig,rows]=plotThresholdSensitivity(mat,[],[],'off');
assert(isequal(rows,refinementProfile(4:6,:)))
assert(strcmp(get(fig,'Visible'),'off') && isequal(get(0,'CurrentFigure'),sentinel))
axesPair=[findobj(fig,'Tag','SensitivityPanel1') findobj(fig,'Tag','SensitivityPanel2')];
assert(numel(axesPair)==2 && isequal(get(axesPair(1),'YLim'),get(axesPair(2),'YLim')))
for k=1:2
    ax=axesPair(k);
    probes=findobj(ax,'Tag','SensitivityProbes');
    selected=findobj(ax,'Tag','SensitivitySelected');
    parent=findobj(ax,'Tag','SensitivityParent');
    ref=findobj(ax,'Tag','SensitivityReference');
    x=rows(:,2+2*k);
    assert(isequal(reshape(get(probes,'XData'),[],1),x))
    assert(isequal(reshape(get(probes,'YData'),[],1),[3;0;2]))
    assert(get(selected,'YData')==0 && get(selected,'XData')==x(2))
    assert(get(parent,'YData')==3 && get(parent,'XData')==x(1))
    assert(all(get(ref,'YData')==2) && strcmp(get(ref,'LineStyle'),'--'))
    assert(isempty(findobj(ax,'Tag','SensitivityTrace')))
end
assert(strncmp(get(get(axesPair(2),'XLabel'),'String'),'Second onset',12))
png=fullfile(folder,'sensitivity.png');
print(fig,png,'-dpng','-r90')
fid=fopen(png,'rb');
assert(fid>=0)
signature=fread(fid,8,'uint8');
fclose(fid);
assert(isequal(signature(:)',[137 80 78 71 13 10 26 10]))
delete(fig)

% A single component count can have several distinct local minima.
[fig,rows]=plotThresholdSensitivity(struct('refinementProfile',refinementProfile),2,0,'off');
assert(isequal(rows,refinementProfile(end,:)))
assert(size(rows,1)==1)
delete(fig)
[fig,rows]=plotThresholdSensitivity(refinementProfile(4:6,:),2,8,'off');
assert(size(rows,1)==3)
% Non-monotone onset with increasing thresholds must not be joined by lines.
assert(numel(findobj(fig,'Tag','SensitivityTrace'))==1)
assert(isempty(findobj(findobj(fig,'Tag','SensitivityPanel2'),'Tag','SensitivityTrace')))
delete(fig)

columns={'nCandidate','parentThreshold','round','onset_thr','AICc','lastOnset','success','nActive','selected'};
csv=fullfile(folder,'ABC-check-refinementProfile.csv');
subepidemicRefinementCSV(csv,columns,refinementProfile)
[fig,rows]=plotThresholdSensitivity(csv,3,8+eps(8),'off');
assert(isequal(rows,refinementProfile(1:2,:)))
ax=findobj(fig,'Tag','SensitivityPanel2');
assert(strncmp(get(get(ax,'XLabel'),'String'),'Last onset',10))
delete(fig)
subepidemicRefinementCSV(csv,columns,zeros(0,9))
[fig,rows]=plotThresholdSensitivity(csv);
assert(isempty(fig) && isequal(size(rows),[0 9]))
assert(isempty(plotThresholdSensitivity([])))
subepidemicRefinementCSV(csv,columns(1:7),zeros(0,7))
checkError(@() plotThresholdSensitivity(csv),'SubEpiPredict:SensitivityProfile')
checkError(@() plotThresholdSensitivity(zeros(2,7)),'SubEpiPredict:SensitivityProfile')
checkError(@() plotThresholdSensitivity(struct()),'SubEpiPredict:SensitivitySource')
checkError(@() plotThresholdSensitivity(fullfile(folder,'absent.mat')),'SubEpiPredict:SensitivitySource')
checkError(@() plotThresholdSensitivity(mat,4),'SubEpiPredict:SensitivitySelection')
checkError(@() plotThresholdSensitivity(mat,2,1),'SubEpiPredict:SensitivitySelection')
checkError(@() plotThresholdSensitivity(mat,2,8,'no'),'SubEpiPredict:SensitivityVisibility')
assert(ishghandle(sentinel) && numel(findall(0,'Type','figure'))==numel(before)+1)
fprintf('Threshold and onset sensitivity plots passed, including headless PNG export.\n')
end

function checkError(fn,id)
try
    fn();
catch err
    assert(strcmp(err.identifier,id),err.message)
    return
end
error('SubEpiPredict:MissingError','Expected %s.',id)
end

function restore(folder,before,original)
for f=reshape(findall(0,'Type','figure'),1,[])
    if ~any(f==before), delete(f); end
end
if ~isempty(original) && ishghandle(original), set(0,'CurrentFigure',original); end
rmdir(folder,'s')
end
