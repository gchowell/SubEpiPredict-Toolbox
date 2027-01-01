function varargout = subepidemicFitRecord(action,varargin)
%SUBEPIDEMICFITRECORD Join the screen and ranked models of one area and date.
%   'begin' invalidates the previous completion record before the fit can
%   skip or write anything. 'commit' checks every new file and publishes
%   the record last. 'check' returns a reason to the rolling refit logic.
%   'read' checks the calibration snapshot and fails before reporting. No
%   fitting or forecasting random numbers are consumed to generate IDs.
switch action
    case 'files'
        varargout{1}=fitFiles(varargin{:});
    case 'fingerprint'
        varargout{1}=fingerprint(varargin{:});
    case 'begin'
        files=varargin{1};
        if exist(files.complete,'file')==2
            delete(files.complete);
            if exist(files.complete,'file')==2
                error('SubEpiPredict:IncompleteFit','Cannot invalidate %s.',files.complete);
            end
        end
        [~,nonce]=fileparts(tempname);
        varargout{1}=[datestr(now,'yyyymmddTHHMMSSFFF') '-' nonce];
    case 'commit'
        files=varargin{1};
        record=varargin{2};
        validateFiles(files,record);
        % Publish with a same-directory rename. A failed save never places
        % a partially written file at the public completion path.
        tmp=[tempname(fileparts(files.complete)) '.mat'];
        cleanup=onCleanup(@()removeTemp(tmp)); %#ok<NASGU>
        save(tmp,'-mat','-struct','record');
        [ok,msg]=movefile(tmp,files.complete,'f');
        if ~ok, error('SubEpiPredict:IncompleteFit','Cannot publish completion record: %s',msg); end
    case {'check','read'}
        files=varargin{1};
        if ischar(files)
            % A driver-generated ABC path supplied to plotThresholdSensitivity.
            [folder,name]=fileparts(files);
            stem=name(5:end);
            files=struct('screen',files,'complete',fullfile(folder,['complete-' stem '.mat']), ...
                'prefix',fullfile(folder,['modifiedLogisticPatch-' stem '-rank-']));
        end
        record=[];
        reason='';
        try
            if exist(files.complete,'file')~=2
                error('SubEpiPredict:IncompleteFit','Missing completion record (legacy or interrupted fit).');
            end
            record=load(files.complete,'-mat');
            if strcmp(action,'read')
                history=readHistory(files,record.calibrationFingerprint,varargin{2:end});
            else
                history=varargin{2};
            end
            if ~isequaln(record.calibrationFingerprint,history)
                error('SubEpiPredict:IncompleteFit','Calibration observations or calendar changed.');
            end
            current=subepidemicFitSignature();
            if ~isequal(record.fitSignature.fitRevision,current.fitRevision) || ~isstruct(record.fitSignature.settings)
                error('SubEpiPredict:IncompleteFit','Outdated or missing fit signature.');
            end
            validateFiles(files,record);
        catch problem
            if strcmp(action,'read')
                error('SubEpiPredict:IncompleteFit','%s Run Run_Fit_subepidemicFramework again.',problem.message);
            end
            reason=problem.message;
            record=[];
        end
        varargout={record,reason};
    otherwise
        error('SubEpiPredict:FitRecord','Unknown fit record action %s.',action);
end
end

function files=fitFiles(tag,n,fixed,smoothing,flag,method,dist,period)
stem=strcat('ensem-npatchesfixed-',num2str(n),'-onsetfixed-',num2str(fixed), ...
    '-smoothing-',num2str(smoothing),'-',tag,'-flag1-',num2str(flag(1)), ...
    '-method-',num2str(method),'-dist-',num2str(dist),'-calibrationperiod-',num2str(period));
files.screen=['./output/ABC-' stem '.mat'];
files.prefix=['./output/modifiedLogisticPatch-' stem '-rank-'];
files.complete=['./output/complete-' stem '.mat'];
end

function key=fingerprint(raw,area,firstDate,DT,cumulative,period,tag)
% An exact, lossless fingerprint. No Java or third-party hash library is
% required. Include the predecessor used in differencing cumulative data.
% The verification file and all other areas are deliberately excluded.
n=numel(raw);
first=max(1,n-period+1-double(cumulative));
key=struct('tag',char(tag),'area',area,'firstDate',firstDate(:)', ...
    'DT',DT,'cumulative',logical(cumulative),'nRows',n,'counts',raw(first:end,1));
end

function key=readHistory(files,saved,area,firstDate,DT,cumulative)
% Use the same origin file as the fit, never the later scoring snapshot.
% When called through the plotting drivers, test today's calendar as well.
if nargin==2
    area=saved.area; firstDate=saved.firstDate; DT=saved.DT; cumulative=saved.cumulative;
end
first=load([files.prefix '1.mat'],'-mat','datafilename1','datafilename2','calibrationperiod1');
origin=fullfile('./input',first.datafilename1);
if ~isfile(origin)
    error('SubEpiPredict:IncompleteFit','Missing calibration snapshot %s. Restore the original input file.',origin);
end
raw=load(origin);
key=fingerprint(raw(:,area),area,firstDate,DT,cumulative,first.calibrationperiod1,first.datafilename2(1:end-4));
end

function validateFiles(files,record)
n=record.topmodelsx;
[~,screenStem]=fileparts(files.screen);
if ~isequal(['./output/' screenStem '.mat'],record.screenName) || ~ischar(record.fitRunId) || isempty(record.fitRunId) || ...
        ~(isscalar(n) && isfinite(n) && n>=1 && n==fix(n) && n<=record.topmodelsRequested)
    error('SubEpiPredict:IncompleteFit','Invalid fit filename, ID or rank count.');
end
screen=load(files.screen,'-mat','fitRunId','calibrationFingerprint','RMSES','data1','M','numstartpoints');
if ~isequal(screen.fitRunId,record.fitRunId) || ...
        ~isequaln(screen.calibrationFingerprint,record.calibrationFingerprint) || ...
        ~isequal(screen.M,record.M) || ~isequal(screen.numstartpoints,record.numstartpoints) || ...
        size(screen.RMSES,1)<n || size(screen.RMSES,2)~=3
    error('SubEpiPredict:IncompleteFit','The ABC screen does not match the fit record.');
end
% The bootstrap routine selects the kth distinct row of the screen.
ranked=unique(screen.RMSES,'rows','stable');
for k=1:n
    filename=[files.prefix num2str(k) '.mat'];
    r=load(filename,'-mat','fitRunId','calibrationFingerprint','rank1','topmodelsx', ...
        'topmodelsRequested','M','numstartpoints','fitSignature','data1','npatches','onset_thr','AICc_best','Phatss');
    if ~isequal(r.fitRunId,record.fitRunId) || ~isequal(r.rank1,k) || ...
            ~isequaln(r.calibrationFingerprint,record.calibrationFingerprint) || ...
            ~isequal(r.topmodelsx,n) || ~isequal(r.topmodelsRequested,record.topmodelsRequested) || ...
            ~isequal(r.M,record.M) || ~isequal(r.numstartpoints,record.numstartpoints) || ...
            ~isequaln(r.fitSignature,record.fitSignature) || ~isequaln(r.data1,screen.data1) || ...
            ~isequaln([r.npatches r.onset_thr r.AICc_best],full(ranked(k,:))) || ...
            ~isequal(size(r.Phatss),[record.M 4*r.npatches+2])
        error('SubEpiPredict:IncompleteFit','Rank %d does not match the fit record or ABC screen.',k);
    end
end
end

function removeTemp(path)
if exist(path,'file')==2, delete(path); end
end
