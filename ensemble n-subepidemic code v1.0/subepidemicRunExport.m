function folder=subepidemicRunExport(action,varargin)
%SUBEPIDEMICRUNEXPORT Keep complete driver exports separate from working files.
% Each fit has one archive. Each report has its own folder, including
% repeated forecasts of that fit. Only folders with manifest.json are
% complete. Files in ./output remain available for older scripts.
switch action
    case 'start'
        folder=newFolder(varargin{1},varargin{2});
    case 'fit'
        files=varargin{1};
        record=varargin{2};
        info=varargin{3};
        folder=newFolder('fit',record.fitRunId);
        copyfile(files.screen,folder);
        for j=1:record.topmodelsx
            copyfile([files.prefix num2str(j) '.mat'],folder);
        end
        for tail={'-refinementProfile.csv','-refinementSummary.csv','-thresholdSensitivity.png'}
            file=[files.screen(1:end-4) tail{1}];
            if exist(file,'file')==2, copyfile(file,folder); end
        end
        copyfile(files.complete,folder);
        info.fitSignature=record.fitSignature;
        info.topmodelsx=record.topmodelsx;
        info.numstartpoints=record.numstartpoints;
        info.B=record.M;
        finish(folder,'fit',record.fitRunId,info,{},false);
    case 'finish'
        folder=varargin{1};
        retire={};
        if numel(varargin)>=5, retire=varargin{5}; end
        finish(folder,varargin{2},varargin{3},varargin{4},retire,true);
    otherwise
        error('SubEpiPredict:RunExport','Unknown export action.');
end
end

function folder=newFolder(kind,id)
if ~isempty(id) && (isempty(regexp(id,'^[a-zA-Z0-9_-]+$','once')) || ~ischar(id))
    error('SubEpiPredict:RunExport','Invalid fit run ID.');
end
parent=fullfile('./output','runs',id);
if exist(parent,'dir')~=7, mkdir(parent); end
if strcmp(kind,'fit')
    name='fit';
else
    [~,nonce]=fileparts(tempname(parent));
    name=[kind '-' nonce];
end
folder=fullfile(parent,name);
[ok,msg]=mkdir(folder);
if ~ok || ~isempty(msg)
    error('SubEpiPredict:RunExport','Cannot create fresh directory %s. %s',folder,msg);
end
end

function finish(folder,kind,id,info,retire,mirror)
entries=dir(folder);
entries=entries(~[entries.isdir]);
info.files={entries.name};
info.fitRunId=id;
sig=subepidemicFitSignature();
info.fitRevision=sig.fitRevision;
info.kind=kind;
manifest=fullfile(folder,'manifest.json');
if exist(manifest,'file')==2
    error('SubEpiPredict:RunExport','This export has already been finalized.');
end
tmp=[tempname(folder) '.tmp'];
fid=fopen(tmp,'w');
if fid<0, error('SubEpiPredict:RunExport','Cannot create %s.',tmp); end
try
    fprintf(fid,'%s\n',jsonencode(info));
    [message,number]=ferror(fid);
catch err
    fclose(fid);
    rethrow(err);
end
status=fclose(fid);
if status~=0 || number~=0, error('SubEpiPredict:RunExport','Cannot write manifest. %s',message); end
movefile(tmp,manifest);
if ~mirror, return, end
for j=1:numel(entries)
    % Publish one complete compatibility file at a time. No writes through
    % hard links to the archived reports.
    tmp=tempname('./output');
    copyfile(fullfile(folder,entries(j).name),tmp);
    movefile(tmp,fullfile('./output',entries(j).name),'f');
end
% An unscored forecast supersedes only matching score copies. Keep any
% old file, including a pre-m13 one, outside the current output view.
retired='';
for j=1:numel(retire)
    [~,stem,ext]=fileparts(retire{j});
    name=[stem ext];
    if exist(fullfile('./output',name),'file')==2
        if isempty(retired), retired=newFolder('superseded',''); end
        movefile(fullfile('./output',name),fullfile(retired,name));
    end
end
end
