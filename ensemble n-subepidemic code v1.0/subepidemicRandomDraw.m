function varargout = subepidemicRandomDraw(seed,stage,rankIndex,replicate,fn,varargin)
%SUBEPIDEMICRANDOMDRAW Run FN in the stream for one ranked model and replicate.
%   The initial fit uses the master stream. The bootstrap observations,
%   refit starts and forecast observations have distinct keys. All draws
%   occur on the client before any parallel work on the generated starts.
%   Passing [] as the seed leaves the caller in control of the RNG.
%
%   Example: x = subepidemicRandomDraw(1,'bootstrap',1,2,@rand,3,1);

stages = {'bootstrap','refit','forecast'};
stageId = find(strcmp(stage,stages),1);
if isempty(stageId)
    error('SubEpiPredict:RandomStage','Expected bootstrap, refit or forecast.');
end
if ~isempty(seed)
    validateattributes(seed,{'numeric'},{'real','scalar','integer','nonnegative','<',2^32});
    validateattributes(rankIndex,{'numeric'},{'real','scalar','integer','positive'});
    validateattributes(replicate,{'numeric'},{'real','scalar','integer','positive'});
    seed = double(seed);
    i = double(rankIndex);
    j = double(replicate);
    if exist('OCTAVE_VERSION','builtin')
        % Octave accepts a short initialization vector for each generator.
        % Its Poisson and gamma states are separate from the states in rng.
        state = rng;
        oldP = randp('state');
        oldG = randg('state');
        guard = onCleanup(@() restoreOctave(state,oldP,oldG)); %#ok<NASGU>
        key = [seed stageId i j];
        rand('state',[key 1]);
        randn('state',[key 2]);
        randp('state',[key 3]);
        randg('state',[key 4]);
    else
        % Pair the one-based indices without depending on total rank count,
        % number of refits, previous failures or the order of execution.
        diagonal = i+j-2;
        slot = diagonal*(diagonal+1)/2 + i-1;
        stream = RandStream('mrg32k3a','Seed',seed);
        stream.Substream = 3*slot + stageId;
        previous = RandStream.getGlobalStream;
        guard = onCleanup(@() RandStream.setGlobalStream(previous)); %#ok<NASGU>
        RandStream.setGlobalStream(stream);
    end
end
[varargout{1:nargout}] = fn(varargin{:});
end

function restoreOctave(state,oldP,oldG)
rng(state);
randp('state',oldP);
randg('state',oldG);
end
