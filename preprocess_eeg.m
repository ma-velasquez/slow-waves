function prep = preprocess_eeg(input_path, cache_path, varargin)
%PREPROCESS_EEG  Shared EEG front-end for slow-wave detection (MATLAB/Octave).
%
%   prep = PREPROCESS_EEG(input_path, cache_path, 'Name',Value, ...)
%
%   Portable copy of ../../preprocess_eeg.m.  The ONLY functional difference is
%   path handling: EEGLAB is located through the 'eeglab_path' option (default:
%   whatever is already on the MATLAB path) instead of a hard-coded Windows
%   path, so the file runs unchanged on any machine / OS.  [MATLAB PORT]
%
%   It performs:
%     (0) import          .set  -> pop_loadset
%                         .vhdr -> pop_biosig (BrainVision; needs the biosig plugin)
%                         .fif  -> pop_loadset, else MNE-converted .set
%     (a) EEG-only        keep '^EEG' channels, else keep all
%     (b) scaling         to MICROVOLTS (needed by the 75/150 uV criteria)
%     (STEP 1) reference  'avg' (average, placeholder) | 'mastoid' | 'none'
%     (STEP 2) downsample  to target_fs (128 Hz), zero-phase resample
%
%   The result is cached to cache_path as a MATLAB v7 .mat and returned:
%     prep.data        channels x samples (double), uV, referenced, @ prep.fs
%     prep.ch_labels   cellstr with the ANALYSED channel labels (same order as rows)
%     prep.orig_fs     original sampling rate (Hz)
%     prep.fs          target sampling rate (Hz), default 128
%     prep.ref         reference actually applied
%     prep.source      input_path
%     prep.created     timestamp string
%
%   Name/Value options (defaults)
%     'scale_uV'      1 (data already in uV) | 1e6 (data in Volts)
%     'ref'           'avg' | 'mastoid' | 'none'
%     'ref_exclude'   {}  channels excluded from the REFERENCE computation but
%                     KEPT in the data (e.g. {'EEG003','EEG007'})
%     'mastoids'      {'TP9','TP10'}  (used only by 'ref','mastoid')
%     'target_fs'     128
%     'converted_set' ''   path to the MNE-converted .set used when a .fif
%                          cannot be opened directly by EEGLAB
%     'force'         false  rebuild even if the cache exists
%     'eeglab_path'   ''   folder containing eeglab.m / functions/.  Empty =
%                          assume EEGLAB is already on the path (run eeglab.m
%                          first, or addpath it yourself).
%     'compat_path'   ''   Octave-only: folder with the no-op dipfitdefs stub.
%                          Ignored under MATLAB.
%
%   Requirements: MATLAB + Signal Processing Toolbox (resample, filtfilt,
%   cheb2ord, cheby2) + Statistics Toolbox (nanmean/prctile; see compat/) +
%   EEGLAB on the path.  Under Octave, load the signal/statistics/nan packages.
%
%   See also RUN_ANDRILON, SW_DETECTOR, TWALLDETECTNEW_TA_V2, FIF_TO_SET.

%% ------------------------------------------------------------------
%% Options
opt = struct( ...
    'scale_uV',      1, ...
    'ref',           'avg', ...
    'ref_exclude',   {{}}, ...
    'mastoids',      {{'TP9','TP10'}}, ...
    'target_fs',     128, ...
    'converted_set', '', ...
    'force',         false, ...
    'eeglab_path',   '', ...
    'compat_path',   '');
if mod(numel(varargin),2) ~= 0
    error('preprocess_eeg:NameValue', 'Options must be given as Name/Value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~isfield(opt, name)
        error('preprocess_eeg:UnknownOption', 'Unknown option "%s".', name);
    end
    opt.(name) = varargin{k+1};
end

%% ------------------------------------------------------------------
%% Environment (before the cache check, so packages/paths persist)
if ~isempty(opt.eeglab_path)
    addpath(opt.eeglab_path);
    addpath(genpath(fullfile(opt.eeglab_path,'functions')));
end
if ~isempty(opt.compat_path) && exist(opt.compat_path,'dir')
    addpath(opt.compat_path);   % Octave-only dipfitdefs stub
end
if exist('OCTAVE_VERSION','builtin')
    pkg load signal      % resample, filtfilt, cheb2ord, cheby2
    pkg load statistics  % nanmean
    pkg load nan         % prctile
end

%% ------------------------------------------------------------------
%% Cache
if ~opt.force && exist(cache_path,'file')
    S = load(cache_path);
    if isfield(S,'prep') && strcmp(S.prep.ref, opt.ref) && S.prep.fs == opt.target_fs
        old_excl = {};
        if isfield(S.prep,'ref_exclude'), old_excl = S.prep.ref_exclude; end
        same_excl = isequal(sort(cellfun(@lower, old_excl, 'UniformOutput', false)), ...
                            sort(cellfun(@lower, opt.ref_exclude, 'UniformOutput', false)));
        if same_excl
            prep = S.prep;
            fprintf('[preprocess_eeg] loaded cache: %s (%d ch @ %g Hz)\n', ...
                cache_path, size(prep.data,1), prep.fs);
            return
        end
    end
    fprintf('[preprocess_eeg] cache exists but options differ (ref/ref_exclude/fs); rebuilding.\n');
end

%% ------------------------------------------------------------------
%% (0) IMPORT - dispatch on the file extension
if isempty(which('pop_loadset'))
    error('preprocess_eeg:NoEeglab', ...
        ['EEGLAB (pop_loadset) not found on the path.  Start EEGLAB (eeglab.m) ' ...
         'or pass ''eeglab_path'', <folder that contains eeglab.m>.']);
end
if ~exist(input_path,'file')
    error('preprocess_eeg:NoInput', 'Input file not found: %s', input_path);
end
[in_dir, in_name, in_ext] = fileparts(input_path);
switch lower(in_ext)
    % (EEGLAB is only required for the IMPORT paths below; loading a cache does
    %  not need it, so the check lives here rather than in the setup block.)

    case '.set'
        EEGraw = pop_loadset('filename',[in_name in_ext],'filepath',in_dir);
        fprintf('[preprocess_eeg] imported EEGLAB .set: %s\n', input_path);
    case {'.vhdr','.vmrk','.eeg'}
        if exist('OCTAVE_VERSION','builtin'), pkg load biosig; end
        EEGraw = pop_biosig(input_path);
        fprintf('[preprocess_eeg] imported BrainVision via biosig: %s\n', input_path);
    case '.fif'
        try
            EEGraw = pop_loadset('filename',[in_name in_ext],'filepath',in_dir);
            fprintf('[preprocess_eeg] imported .fif directly with EEGLAB.\n');
        catch
            if isempty(opt.converted_set)
                error('preprocess_eeg:NoFallback', ...
                    ['Direct .fif import failed and no ''converted_set'' given. ' ...
                     'Convert first: python code/matlab/fif_to_set.py in.fif out.set']);
            end
            fprintf('[preprocess_eeg] direct .fif failed; loading MNE-converted .set: %s\n', ...
                opt.converted_set);
            [set_dir, set_name, set_ext] = fileparts(opt.converted_set);
            EEGraw = pop_loadset('filename',[set_name set_ext],'filepath',set_dir);
        end
    otherwise
        error('preprocess_eeg:BadInput', ...
            'Unsupported input "%s" (use .set, .fif, or BrainVision .vhdr).', in_ext);
end
data      = EEGraw.data;                  % channels x samples x trials
orig_fs   = EEGraw.srate;
ch_labels = {EEGraw.chanlocs.labels};

%% ------------------------------------------------------------------
%% (a) CHANNEL SELECTION - EEG* channels, else all channels
eeg_idx = find(~cellfun(@isempty, regexp(ch_labels,'^EEG')));
if isempty(eeg_idx)
    fprintf('[preprocess_eeg] no EEG*-named channels; keeping all %d channels.\n', ...
        numel(ch_labels));
    eeg_idx = 1:numel(ch_labels);
end
data      = data(eeg_idx,:,:);
ch_labels = ch_labels(eeg_idx);

%% ------------------------------------------------------------------
%% (b) SCALING to microvolts
%  MNE's EEGLAB export (eeglabio) writes EEG in uV -> scale_uV = 1.
%  Use 1e6 if the imported data are in Volts (e.g. a raw .fif).
data = data * opt.scale_uV;

%% ------------------------------------------------------------------
%% Continuous recording: only the first trial/session (matches the detector)
if size(data,3) > 1
    warning('preprocess_eeg:MultiTrial', ...
        'Only the first trial/session is used (continuous recording assumed).');
    data = data(:,:,1);
end

%% ------------------------------------------------------------------
%% STEP 1 - REFERENCE
switch lower(opt.ref)
    case 'none'
        ref_used = 'none';
    case 'mastoid'
        low = cellfun(@lower, ch_labels, 'UniformOutput', false);
        mast = cellfun(@lower, opt.mastoids, 'UniformOutput', false);
        midx = find(ismember(low, mast));
        if numel(midx) < 2
            error('preprocess_eeg:NoMastoids', ...
                'Mastoid channels (%s) not found in the imported file.', ...
                strjoin(opt.mastoids, ', '));
        end
        data = data - repmat(mean(data(midx,:,:),1),[size(data,1) 1]);
        ref_used = 'mastoid';
        fprintf('[preprocess_eeg] mastoid reference on channels: %s\n', ...
            strjoin(ch_labels(midx), ', '));
    otherwise  % 'avg'
        nch = size(data,1);
        exl = cellfun(@lower, opt.ref_exclude, 'UniformOutput', false);
        low = cellfun(@lower, ch_labels, 'UniformOutput', false);
        refch = setdiff(1:nch, find(ismember(low, exl)));
        data = data - repmat(mean(data(refch,:),1),[nch 1]);
        ref_used = 'avg';
        fprintf('[preprocess_eeg] average reference over %d channels (%d excluded: %s).\n', ...
            numel(refch), nch-numel(refch), strjoin(opt.ref_exclude, ', '));
end

%% ------------------------------------------------------------------
%% STEP 2 - DOWNSAMPLE to target_fs (per channel; works in MATLAB and Octave)
if orig_fs ~= opt.target_fs
    nch = size(data,1);
    tmp = cell(nch,1);
    for c = 1:nch
        tmp{c} = resample(double(data(c,:)), opt.target_fs, orig_fs);
    end
    nout = numel(tmp{1});
    data_ds = zeros(nch, nout);
    for c = 1:nch
        data_ds(c,:) = tmp{c};
    end
    data = data_ds;
    fprintf('[preprocess_eeg] downsampled %g Hz -> %g Hz (%d ch x %d samples).\n', ...
        orig_fs, opt.target_fs, nch, nout);
else
    fprintf('[preprocess_eeg] input already at %g Hz; no downsampling.\n', orig_fs);
end

%% ------------------------------------------------------------------
%% Cache + return
prep = struct();
prep.data        = data;
prep.ch_labels   = ch_labels;
prep.orig_fs     = orig_fs;
prep.fs          = opt.target_fs;
prep.ref         = ref_used;
prep.ref_exclude = opt.ref_exclude;
prep.source      = input_path;
prep.created     = datestr(now);

[cache_dir,~,~] = fileparts(cache_path);
if ~isempty(cache_dir) && ~exist(cache_dir,'dir')
    mkdir(cache_dir);
end
save(cache_path, 'prep', '-v7');
fprintf('[preprocess_eeg] cached: %s\n', cache_path);
