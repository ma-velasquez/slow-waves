function EEG = mark_slow_waves(cache_path, waves_mat, varargin)
%MARK_SLOW_WAVES  Show the preprocessed data with slow-wave peak markers.
%
%   EEG = mark_slow_waves(cache_path, waves_mat)
%   EEG = mark_slow_waves(cache_path, waves_mat, 'Name', Value, ...)
%
%   Builds an EEGLAB EEG struct IN MEMORY from the 128 Hz cache and adds one
%   event marker per detected wave, then displays it.  Works on MATLAB and
%   Octave.  [MATLAB PORT]
%
%   Inputs
%     cache_path  preprocess_eeg.m cache (prep struct)
%     waves_mat   sw_detector.m output (.mat with slow_Waves / all_Waves)
%
%   Name/Value options (defaults)
%     'var_name'  'slow_Waves'  'slow_Waves' (top 10%) or 'all_Waves' (all detected)
%     'marker'    'negpeak'     marker position: 'negpeak'(col 8) | 'start'(col 5)
%                               | 'pospeak'(col 10)   [samples at orig_fs]
%     'prefix'    'SW'          event type = '<prefix>_<channel label>'
%     'chans'     []            channel indices to display ([] = all)
%     'time'      []            [t0 t1] seconds ([] = whole recording)
%     'view'      'eegplot'     'eegplot' | 'plot' (static, headless) | 'none'
%     'max_ch_plot' 6           channels shown in the static plot
%     'save_png'  ''            write the static plot to this PNG
%     'save_set'  ''            write the marked EEGLAB .set here
%     'src_set'   ''            optional .set to borrow chanlocs from (for save_set)
%     'eeglab_path' ''          folder containing eeglab.m (added to path)
%     'compat_path' ''          Octave-only no-op dipfitdefs stub folder
%
%   Examples
%     % quick look at the top 10% slow waves on 6 channels, 60-90 s
%     mark_slow_waves('converted_data/CA124_RestinEO_refclean_128Hz.mat', ...
%                     'output/Output_CA124_RestinEO_refclean_slow_waves.mat', ...
%                     'time',[60 90], 'view','plot', 'save_png','output/marked.png');
%
%     % the channel FCz (=EEG046) only, every detected wave, interactive
%     mark_slow_waves(cache, waves, 'var_name','all_Waves', 'chans',46, ...
%                     'view','eegplot');
%
%     % also write a .set (with locations) for the EEGLAB GUI
%     mark_slow_waves(cache, waves, 'src_set','converted_data/CA124_eeg.set', ...
%                     'save_set','converted_data/CA124_marked.set', 'view','none');
%
%   See also PREPROCESS_EEG, SW_DETECTOR, RUN_ANDRILON,
%   ../write_preprocessed_marked_set.m, ../mark_peaks.m.

%% ------------------------------------------------------------------
%% Options
opt = struct( ...
    'var_name',    'slow_Waves', ...
    'marker',      'negpeak', ...
    'prefix',      'SW', ...
    'chans',       [], ...
    'time',        [], ...
    'view',        'eegplot', ...
    'max_ch_plot', 6, ...
    'save_png',    '', ...
    'save_set',    '', ...
    'src_set',     '', ...
    'eeglab_path', '', ...
    'compat_path', '');
if mod(numel(varargin),2) ~= 0
    error('mark_slow_waves:NameValue', 'Options must be given as Name/Value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~isfield(opt, name)
        error('mark_slow_waves:UnknownOption', 'Unknown option "%s".', name);
    end
    opt.(name) = varargin{k+1};
end

if ~isempty(opt.eeglab_path)
    addpath(opt.eeglab_path);
    addpath(genpath(fullfile(opt.eeglab_path,'functions')));
end
if ~isempty(opt.compat_path) && exist(opt.compat_path,'dir')
    addpath(opt.compat_path);
end
if exist('OCTAVE_VERSION','builtin')
    % no packages needed to view; eegplot/pop_saveset come from EEGLAB
end

%% ------------------------------------------------------------------
%% (1) Load cache
S = load(cache_path);
if ~isfield(S,'prep')
    error('mark_slow_waves:NoCache', 'No ''prep'' struct in %s', cache_path);
end
prep = S.prep;
data = double(prep.data);               % channels x samples, uV, referenced
[nch, pnts] = size(data);
fs       = prep.fs;                     % detection rate (128 Hz)
orig_fs  = prep.orig_fs;                % rate the time columns are in

lbl = prep.ch_labels;
if ischar(lbl), lbl = cellstr(lbl); end
if ~iscell(lbl) || numel(lbl) ~= nch
    lbl = arrayfun(@(k) sprintf('Ch%03d',k), 1:nch, 'UniformOutput', false);
end

%% ------------------------------------------------------------------
%% (2) Load detected waves
W = load(waves_mat);
if ~isfield(W, opt.var_name)
    error('mark_slow_waves:NoVar', 'Variable ''%s'' not in %s', opt.var_name, waves_mat);
end
W = W.(opt.var_name);                   % 15 columns; one row = one wave
if isempty(W)
    warning('mark_slow_waves:Empty', '%s is empty -- nothing to mark.', opt.var_name);
end

switch lower(opt.marker)
    case 'negpeak', mcol = 8;
    case 'start',   mcol = 5;
    case 'pospeak', mcol = 10;
    otherwise
        error('mark_slow_waves:BadMarker', ...
            'marker must be ''negpeak'', ''start'' or ''pospeak'' (got ''%s'').', opt.marker);
end

% Wave time columns are in ORIGINAL-fs samples -> cache (128 Hz) samples.
wave_ch  = W(:,3);
wave_lat = round(W(:,mcol) * fs / orig_fs);
wave_lat = max(1, min(pnts, wave_lat));

%% ------------------------------------------------------------------
%% (3) Apply time window / channel subset
if isempty(opt.time)
    s0 = 1; s1 = pnts;
else
    s0 = max(1,    round(opt.time(1)*fs) + 1);
    s1 = min(pnts, round(opt.time(2)*fs) + 1);
    if s1 <= s0, error('mark_slow_waves:BadTime', 'Empty time window.'); end
end

if isempty(opt.chans)
    ch_keep = 1:nch;
else
    ch_keep = opt.chans(:)';
    ch_keep = ch_keep(ch_keep >= 1 & ch_keep <= nch);
    if isempty(ch_keep), error('mark_slow_waves:BadChans', 'No valid channels selected.'); end
end

in_win  = wave_lat >= s0 & wave_lat <= s1;
in_ch   = ismember(wave_ch, ch_keep);
keep    = in_win & in_ch;

%% ------------------------------------------------------------------
%% (4) Build event list
idx = find(keep);
ev  = repmat(struct('type','','latency',[],'duration',[],'urevent',[]), 1, numel(idx));
for j = 1:numel(idx)
    i = idx(j);
    ev(j).type     = sprintf('%s_%s', opt.prefix, lbl{wave_ch(i)});
    ev(j).latency  = wave_lat(i) - s0 + 1;   % 1-based, relative to window
    ev(j).duration = 0;
    ev(j).urevent  = j;
end
if ~isempty(ev)
    [~, ord] = sort([ev.latency]);
    ev = ev(ord);
end

%% ------------------------------------------------------------------
%% (5) Build the EEG struct (from the cache -- no .set needed)
EEG = local_make_eeg(data(ch_keep, s0:s1), fs, lbl(ch_keep), ev, prep);

fprintf('[mark_slow_waves] %s: %d ''%s'' markers (%s) on %d ch, %.1f-%.1f s @ %g Hz\n', ...
    cache_path, numel(ev), opt.var_name, lower(opt.marker), EEG.nbchan, ...
    (s0-1)/fs, (s1-1)/fs, fs);

%% ------------------------------------------------------------------
%% (6) View / save
want_eeglab = any(strcmpi(opt.view, {'eegplot','pop'})) || ~isempty(opt.save_set);
has_eeglab  = ~isempty(which('eeg_checkset'));
if want_eeglab && ~has_eeglab
    error('mark_slow_waves:NoEeglab', ...
        ['EEGLAB not on the path (needed for eegplot/save_set).  Start eeglab.m, ' ...
         'pass ''eeglab_path'', or use ''view'',''plot''.']);
end
if has_eeglab
    EEG = eeg_checkset(EEG);
end

switch lower(opt.view)
    case {'eegplot','pop'}
        pop_eegplot(EEG, 1, 1, 1);       % scroll; toggle "Events" to see markers
    case 'plot'
        local_static_plot(EEG, opt.max_ch_plot, opt.save_png, ...
            sprintf('%s :: %s (%s)', prep.source, opt.var_name, lower(opt.marker)), ...
            opt.prefix);
    case 'none'
        % nothing
    otherwise
        error('mark_slow_waves:BadView', 'view must be ''eegplot'', ''plot'' or ''none''.');
end

if ~isempty(opt.save_set)
    if ~isempty(opt.src_set) && exist(opt.src_set,'file')
        src = pop_loadset(opt.src_set);
        % borrow chanlocs if the counts line up
        if numel(src.chanlocs) == EEG.nbchan
            EEG.chanlocs = src.chanlocs;
        else
            warning('mark_slow_waves:ChanlocsMismatch', ...
                'src_set has %d chanlocs but EEG has %d; keeping labels only.', ...
                numel(src.chanlocs), EEG.nbchan);
        end
    end
    [d, n, ~] = fileparts(opt.save_set);
    if isempty(d), d = pwd; end
    pop_saveset(EEG, 'filename', [n '.set'], 'filepath', d);
    fprintf('[mark_slow_waves] wrote marked .set: %s (%d events)\n', opt.save_set, numel(EEG.event));
end
end

%% ==================================================================
function EEG = local_make_eeg(data, fs, lbl, ev, prep)
%LOCAL_MAKE_EEG  Minimal EEGLAB struct from cache data + events.
[nch, pnts] = size(data);
chanlocs = repmat(struct('labels',''), 1, nch);
for i = 1:nch, chanlocs(i).labels = lbl{i}; end

EEG = struct();
EEG.setname   = 'cache';        EEG.filename = '';      EEG.filepath = '';
EEG.subject   = '';             EEG.group    = '';      EEG.condition = '';
EEG.nbchan    = nch;            EEG.trials   = 1;       EEG.pnts = pnts;
EEG.srate     = fs;             EEG.xmin     = 0;       EEG.xmax = (pnts-1)/fs;
EEG.times     = (0:pnts-1)/fs*1000;
EEG.data      = data;
EEG.icaact    = []; EEG.icawinv = []; EEG.icasphere = []; EEG.icaweights = []; EEG.icachansind = [];
EEG.chanlocs  = chanlocs;       EEG.urchanlocs = [];    EEG.chaninfo = struct();
EEG.ref       = sprintf('cache (%s)', prep.ref);
EEG.event     = ev;             EEG.urevent  = ev;      EEG.eventdescription = {};
EEG.epoch     = [];             EEG.epochdescription = {};
EEG.reject    = struct();       EEG.stats = struct();
EEG.specdata  = [];             EEG.specicaact = [];
EEG.splinefile = '';            EEG.icasplinefile = ''; EEG.dipfit = [];
EEG.history   = '';             EEG.saved = 'no';       EEG.etc = struct();
end

%% ==================================================================
function local_static_plot(EEG, max_ch, png, ttl, prefix)
%LOCAL_STATIC_PLOT  Stacked channel trace with vertical lines at each marker.
nch = min(max_ch, EEG.nbchan);
t   = (0:EEG.pnts-1) / EEG.srate;
d   = double(EEG.data(1:nch, :));
d   = d - mean(d, 2);                       % zero each channel
amp = max(abs(d), [], 2);                   % per-channel peak deviation (uV)
amp(~isfinite(amp) | amp <= 0) = 1;
base = [0; cumsum(1.25 * amp(1:end-1))];    % cumulative offset -> no overlap

if exist('OCTAVE_VERSION','builtin')
    try, graphics_toolkit('gnuplot'); catch, end
end
fig = figure('visible','off', 'position',[100 100 1100 700]);
clf(fig); hold on;
lat = [EEG.event.latency];
for c = 1:nch
    plot(t, d(c,:) - base(c), 'k', 'linewidth', 0.5);
    % markers for this channel (short red line spanning the trace)
    mine = strcmp({EEG.event.type}, sprintf('%s_%s', prefix, EEG.chanlocs(c).labels));
    xm = t(max(1, round(lat(mine))));
    for m = 1:numel(xm)
        plot([xm(m) xm(m)], [-base(c)-1.1*amp(c), -base(c)+1.1*amp(c)], 'r-', 'linewidth', 0.6);
    end
end
set(gca,'ytick', -base, 'yticklabel', {EEG.chanlocs(1:nch).labels});
ylim([-base(end)-1.6*amp(end), 1.6*amp(1)]);
xlabel('time (s)'); ylabel('channel'); title(ttl, 'interpreter','none');
xlim([t(1) t(end)]); grid on; box on;

if ~isempty(png)
    [pd,~,~] = fileparts(png);
    if ~isempty(pd) && ~exist(pd,'dir'), mkdir(pd); end
    try
        print(fig, '-dpng', '-r120', png);
        fprintf('[mark_slow_waves] wrote plot: %s\n', png);
    catch err
        warning('mark_slow_waves:PrintFailed', 'Could not write %s (%s).', png, err.message);
    end
end
close(fig);
end
