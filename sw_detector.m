function sw_detector(cache_path, out_path, varargin)
%SW_DETECTOR  Run the Andrillon (wanderIM) slow-wave detector on a 128 Hz cache.
%
%   sw_detector(cache_path, out_path)
%   sw_detector(cache_path, out_path, 'Name',Value, ...)
%
%   Runs the Andrillon et al. (2021) pipeline steps 3-8 on ALL channels of a
%   preprocess_eeg.m cache and writes slow_Waves / all_Waves / thr_Wave to
%   out_path (MATLAB v7 .mat).  [MATLAB PORT]
%
%   Detection uses ``twalldetectnew_TA_v2.m`` (verbatim) by default.  If
%   'freq_band' is given, the parametrized ``twalldetectnew_TA_v2_band.m`` is
%   used instead, so any passband can be requested.
%
%   Name/Value options (defaults)
%     'freq_band'   []          passband e.g. [0.3 1.5]; [] = the verbatim
%                               detector's built-in [1 10] Hz
%     'stop_band'   [0.1 3.0]   stopband, used only when 'freq_band' is set
%     'max_posampl' 75          step 5: drop positive peak > this (uV)
%     'art_ampl'    150         step 6: drop within +/-1 s of |amp| > this (uV)
%     'max_freq'    7           step 7: drop waves faster than this (Hz)
%     'pct'         90          step 8: keep P2P above this percentile
%     'save_mat'    true        write the output .mat
%
%   The cache (prep struct) comes from PREPROCESS_EEG; time columns in
%   all_Waves are in samples at the ORIGINAL sampling rate (prep.orig_fs).
%
%   See also PREPROCESS_EEG, RUN_ANDRILON, TWALLDETECTNEW_TA_V2,
%   TWALLDETECTNEW_TA_V2_BAND.

%% ------------------------------------------------------------------
%% Options
opt = struct( ...
    'freq_band',   [], ...
    'stop_band',   [0.1 3.0], ...
    'max_posampl', 75, ...
    'art_ampl',    150, ...
    'max_freq',    7, ...
    'pct',         90, ...
    'save_mat',    true);
if mod(numel(varargin),2) ~= 0
    error('sw_detector:NameValue', 'Options must be given as Name/Value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~isfield(opt, name)
        error('sw_detector:UnknownOption', 'Unknown option "%s".', name);
    end
    opt.(name) = varargin{k+1};
end

if exist('OCTAVE_VERSION','builtin')
    pkg load signal      % filtfilt, cheb2ord, cheby2, resample
    pkg load statistics  % nanmean
    pkg load nan         % prctile
end

S = load(cache_path);
prep = S.prep;
temp_data = prep.data;      % channels x samples @ det_fs, uV, referenced
orig_fs   = prep.orig_fs;   % original sampling rate (time-unit bookkeeping)
det_fs    = prep.fs;        % 128 Hz detection sampling rate

%% STEPS 3-4 - band-pass + detection
if isempty(opt.freq_band)
    twa_results = twalldetectnew_TA_v2(temp_data, det_fs, 0);
else
    twa_results = twalldetectnew_TA_v2_band(temp_data, det_fs, 0, ...
                                            opt.freq_band, opt.stop_band);
end

%% Aggregate into all_Waves (15 columns)
all_Waves=[];
n=1; npr=1;
for nE=1:size(temp_data,1)
    negpkamp = cell2mat(twa_results.channels(nE).maxnegpkamp);
    if isempty(negpkamp), continue; end   % skip channels with no detected waves
    all_Waves=[all_Waves ; [repmat([n npr nE],length(abs(negpkamp)),1) abs(negpkamp)'+abs(cell2mat(twa_results.channels(nE).maxpospkamp))' ...
        cell2mat(twa_results.channels(nE).negzx)' ...
        cell2mat(twa_results.channels(nE).poszx)' ...
        cell2mat(twa_results.channels(nE).wvend)' ...
        cell2mat(twa_results.channels(nE).maxnegpk)' ...
        cell2mat(twa_results.channels(nE).maxnegpkamp)' ...
        cell2mat(twa_results.channels(nE).maxpospk)' ...
        cell2mat(twa_results.channels(nE).maxpospkamp)' ...
        cell2mat(twa_results.channels(nE).mxdnslp)' ...
        cell2mat(twa_results.channels(nE).mxupslp)' ...
        cell2mat(twa_results.channels(nE).maxampwn)' ...
        cell2mat(twa_results.channels(nE).minampwn)' ...
        ]];
end

% The detector was called with orig_fs = det_fs (the 128 Hz cache rate), so it
% returns time columns in det_fs samples. Convert them back to ORIGINAL-fs
% samples, matching ../detect_from_cache.m and the all_Waves time semantics
% (step 7 frequency below uses orig_fs).
time_cols = [5 6 7 8 10];   % start, posZX, end, neg peak pos, pos peak pos
if ~isempty(all_Waves)
    all_Waves(:,time_cols) = round(all_Waves(:,time_cols) * (orig_fs/det_fs));
end

% all_Waves columns: 1 subj | 2 seg | 3 elec | 4 Peak2Peak uV | 5 start | 6 posZX |
%   7 end | 8 negpeak pos | 9 negpeak amp | 10 pospeak pos | 11 pospeak amp |
%   12 down slope | 13 up slope | 14/15 max/min amp in +/-1 s window
%   (times in samples @ orig_fs; amplitudes uV)

%% STEPS 5-7 - exclusions
AmpCriterionIdx = 4;   % P2P column
if ~isempty(all_Waves)
    all_Waves(all_Waves(:,11)>opt.max_posampl,:)=[];
    all_Waves(all_Waves(:,14)>opt.art_ampl | abs(all_Waves(:,15))>opt.art_ampl,:)=[];
    all_freq=1./(abs((all_Waves(:,5)-all_Waves(:,7)))./orig_fs);
    all_Waves(all_freq>opt.max_freq,:)=[];
end

%% STEP 8 - keep top (100-pct)% Peak2Peak per electrode
slow_Waves=[];
thr_Wave = nan(1, size(temp_data,1));
for nE=1:size(temp_data,1)
    thisE_Waves=all_Waves(all_Waves(:,3)==nE,:);
    temp_p2p=thisE_Waves(:,AmpCriterionIdx);
    if isempty(temp_p2p), continue; end
    thr_Wave(nE)=prctile_compat(temp_p2p, opt.pct);
    slow_Waves=[slow_Waves ; thisE_Waves(temp_p2p>thr_Wave(nE),:)];
end

if opt.save_mat
    save(out_path,'slow_Waves','all_Waves','thr_Wave','-v7');
end
fprintf('[sw_detector] %s -> %d slow of %d detected -> %s\n', ...
    cache_path, size(slow_Waves,1), size(all_Waves,1), out_path);
