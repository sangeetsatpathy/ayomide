function [f0, tFrames, conf] = detectPitchContourSieve(audio, Fs, opts)
% Frame-by-frame version of the harmonic-sieve pitch detector (EE101A sieve script).
% Uses the same 10 ms frame grid as detectPitchContour, so the two are interchangeable.
%   f0   : pitch in Hz per frame (NaN = silent / not clearly pitched)
%   conf : fraction of the frame's harmonic energy the chosen f0 explains (0..1)
% opts (optional struct) exists so each fix can be switched off for testing.
    if nargin < 3, opts = struct(); end
    def = struct( ...
        "winMs",        80, ...         % analysis window (40 ms can't separate harmonics < ~100 Hz apart)
        "nfft",         2^15, ...       % zero-padded FFT -> 1.35 Hz bins, so the Hz-based filter widths work
        "window",       "hann", ...     % taper: stops each harmonic's leakage from filling the gaps
        "spikeMode",    "peaks", ...    % "peaks" = one spike per local spectral peak (works on real voices)
                                    ... % "deadzone" = original dead-zone segmentation (merges harmonics)
        "minPromDb",    6, ...          % "peaks": a harmonic must stand >= 6 dB above its surroundings
        "deadMode",     "relative", ... % dead threshold scales with the frame's loudness
        "deadValue",    0.05, ...       % ... = 5% of the frame's largest high-pass value
        "minExplained", 0.6, ...        % voicing: f0 must explain >= 60% of the harmonic energy
        "minHarmonics", 3, ...          % ... using at least 3 different harmonics (noise has 1-2 blobs)
        "gateFrac",     0.05, ...       % silence gate, relative to the loud parts of the track
        "carryPrev",    true, ...       % feed each frame's f0 to the next frame's octave check
        "cleanup",      true, ...       % octave repair, median smoothing, blip removal
        "wholeFile",    false);         % true = original behaviour: ONE f0 from one FFT of everything
    fn = fieldnames(def);
    for q = 1:numel(fn)
        if ~isfield(opts, fn{q}), opts.(fn{q}) = def.(fn{q}); end
    end

    audio = mean(audio, 2);
    audio = audio - mean(audio);

    % ---- Your original parameters (same meaning as in the single-shot script) ----
    lowpassWidthHz      = 20;
    highpassWidthHz1    = 10;
    sustainedDeadZoneHz = 20;
    params.fMin          = 80;
    params.fMax          = 1000;
    params.fCeil         = 3000;
    params.tolFrac       = 0.1;
    params.tolCents      = 50;
    params.minGain       = 0.03;
    params.lambda        = 0.1;
    params.lowHarmWeight = true;

    % ---- Frame grid identical to detectPitchContour ----
    frameLen  = round(0.04 * Fs);
    hopLen    = round(0.01 * Fs);
    numFrames = max(floor((length(audio) - frameLen) / hopLen) + 1, 0);
    tFrames   = ((0:numFrames-1)' * hopLen + frameLen/2) / Fs;
    f0   = nan(numFrames, 1);
    conf = zeros(numFrames, 1);

    winLen = round(opts.winMs / 1000 * Fs);
    if opts.wholeFile
        winLen = numel(audio);            % one window spanning the whole recording
        numFrames = min(numFrames, 1);    % compute once, copy to every frame below
    end
    if opts.window == "hann"
        win = hann(winLen, "periodic");
    else
        win = ones(winLen, 1);
    end
    nfft  = max(opts.nfft, winLen);
    binHz = Fs / nfft;
    nKeep = min(floor(nfft/2) + 1, floor(1.25 * params.fCeil / binHz) + 1);  % only need up to ~fCeil
    f     = (0:nKeep-1)' * binHz;
    lowpassWindowLength   = hzToOddBins(lowpassWidthHz, binHz);
    highpassWindowLength1 = hzToOddBins(highpassWidthHz1, binHz);

    pad    = winLen;
    padded = [zeros(pad, 1); audio; zeros(pad, 1)];

    frameRms = zeros(numFrames, 1);
    for i = 1:numFrames
        frameRms(i) = rms(audio((i-1)*hopLen + (1:frameLen)));
    end
    sortedRms = sort(frameRms);
    gate = opts.gateFrac * sortedRms(max(1, round(0.95 * numFrames)));

    prevF0 = NaN;
    for i = 1:numFrames
        if frameRms(i) <= gate
            prevF0 = NaN;
            continue;
        end
        startIdx = (i-1)*hopLen + round(frameLen/2) - floor(winLen/2) + 1;  % window centred on the frame
        seg = padded(pad + startIdx + (0:winLen-1));

        X    = fft(seg .* win, nfft);
        Xmag = 2 * abs(X(1:nKeep)) / sum(win);

        if opts.spikeMode == "peaks"
            [spikeWindowsIdx, peakCenters] = findHarmonicPeaks(f, Xmag, binHz, 2 * Fs / winLen, params, opts.minPromDb);
        else
            XmagLowpass   = movmean(Xmag, lowpassWindowLength, 1);
            XmagHighpass1 = slidingHighpass(XmagLowpass, highpassWindowLength1);
            if opts.deadMode == "relative"
                deadThreshold = opts.deadValue * max(abs(XmagHighpass1));
            else
                deadThreshold = opts.deadValue;
            end
            [~, spikeWindowsIdx] = findSpikeWindows(f, XmagHighpass1, deadThreshold, sustainedDeadZoneHz);
        end
        if isempty(spikeWindowsIdx)
            prevF0 = NaN;
            continue;
        end
        [spikeEnergies, spikeCenters] = spikeEnergyAndCenter(f, Xmag, spikeWindowsIdx);
        if opts.spikeMode == "peaks"
            spikeCenters = peakCenters;      % sub-bin peak positions are more precise than centroids
        end
        F = findTallestSpikeCenter(f, Xmag, spikeWindowsIdx, spikeCenters, params);

        if opts.carryPrev, p = prevF0; else, p = NaN; end
        [est, ~, ~, matchedIdx] = estimateF0(spikeCenters, spikeEnergies, F, p, params);

        if opts.spikeMode == "peaks"
            % voicing = share of ALL energy in the pitch range that sits on the matched harmonics
            band    = f >= params.fMin & f <= params.fCeil;
            conf(i) = sum(spikeEnergies(matchedIdx)) / max(sum(Xmag(band).^2), eps);
        else
            usable  = spikeCenters <= params.fCeil & spikeEnergies > 0;
            conf(i) = sum(spikeEnergies(matchedIdx)) / max(sum(spikeEnergies(usable)), eps);
        end
        nHarm   = numel(unique(round(spikeCenters(matchedIdx) / est)));
        if ~isnan(est) && conf(i) >= opts.minExplained && nHarm >= opts.minHarmonics
            f0(i)  = est;
            prevF0 = est;
        else
            prevF0 = NaN;
        end
    end

    if opts.wholeFile
        seg  = audio .* win;
        X    = fft(seg, nfft);
        Xmag = 2 * abs(X(1:nKeep)) / sum(win);
        XmagHighpass1 = slidingHighpass(movmean(Xmag, lowpassWindowLength, 1), highpassWindowLength1);
        if opts.deadMode == "relative"   % same as pitchDetect.m: deadThresholdRel * max
            deadThreshold = opts.deadValue * max(abs(XmagHighpass1));
        else
            deadThreshold = opts.deadValue;
        end
        [~, sIdx] = findSpikeWindows(f, XmagHighpass1, deadThreshold, sustainedDeadZoneHz);
        [E, C] = spikeEnergyAndCenter(f, Xmag, sIdx);
        est = estimateF0(C, E, findTallestSpikeCenter(f, Xmag, sIdx, C, params), NaN, params);
        numFrames = numel(tFrames);
        f0 = repmat(est, numFrames, 1);
        conf = ones(numFrames, 1);
        return;
    end

    if opts.cleanup
        f0 = cleanUpContour(f0);
    end
end

% =====================================================================
% Replacement spike finder: one spike per harmonic peak
% =====================================================================
function [winIdx, centers] = findHarmonicPeaks(f, Xmag, binHz, lobeHz, params, minPromDb)
% Every local maximum of the dB spectrum that stands minPromDb above its
% surroundings, within 50 dB of the frame's strongest peak, is one harmonic.
% Unlike the dead-zone search, this still separates harmonics when the spectrum
% never drops to "dead" between them (noise floor, room sound, vibrato smear).
    magDb = 20 * log10(Xmag + 1e-12);
    minDist = max(1, round(0.5 * params.fMin / binHz));
    [~, locs] = findpeaks(magDb, "MinPeakProminence", minPromDb, "MinPeakDistance", minDist);
    inBand = f(locs) >= 0.8 * params.fMin & f(locs) <= params.fCeil;
    locs = locs(inBand);
    if isempty(locs)
        winIdx = zeros(0, 2); centers = zeros(0, 1);
        return;
    end
    locs = locs(magDb(locs) > max(magDb(locs)) - 50);
    centers = f(locs);
    for q = 1:numel(locs)                       % parabolic interpolation in dB
        L = locs(q);
        if L > 1 && L < numel(magDb)
            a = magDb(L-1); b = magDb(L); c = magDb(L+1);
            den = a - 2*b + c;
            if den < 0, centers(q) = f(L) + 0.5 * (a - c) / den * binHz; end
        end
    end
    half   = max(1, round(lobeHz / binHz));      % main-lobe half-width of the window
    winIdx = [max(1, locs - half), min(numel(f), locs + half)];
end

% =====================================================================
% Contour clean-up (same as detectPitchContour)
% =====================================================================
function f0 = cleanUpContour(f0)
    voiced = ~isnan(f0);
    lf  = log2(f0);
    med = movmedian(lf, 15, "omitnan");
    lf(lf - med >  0.75) = lf(lf - med >  0.75) - 1;
    lf(lf - med < -0.75) = lf(lf - med < -0.75) + 1;
    lf  = movmedian(lf, 5, "omitnan");
    lf(~voiced) = NaN;
    d      = diff([false; voiced; false]);
    starts = find(d == 1);
    stops  = find(d == -1) - 1;
    for s = 1:numel(starts)
        if stops(s) - starts(s) + 1 < 3
            lf(starts(s):stops(s)) = NaN;
        end
    end
    f0 = 2 .^ lf;
end

% =====================================================================
% Your original local functions (unchanged)
% =====================================================================
function y = slidingHighpass(x, windowLength)
y = x - movmean(x, windowLength, 1);
end

function n = hzToOddBins(widthHz, binHz)
n = round(widthHz / binHz);
if mod(n, 2) == 0
    n = n + 1;
end
n = max(n, 1);
end

function [spikeWindowsHz, spikeWindowsIdx] = findSpikeWindows(f, x, deadThreshold, sustainedDeadZoneHz)
f = f(:);
x = abs(x(:));
n = numel(x);
spikeWindowsHz = zeros(n, 2);
spikeWindowsIdx = zeros(n, 2);
numSpikes = 0;
if n == 0
    spikeWindowsHz = zeros(0, 2);
    spikeWindowsIdx = zeros(0, 2);
    return
end
inSpike = false;
spikeStartIdx = NaN;
deadRunStartIdx = NaN;
for k = 1:n
    isDead = x(k) <= deadThreshold;
    if ~inSpike
        if ~isDead
            inSpike = true;
            spikeStartIdx = k;
        end
    else
        if isDead
            if isnan(deadRunStartIdx)
                deadRunStartIdx = k;
            end
            if f(k) - f(deadRunStartIdx) >= sustainedDeadZoneHz
                spikeEndIdx = deadRunStartIdx - 1;
                if spikeEndIdx >= spikeStartIdx
                    numSpikes = numSpikes + 1;
                    spikeWindowsIdx(numSpikes, :) = [spikeStartIdx, spikeEndIdx];
                    spikeWindowsHz(numSpikes, :) = [f(spikeStartIdx), f(spikeEndIdx)];
                end
                inSpike = false;
                spikeStartIdx = NaN;
                deadRunStartIdx = NaN;
            end
        else
            deadRunStartIdx = NaN;
        end
    end
end
if inSpike
    numSpikes = numSpikes + 1;
    spikeWindowsIdx(numSpikes, :) = [spikeStartIdx, n];
    spikeWindowsHz(numSpikes, :) = [f(spikeStartIdx), f(n)];
end
spikeWindowsHz = spikeWindowsHz(1:numSpikes, :);
spikeWindowsIdx = spikeWindowsIdx(1:numSpikes, :);
end

function [energies, centers] = spikeEnergyAndCenter(f, Xmag, spikeWindowsIdx)
m = Xmag(:, 1);
nSpikes = size(spikeWindowsIdx, 1);
energies = zeros(nSpikes, 1);
centers = zeros(nSpikes, 1);
for s = 1:nSpikes
    idx = spikeWindowsIdx(s, 1):spikeWindowsIdx(s, 2);
    p = m(idx).^2;
    energies(s) = sum(p);
    if energies(s) > 0
        centers(s) = sum(f(idx) .* p) / energies(s);
    else
        centers(s) = mean(f(idx));
    end
end
end

function F = findTallestSpikeCenter(f, Xmag, spikeWindowsIdx, spikeCenters, params)
m = Xmag(:, 1);
bestVal = -Inf;
bestIdx = NaN;
for i = 1:numel(f)
    if f(i) >= params.fMin && f(i) <= params.fCeil && m(i) > bestVal
        bestVal = m(i);
        bestIdx = i;
    end
end
if isnan(bestIdx)
    F = NaN;
    return
end
F = f(bestIdx);
inWin = find(spikeWindowsIdx(:, 1) <= bestIdx & spikeWindowsIdx(:, 2) >= bestIdx, 1);
if ~isempty(inWin)
    F = spikeCenters(inWin);
end
end

function [f0, bestScore, k, matchedIdx] = estimateF0(spikeCenters, spikeEnergies, F, prevF0, params)
f0 = NaN; bestScore = -Inf; k = 1; matchedIdx = [];
if isnan(F) || isempty(spikeCenters)
    return
end
keep = spikeCenters <= params.fCeil & spikeEnergies > 0;
keepIdx = find(keep);
fc = spikeCenters(keep);
Eraw = spikeEnergies(keep);
if isempty(fc)
    return
end
if params.lowHarmWeight
    E = Eraw .* sqrt(params.fMin ./ fc);
else
    E = Eraw;
end
totalE = sum(E);

current = F;
[bestScore, ~, ~, ~] = scoreCandidate(current, fc, E, totalE, params);

while true
    P = primes(floor(current / params.fMin));
    if isempty(P)
        break
    end
    candScores = zeros(size(P));
    candAllMatched = false(size(P));
    for i = 1:numel(P)
        [candScores(i), m] = scoreCandidate(current / P(i), fc, E, totalE, params);
        candAllMatched(i) = all(m);
    end
    [bestCandScore, iBest] = max(candScores);
    gain = (bestCandScore - bestScore) / totalE;
    if gain < params.minGain && current <= params.fMax
        break
    end
    current = current / P(iBest);
    k = k * P(iBest);
    bestScore = bestCandScore;
    if candAllMatched(iBest)
        break
    end
end

if current < params.fMin || current > params.fMax
    f0 = NaN;
    return
end

[~, matched, h] = scoreCandidate(current, fc, E, totalE, params);
w = Eraw(matched);
hm = h(matched);
fm = fc(matched);
if ~isempty(fm)
    f0 = sum(w .* hm .* fm) / sum(w .* hm.^2);
else
    f0 = current;
end

bestScore = scoreCandidate(f0, fc, E, totalE, params);

if ~isnan(prevF0)
    centsFromDouble = abs(1200 * log2(f0 / (2 * prevF0)));
    centsFromHalf = abs(1200 * log2(f0 / (0.5 * prevF0)));
    alt = NaN;
    if centsFromDouble <= params.tolCents
        alt = f0 / 2;
    elseif centsFromHalf <= params.tolCents
        alt = f0 * 2;
    end
    if ~isnan(alt) && alt >= params.fMin && alt <= params.fMax
        altScore = scoreCandidate(alt, fc, E, totalE, params);
        if altScore >= bestScore - 0.1 * abs(bestScore)
            f0 = alt;
            bestScore = altScore;
        end
    end
end

if f0 < params.fMin || f0 > params.fMax
    f0 = NaN;
    matchedIdx = [];
    return
end

[~, matched] = scoreCandidate(f0, fc, E, totalE, params);
matchedIdx = keepIdx(matched);
end

function [score, matched, h, emptySlots] = scoreCandidate(c, fc, E, totalE, params)
H = floor(min(params.fCeil, max(fc)) / c + params.tolFrac);
h = round(fc / c);
valid = h >= 1 & h <= H;
offset = inf(size(fc));
offset(valid) = abs(fc(valid) / c - h(valid));
matched = valid & offset <= params.tolFrac;
capturedE = sum(E(matched));
filledSlots = numel(unique(h(matched)));
emptySlots = H - filledSlots;
score = capturedE - params.lambda * emptySlots * (totalE / numel(fc));
end
