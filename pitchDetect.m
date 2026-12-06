audioData = readmatrix("audioNumbers.csv");
Fs = 44100;  % Must match the original recording sample rate
if isvector(audioData)
    audioData = audioData(:);
end
audioData = audioData(~any(isnan(audioData), 2), :);  % drop header/blank rows
audioData = mean(audioData, 2);   % mix multi-channel audio down to mono

% Filter widths in Hz, so they mean the same thing for any recording length.
% (Converted to an odd number of bins below, once the bin spacing is known.)
% Keep lowpassWidthHz well below the harmonic spacing (>= fMin = 80 Hz),
% or neighboring harmonics blur into one spike window.
lowpassWidthHz = 20;          % Larger = stronger lowpass on the spectrum
highpassWidthHz1 = 10;        % First differentiator-like high-pass stage
highpassWidthHz2 = 4;         % Second differentiator-like high-pass stage
%deadThreshold = 2e-6;
sustainedDeadZoneHz = 20;


% ---- Pitch detection parameters ----
params.fMin = 80;             % lowest allowed f0, Hz
params.fMax = 1000;           % highest allowed f0, Hz
params.fCeil = 3000;          % ignore harmonics above this frequency
params.tolFrac = 0.1;         % a spike matches harmonic h if |spike/c - h| <= tolFrac
                              % (tolerance as a fraction of the harmonic spacing)
params.tolCents = 50;         % tolerance for the octave check against prevF0
params.minGain = 0.03;        % min relative energy gain to accept a further division
params.lambda = 0.1;          % penalty weight per empty predicted harmonic slot
params.lowHarmWeight = true;  % weight lower-frequency spikes more heavily
prevF0 = NaN;                 % f0 from the previous frame (NaN if none)

deadThresholdRel = 0.05; 

L = size(audioData, 1);
t = (0:L-1)' / Fs;

% One-sided spectrum
X = fft(audioData, [], 1);
nOneSided = floor(L/2) + 1;
f = (0:nOneSided-1)' * (Fs / L);
Xmag = abs(X(1:nOneSided, :)) / L;
if L > 1
    if rem(L, 2) == 0
        scaleIdx = 2:nOneSided-1;
    else
        scaleIdx = 2:nOneSided;
    end
    Xmag(scaleIdx, :) = 2 * Xmag(scaleIdx, :);
end

% Convert filter widths from Hz to an odd number of bins (at least 1).
binHz = Fs / L;
lowpassWindowLength = hzToOddBins(lowpassWidthHz, binHz);
highpassWindowLength1 = hzToOddBins(highpassWidthHz1, binHz);
highpassWindowLength2 = hzToOddBins(highpassWidthHz2, binHz);
fprintf("Bin spacing %.3f Hz -> window lengths (bins): lowpass %d, highpass1 %d, highpass2 %d\n", ...
    binHz, lowpassWindowLength, highpassWindowLength1, highpassWindowLength2);


% Stage 1: lowpass on the spectrum
XmagLowpass = movmean(Xmag, lowpassWindowLength, 1);

% Stage 2: sliding-window high-pass filter on the lowpassed spectrum
XmagHighpass1 = slidingHighpass(XmagLowpass, highpassWindowLength1);


deadThreshold = deadThresholdRel * max(abs(XmagHighpass1(:, 1)));
% Find spike windows in one O(n) pass
[spikeWindowsHz, spikeWindowsIdx] = findSpikeWindows( ...
    f, XmagHighpass1, deadThreshold, sustainedDeadZoneHz);

% ---- Energy and center frequency of each spike window ----
% Energy = sum of squared magnitudes inside the window.
% Center = energy-weighted mean frequency inside the window.
[spikeEnergies, spikeCenters] = spikeEnergyAndCenter(f, Xmag, spikeWindowsIdx);
spikeWindows = [spikeWindowsHz, spikeEnergies];   % [lowHz, highHz, energy]

% ---- F: highest point of the original spectrum (O(n) pass) ----
% Restricted to [fMin, fCeil] so DC / rumble / hiss can't win.
F = findTallestSpikeCenter(f, Xmag, spikeWindowsIdx, spikeCenters, params);

% ---- Pitch detection ----
[f0, f0Score, kDiv, matchedIdx] = estimateF0( ...
    spikeCenters, spikeEnergies, F, prevF0, params);

fprintf("Tallest spike F = %.2f Hz\n", F);
fprintf("Estimated f0    = %.2f Hz (total divisor k = %d, score = %.3g)\n", ...
    f0, kDiv, f0Score);
fprintf("Matched %d of %d spikes below %d Hz\n", numel(matchedIdx), ...
    nnz(spikeCenters <= params.fCeil), params.fCeil);

% ---- Plots ----
figure
subplot(4,1,1)
plot(f, Xmag, 'b')
hold on
yl = ylim;
for k = 1:size(spikeWindowsHz, 1)
    x1 = spikeWindowsHz(k, 1);
    x2 = spikeWindowsHz(k, 2);
    patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], ...
        [1 0.8 0.2], ...
        'FaceAlpha', 0.2, ...
        'EdgeColor', 'none');
end
plot(f, Xmag, 'b')   % redraw spectrum on top of the shaded windows
title("Original One-Sided Spectrum")
xlabel("Frequency (Hz)")
ylabel("Magnitude")
grid on
xlim([0 min(1500, Fs/2)])
hold off

subplot(4,1,2)
plot(f, XmagLowpass)
title("Lowpassed Spectrum")
xlabel("Frequency (Hz)")
ylabel("Magnitude")
grid on
xlim([0 min(1500, Fs/2)])

subplot(4,1,3)
plot(f, XmagHighpass1)
title("High-Pass Stage 1")
xlabel("Frequency (Hz)")
ylabel("Magnitude")
grid on
xlim([0 min(1500, Fs/2)])
yline(0, ":k")

subplot(4,1,4)
plot(f, Xmag, 'b')
hold on
if ~isnan(f0)
    for h = 1:floor(min(params.fCeil, Fs/2) / f0)
        xline(h * f0, '--r');
    end
end
plot(spikeCenters(matchedIdx), zeros(size(matchedIdx)), 'g^', ...
    'MarkerFaceColor', 'g')
title(sprintf("Detected f0 = %.2f Hz (red = predicted harmonics, green = matched spikes)", f0))
xlabel("Frequency (Hz)")
ylabel("Magnitude")
grid on
xlim([0 min(1500, Fs/2)])
hold off


% =====================================================================
% Local functions
% =====================================================================

function y = slidingHighpass(x, windowLength)
y = x - movmean(x, windowLength, 1);
end

function n = hzToOddBins(widthHz, binHz)
% Number of spectrum bins spanning widthHz, rounded to the nearest odd
% integer (so the moving window is centered) and never less than 1.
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
% Total energy (sum of squared magnitude) and energy-weighted center
% frequency of each spike window. Uses the first channel of Xmag.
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
% O(n) pass for the tallest point of the original spectrum in [fMin, fCeil].
% If it falls inside a spike window, return that window's center frequency
% (more precise than a single bin); otherwise return the bin frequency.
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
% Sequential prime-division harmonic sieve.
%   spikeCenters, spikeEnergies : one entry per spike window
%   F      : center frequency of the tallest spike (some harmonic of f0)
%   prevF0 : previous frame's f0 (NaN if none)
% Returns f0 (NaN if no valid estimate), its score, the total divisor k,
% and the indices (into spikeCenters) of the spikes it explains.

f0 = NaN; bestScore = -Inf; k = 1; matchedIdx = [];
if isnan(F) || isempty(spikeCenters)
    return
end

% Only use spikes up to fCeil.
keep = spikeCenters <= params.fCeil & spikeEnergies > 0;
keepIdx = find(keep);
fc = spikeCenters(keep);
Eraw = spikeEnergies(keep);
if isempty(fc)
    return
end

% Weight each spike by its absolute frequency (lower = more trusted).
% The weight is fixed per spike, so it is the same for every candidate f0.
% (Weighting by harmonic number h would punish deeper divisions, because
% the same spike gets a larger h as the candidate gets lower.)
if params.lowHarmWeight
    E = Eraw .* sqrt(params.fMin ./ fc);
else
    E = Eraw;
end
totalE = sum(E);

% Step 1: start at the tallest spike.
current = F;
[bestScore, ~, ~, ~] = scoreCandidate(current, fc, E, totalE, params);

% Step 2: keep dividing by the best prime while it helps.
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
    % Always keep dividing while current is above fMax (it can't be f0 yet).
    if gain < params.minGain && current <= params.fMax
        break
    end

    current = current / P(iBest);
    k = k * P(iBest);
    bestScore = bestCandScore;

    if candAllMatched(iBest)   % this candidate explains every spike
        break
    end
end

% Step 4: range check on the sieve result.
if current < params.fMin || current > params.fMax
    f0 = NaN;
    return
end

% Step 5: weighted least-squares refinement over the matched spikes.
[~, matched, h] = scoreCandidate(current, fc, E, totalE, params);
w = Eraw(matched);
hm = h(matched);
fm = fc(matched);
if ~isempty(fm)
    f0 = sum(w .* hm .* fm) / sum(w .* hm.^2);
else
    f0 = current;
end

% Score the refined f0 so the octave check compares like with like.
bestScore = scoreCandidate(f0, fc, E, totalE, params);

% Step 6: octave check against the previous frame.
if ~isnan(prevF0)
    centsFromDouble = abs(1200 * log2(f0 / (2 * prevF0)));
    centsFromHalf = abs(1200 * log2(f0 / (0.5 * prevF0)));
    alt = NaN;
    if centsFromDouble <= params.tolCents
        alt = f0 / 2;     % we look an octave too high
    elseif centsFromHalf <= params.tolCents
        alt = f0 * 2;     % we look an octave too low
    end
    if ~isnan(alt) && alt >= params.fMin && alt <= params.fMax
        altScore = scoreCandidate(alt, fc, E, totalE, params);
        if altScore >= bestScore - 0.1 * abs(bestScore)
            f0 = alt;
            bestScore = altScore;
        end
    end
end

% Final range check after refinement.
if f0 < params.fMin || f0 > params.fMax
    f0 = NaN;
    matchedIdx = [];
    return
end

[~, matched] = scoreCandidate(f0, fc, E, totalE, params);
matchedIdx = keepIdx(matched);
end

function [score, matched, h, emptySlots] = scoreCandidate(c, fc, E, totalE, params)
% Score a candidate f0 c against the spikes (centers fc, weighted energies E).
% matched(i) is true if spike i is within tolFrac of the harmonic spacing
% from some harmonic h*c; h(i) is that harmonic number. Each spike matches
% at most one harmonic.
% Predicted harmonics stop at the highest detected spike, so quiet upper
% harmonics that fell below the detection threshold are not counted as empty.
H = floor(min(params.fCeil, max(fc)) / c + params.tolFrac);
h = round(fc / c);                        % nearest harmonic for each spike
valid = h >= 1 & h <= H;
offset = inf(size(fc));
offset(valid) = abs(fc(valid) / c - h(valid));
matched = valid & offset <= params.tolFrac;

capturedE = sum(E(matched));

filledSlots = numel(unique(h(matched)));
emptySlots = H - filledSlots;

score = capturedE - params.lambda * emptySlots * (totalE / numel(fc));
end