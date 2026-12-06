% formantShift.m
% Formant-preserving pitch shift of the whole recording, with a real audio
% output. Run AFTER pitchDetect.m: it uses these workspace variables from it:
%   X, Xmag, f, Fs, L, nOneSided, f0, spikeWindowsIdx, spikeCenters, params
%
% Steps
%   1. Peak value of every spike window (bucket).
%   2. Harmonic samples at h*f0 for EVERY harmonic up to envCeilHz: the bucket
%      peak where a bucket exists, otherwise the largest value near h*f0.
%   3. Envelope: windowed-sinc (Lanczos) interpolation of those samples, in dB.
%   4. Move each bucket: its complex bins (magnitude AND phase together) are
%      translated so its peak lands at shiftFactor * (old peak frequency).
%   5. Scale each moved bucket so its peak sits on the original envelope.
%   6. Rebuild the negative-frequency half as the conjugate mirror, inverse
%      FFT, and write the real result to a .wav file.
%
% Why translate instead of stretch: stretching a spike's complex bins also
% squeezes it in time (the "sped-up tape" effect). Translating the whole spike
% by a fixed number of bins changes its frequency but keeps its duration and
% its internal phase pattern, so it stays one clean tone.

shiftFactor = 1.25;     % multiply each spike's frequency by this (>1 = higher)
lanczosA = 3;           % sinc taps used on each side of each harmonic sample
useDb = true;           % interpolate the envelope in dB (avoids negative ringing)
envCeilHz = f(end);     % sample harmonics of f0 up to this frequency (Nyquist)
outFile = "shifted2.wav";

if isnan(f0)
    error("formantShift: no f0 was detected, so there is nothing to shift.");
end

mag = Xmag(:, 1);                 % scaled one-sided magnitude (for the envelope)
Xc = X(1:nOneSided, 1);           % raw one-sided COMPLEX spectrum (for audio)
nBins = nOneSided;
binHz = Fs / L;
nb = size(spikeWindowsIdx, 1);

% ---------------------------------------------------------------------
% 1. Peak value and peak frequency of each bucket
% ---------------------------------------------------------------------
peakVal = zeros(nb, 1);
peakIdx = zeros(nb, 1);
for b = 1:nb
    idx = spikeWindowsIdx(b, 1):spikeWindowsIdx(b, 2);
    [peakVal(b), i] = max(mag(idx));
    peakIdx(b) = idx(i);
end
peakFreq = f(peakIdx);

% ---------------------------------------------------------------------
% 2. Harmonic samples at every h*f0 up to envCeilHz
% ---------------------------------------------------------------------
% A bucket belongs to harmonic h if its center is within tolFrac of h*f0.
hOfBucket = round(spikeCenters / f0);
isHarm = hOfBucket >= 1 & abs(spikeCenters / f0 - hOfBucket) <= params.tolFrac;

H = floor(envCeilHz / f0);        % all proposed harmonics, not just detected ones
harmAmp = zeros(H, 1);
for h = 1:H
    bs = find(isHarm & hOfBucket == h);
    if ~isempty(bs)
        harmAmp(h) = max(peakVal(bs));       % detected: tallest bucket here
    else
        % Not detected: largest raw value within tolFrac*f0 of h*f0. Where the
        % voice has died out this is the noise floor, so the envelope falls
        % off naturally instead of being held flat.
        near = abs(f - h * f0) <= params.tolFrac * f0;
        if any(near)
            harmAmp(h) = max(mag(near));
        else
            [~, k] = min(abs(f - h * f0));
            harmAmp(h) = mag(k);
        end
    end
end

% ---------------------------------------------------------------------
% 3. Envelope by windowed-sinc interpolation
% ---------------------------------------------------------------------
envAt = @(fq) sincEnvelope(fq, f0, harmAmp, lanczosA, useDb);
envelope = envAt(f);              % on the full grid, for plots

% ---------------------------------------------------------------------
% 4-5. Move and rescale each bucket (complex bins)
% ---------------------------------------------------------------------
Y = Xc;                           % start from the original spectrum
Ynaive = Xc;                      % moved but NOT rescaled, for comparison
for b = 1:nb                      % clear every bucket's original location
    idx = spikeWindowsIdx(b, 1):spikeWindowsIdx(b, 2);
    Y(idx) = 0;
    Ynaive(idx) = 0;
end

newSpikeWindowsIdx = nan(nb, 2);
bucketScale = ones(nb, 1);
for b = 1:nb
    idx = (spikeWindowsIdx(b, 1):spikeWindowsIdx(b, 2))';
    newPeakFreq = shiftFactor * peakFreq(b);
    offset = round((newPeakFreq - peakFreq(b)) / binHz);   % whole-bin translation
    newIdx = idx + offset;

    inRange = newIdx >= 2 & newIdx <= nBins;   % never write into DC; drop past Nyquist
    if ~any(inRange)
        continue
    end
    idx = idx(inRange);
    newIdx = newIdx(inRange);

    % Target peak height from the original envelope at the new frequency.
    if isHarm(b)
        target = envAt(newPeakFreq);
    else
        % Not a harmonic (noise etc.): keep its level relative to the envelope.
        target = peakVal(b) * envAt(newPeakFreq) / envAt(peakFreq(b));
    end
    if peakVal(b) > 0
        bucketScale(b) = target / peakVal(b);
    end

    % A positive real scale changes magnitude only; phases are untouched.
    Y(newIdx) = Y(newIdx) + bucketScale(b) * Xc(idx);
    Ynaive(newIdx) = Ynaive(newIdx) + Xc(idx);
    newSpikeWindowsIdx(b, :) = [newIdx(1), newIdx(end)];
end
moved = ~isnan(newSpikeWindowsIdx(:, 1));
newSpikeWindowsIdx = newSpikeWindowsIdx(moved, :);
newSpikeWindowsHz = [f(newSpikeWindowsIdx(:, 1)), f(newSpikeWindowsIdx(:, 2))];

% ---------------------------------------------------------------------
% 6. Conjugate-symmetric rebuild and inverse FFT
% ---------------------------------------------------------------------
yOut = oneSidedToReal(Y, L);
yNaive = oneSidedToReal(Ynaive, L);

peakAbs = max(abs(yOut));
if peakAbs > 1                     % avoid clipping when writing the file
    yOut = yOut / peakAbs;
end
audiowrite(outFile, yOut, Fs);
fprintf("Shifted by x%.3f: f0 %.2f -> %.2f Hz, %d buckets moved, wrote %s\n", ...
    shiftFactor, f0, f0 * shiftFactor, nnz(moved), outFile);
% sound(yOut, Fs);                 % uncomment to listen

% ---------------------------------------------------------------------
% Plots (same magnitude scaling as Xmag)
% ---------------------------------------------------------------------
toMag = @(Z) scaleOneSided(abs(Z) / L, L);
magNaive = toMag(Ynaive);
magOut = toMag(Y);

xMax = min(2000, f(end));
figure

subplot(3,1,1)
plot(f, mag, 'b'); hold on
plot(f, envelope, 'r', 'LineWidth', 1.2)
hShow = (1:H)' * f0 <= xMax;
plot((find(hShow)) * f0, harmAmp(hShow), 'ko', 'MarkerFaceColor', 'k')
title(sprintf("Original spectrum, harmonic samples, and sinc envelope (f0 = %.1f Hz)", f0))
xlabel("Frequency (Hz)"); ylabel("Magnitude"); grid on; xlim([0 xMax]); hold off

subplot(3,1,2)
plot(f, magNaive, 'm'); hold on
plot(f, envelope, 'r', 'LineWidth', 1.2)
title(sprintf("Spikes moved x%.2f, not rescaled", shiftFactor))
xlabel("Frequency (Hz)"); ylabel("Magnitude"); grid on; xlim([0 xMax]); hold off

subplot(3,1,3)
plot(f, magOut, 'Color', [0 0.6 0.3]); hold on
yl = ylim;
for j = 1:size(newSpikeWindowsHz, 1)
    x1 = newSpikeWindowsHz(j, 1); x2 = newSpikeWindowsHz(j, 2);
    patch([x1 x2 x2 x1], [yl(1) yl(1) yl(2) yl(2)], [1 0.8 0.2], ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
plot(f, magOut, 'Color', [0 0.6 0.3])
plot(f, envelope, 'r', 'LineWidth', 1.2)
title("Formant-preserving: moved spikes rescaled onto the original envelope")
xlabel("Frequency (Hz)"); ylabel("Magnitude"); grid on; xlim([0 xMax]); hold off


% =====================================================================
% Local functions
% =====================================================================

function y = oneSidedToReal(Y, L)
% Rebuild the full spectrum from bins 0..floor(L/2) using conjugate symmetry
% (X[L-k] = conj(X[k])), then inverse FFT. The result is real.
Y = Y(:);
Y(1) = real(Y(1));                         % DC must be real
if rem(L, 2) == 0
    Y(end) = real(Y(end));                 % Nyquist bin must be real
    Yfull = [Y; conj(flipud(Y(2:end-1)))];
else
    Yfull = [Y; conj(flipud(Y(2:end)))];
end
y = ifft(Yfull);
imagResidual = max(abs(imag(y)));
if imagResidual > 1e-9 * max(abs(real(y)) + eps)
    warning("oneSidedToReal: imaginary residual %.3g (should be ~0)", imagResidual);
end
y = real(y);                               % strip rounding-level imaginary part
end

function M = scaleOneSided(M, L)
% Match pitchDetect's Xmag convention: double every bin except DC (and Nyquist).
M = M(:);
if rem(L, 2) == 0
    M(2:end-1) = 2 * M(2:end-1);
else
    M(2:end) = 2 * M(2:end);
end
end

function env = sincEnvelope(fq, f0, A, a, useDb)
% Windowed-sinc (Lanczos) interpolation of harmonic samples A(h) at h*f0,
% evaluated at frequencies fq. Interpolates in dB if useDb is true.
% Below harmonic 1 and above harmonic H the envelope is held at the edge value.
A = A(:);
H = numel(A);
if useDb
    s = 20 * log10(max(A, eps));
else
    s = A;
end
% Pad with edge values so points near the ends have neighbors on both sides.
hIdx = (1 - a):(H + a);
sPad = [repmat(s(1), a, 1); s; repmat(s(end), a, 1)];

x = fq(:) / f0;                 % position measured in harmonic numbers
x = min(max(x, 1), H);

num = zeros(size(x));
den = zeros(size(x));
for j = 1:numel(hIdx)
    d = x - hIdx(j);
    near = abs(d) < a;          % only nearby samples contribute (faster)
    if ~any(near), continue, end
    w = lanczosKernel(d(near), a);
    num(near) = num(near) + sPad(j) * w;
    den(near) = den(near) + w;
end
env = num ./ den;               % normalize so the weights sum to 1

if useDb
    env = 10 .^ (env / 20);
end
env = reshape(env, size(fq));
end

function w = lanczosKernel(d, a)
% sinc(d) * sinc(d/a) for |d| < a, else 0.
w = zeros(size(d));
in = abs(d) < a;
w(in) = normSinc(d(in)) .* normSinc(d(in) / a);
end

function y = normSinc(x)
% Normalized sinc, sin(pi x)/(pi x), without the Signal Processing Toolbox.
y = ones(size(x));
nz = x ~= 0;
y(nz) = sin(pi * x(nz)) ./ (pi * x(nz));
end