function y = formantShiftContour(x, Fs, tFrames, f0, semis, opts)
% Frame-by-frame version of formant_shift.m, usable as the autotune's pitch shifter.
%   x       : your voice (mono)
%   tFrames : frame times from the pitch detector (10 ms grid)
%   f0      : your pitch per frame in Hz (NaN = not pitched: passed through untouched)
%   semis   : correction per frame in semitones (from the correction curve in ayomide_play_song)
%
% formant_shift.m shifts ONE spectrum of the whole recording by one factor. A song
% changes pitch all the time, so here the same steps run on short overlapping
% frames (STFT), each with its own f0 and its own shift factor:
%   1. Buckets: the bins around each harmonic h*f0 (from (h-0.5)*f0 to (h+0.5)*f0).
%   2. Harmonic samples: the peak value of each bucket (as in formant_shift.m).
%   3. Envelope: your Lanczos windowed-sinc interpolation of those samples, in dB.
%   4. Move each bucket by whole bins so its harmonic lands at shiftFactor*h*f0.
%   5. Rescale each moved bucket so its peak sits on the ORIGINAL envelope (keeps formants).
%   6. Conjugate-symmetric rebuild + inverse FFT (your oneSidedToReal), overlap-add.
% New for frame-by-frame use: a phase correction per harmonic. Moving a bucket by
% whole bins changes its frequency inside one frame, but the next frame must continue
% the moved tone where the last one ended, otherwise neighbouring frames cancel each
% other (a rough, "phasey" sound). Each harmonic keeps a running phase that advances by
% its exact frequency change every hop (this also fixes the whole-bin rounding).
    if nargin < 6, opts = struct(); end
    def = struct( ...
        "frameLen",  4096, ...  % ~93 ms at 44.1 kHz: separates harmonics of low voices
        "hopLen",    512, ...   % 87.5% overlap: smooth changes between frames
        "lanczosA",  3, ...     % your lanczosA: sinc taps on each side of each harmonic sample
        "useDb",     true, ...  % your useDb: interpolate the envelope in dB
        "maxGainDb", 12);       % guard: a bucket is never scaled by more than +/-12 dB
    fn = fieldnames(def);
    for q = 1:numel(fn)
        if ~isfield(opts, fn{q}), opts.(fn{q}) = def.(fn{q}); end
    end

    x   = x(:);
    Nx  = numel(x);
    N   = opts.frameLen;
    hop = opts.hopLen;
    win = hann(N, "periodic");
    nBins = N/2 + 1;
    binHz = Fs / N;
    fBins = (0:nBins-1)' * binHz;
    fNyq  = Fs / 2;
    maxScale = 10^(opts.maxGainDb / 20);

    if ~any(~isnan(f0)) || numel(tFrames) < 2
        y = x;
        return;
    end
    f0Filled = fillmissing(f0, "nearest");

    xp = [zeros(N, 1); x; zeros(N, 1)];
    yp = zeros(size(xp));
    numFrames = floor((numel(xp) - N) / hop) + 1;

    phiC = zeros(0, 1);          % running phase of each moved harmonic (index = h)
    for m = 1:numFrames
        s   = (m-1) * hop + 1;
        idx = s:(s + N - 1);
        tc  = (s - 1 + N/2 - N) / Fs;                    % frame centre, in seconds of x

        Xfull = fft(xp(idx) .* win);
        Xc    = Xfull(1:nBins);

        % this frame's pitch and shift (nearest pitch frame; shift interpolated)
        voicedHere = interp1(tFrames, double(~isnan(f0)), tc, "nearest", 0) > 0.5;
        st = interp1(tFrames, semis, tc, "linear", 0);
        if ~voicedHere || isnan(st)
            Y = Xc;                                     % not pitched: untouched
            phiC(:) = 0;                                % next note starts fresh
        else
            fr = interp1(tFrames, f0Filled, tc, "linear", "extrap");
            shiftFactor = 2^(st / 12);
            [Y, phiC] = shiftOneFrame(Xc, fr, shiftFactor, fBins, binHz, fNyq, ...
                                      nBins, hop, Fs, phiC, opts, maxScale);
        end

        frameOut = oneSidedToReal(Y, N);
        yp(idx) = yp(idx) + frameOut .* win;
    end

    olaGain = sum(win .^ 2) / hop;                       % constant overlap-add gain
    y = yp(N + (1:Nx)) / olaGain;
end

% =====================================================================
function [Y, phiC] = shiftOneFrame(Xc, f0, shiftFactor, fBins, binHz, fNyq, nBins, hop, Fs, phiC, opts, maxScale)
% Steps 1-5 of formant_shift.m on one frame.
    H = floor(fNyq / f0 - 0.5);                          % every harmonic up to Nyquist
    if H < 1
        Y = Xc;
        return;
    end
    if numel(phiC) < H, phiC(end+1:H, 1) = 0; end
    mag = abs(Xc);

    % 1. buckets around each harmonic, and 2. their peak values / frequencies
    edges = ((1:H+1)' - 0.5) * f0;
    lo = ceil(edges(1:H) / binHz) + 1;
    hi = min(ceil(edges(2:H+1) / binHz), nBins);
    keepB = hi >= lo;
    peakVal  = zeros(H, 1);
    peakFreq = zeros(H, 1);
    for h = find(keepB)'
        [peakVal(h), i] = max(mag(lo(h):hi(h)));
        peakFreq(h) = fBins(lo(h) + i - 1);
    end
    harmAmp = peakVal;
    harmAmp(~keepB) = eps;

    % 3. envelope (your sincEnvelope), evaluated only where it is needed
    newPeakFreq = shiftFactor * peakFreq;
    envNew = sincEnvelope(newPeakFreq, f0, harmAmp, opts.lanczosA, opts.useDb);

    % 4-5. clear every bucket's original location, then move + rescale each bucket
    Y = Xc;
    Y(lo(1):hi(H)) = 0;
    for h = find(keepB)'
        b = (lo(h):hi(h))';
        dF = (shiftFactor - 1) * h * f0;                 % exact frequency change of harmonic h
        offset = round(dF / binHz);                      % whole-bin translation (as in your code)
        newIdx = b + offset;
        inRange = newIdx >= 2 & newIdx <= nBins;         % never write into DC; drop past Nyquist
        if ~any(inRange), continue; end

        if peakVal(h) > 0
            scale = min(max(envNew(h) / peakVal(h), 1/maxScale), maxScale);
        else
            scale = 1;
        end
        % phase: the bin move rotates the frame by pi*offset at its centre; undo that and
        % put the harmonic's running phase there instead, so frames join up seamlessly
        rot = exp(1j * (phiC(h) - pi * offset));
        Y(newIdx(inRange)) = Y(newIdx(inRange)) + scale * rot * Xc(b(inRange));
        phiC(h) = phiC(h) + 2 * pi * dF * hop / Fs;
    end
end

% =====================================================================
% Local functions copied unchanged from your formant_shift.m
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
