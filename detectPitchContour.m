function [f0, tFrames] = detectPitchContour(audio, Fs)
% Pitch (Hz) of a single voice in 40 ms windows every 10 ms. NaN = silent/unvoiced.
% Normalized autocorrelation, made robust for singing:
%   - 1 kHz low-pass so vocal formants can't masquerade as the pitch
%   - window-taper compensation so the true pitch-period peak isn't penalized
%   - picks the earliest peak that is nearly as strong as the best one
%     (the old "first peak above 0.3" rule grabbed formant ripples -> random notes)
%   - sub-sample (parabolic) lag interpolation for fine pitch accuracy
%   - octave-error repair, median smoothing, and removal of 1-2 frame blips
    audio = mean(audio, 2);
    audio = audio - mean(audio);
    [b, a] = butter(4, 1000 / (Fs/2));
    audio  = filtfilt(b, a, audio);

    frameLen  = round(0.04 * Fs); % 40 ms window
    hopLen    = round(0.01 * Fs); % 10 ms step size
    numFrames = max(floor((length(audio) - frameLen) / hopLen) + 1, 0);
    f0        = nan(numFrames, 1);
    tFrames   = ((0:numFrames-1)' * hopLen + frameLen/2) / Fs;

    minLag = round(Fs / 800); % highest pitch considered: 800 Hz
    maxLag = round(Fs / 70);  % lowest pitch considered:   70 Hz

    win  = hamming(frameLen);
    rWin = xcorr(win, maxLag, "coeff");
    rWin = max(rWin(maxLag+1:end), 0.2);   % taper of the window itself, lags 0..maxLag

    % Silence gate relative to the loud parts of THIS track (works at any recording level)
    frameRms = zeros(numFrames, 1);
    for i = 1:numFrames
        frameRms(i) = rms(audio((i-1)*hopLen + (1:frameLen)));
    end
    sortedRms = sort(frameRms);
    gate = 0.05 * sortedRms(max(1, round(0.95 * numFrames)));

    for i = 1:numFrames
        if frameRms(i) < gate || frameRms(i) == 0
            continue;
        end
        frame = audio((i-1)*hopLen + (1:frameLen)) .* win;

        r = xcorr(frame, maxLag, "coeff");
        r = r(maxLag+1:end) ./ rWin;           % lags 0..maxLag, taper-compensated
        seg = r(minLag+1:end);                  % lags minLag..maxLag

        [pks, locs] = findpeaks(seg);
        if isempty(pks) || max(pks) < 0.5        % not clearly periodic -> unvoiced
            continue;
        end
        j   = find(pks >= 0.85 * max(pks), 1);   % earliest strong peak
        loc = locs(j);
        d   = 0;
        if loc > 1 && loc < numel(seg)
            y1 = seg(loc-1); y2 = seg(loc); y3 = seg(loc+1);
            den = y1 - 2*y2 + y3;
            if den < 0
                d = 0.5 * (y1 - y3) / den;
            end
        end
        f0(i) = Fs / (minLag + loc - 1 + d);
    end

    % Clean-up in the log-frequency domain
    voiced = ~isnan(f0);
    lf  = log2(f0);
    med = movmedian(lf, 15, "omitnan");
    lf(lf - med >  0.75) = lf(lf - med >  0.75) - 1;   % octave-too-high blips
    lf(lf - med < -0.75) = lf(lf - med < -0.75) + 1;   % octave-too-low blips
    lf  = movmedian(lf, 5, "omitnan");
    lf(~voiced) = NaN;

    % Drop voiced runs shorter than 3 frames (30 ms) - they are noise, not notes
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
