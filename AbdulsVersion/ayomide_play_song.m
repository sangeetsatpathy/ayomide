% ayomide_play_song.m
% Retunes my_vocals.wav to the original singer's melody (song_vocals.wav), then
% mixes it with the singer-free backing track (song_instrumental.wav).

% ---- Settings you can tweak ----
snapToNotes  = false; % false = follow her exact pitch curve (her slides and vibrato)
                      % true  = snap to the nearest semitone of her melody (hard "T-Pain" Auto-Tune)
retuneMs     = 40;   % how quickly corrections glide in (smaller = more robotic, larger = more natural)
vocalLevelDb = 2;    % your voice level relative to the instrumental (+3 = louder voice, -3 = quieter)
maxShiftSt   = 2.5;  % largest correction in semitones; bigger gaps are left alone (more = stronger autotune)
evenOutVoice = 0;    % 0 = keep your take's loud/soft as recorded, 1 = every phrase equally loud
keepVoiceOnTop = true; % lift your voice wherever the piano gets louder, so it never gets buried
duckPianoDb  = 2;    % how much the piano dips while you sing (0 = no dip)
pitchDetector = "autocorr"; % "autocorr" = detectPitchContour.m, "sieve" = detectPitchContourSieve.m
                            %   (the sieve is your pitchDetect.m: prime division, run frame by frame)
pitchShifter = "psola";     % "psola"   = psolaShift (bottom of this file)
                            % "formant" = formantShiftContour.m (your formant_shift.m, frame by frame)
                            %   "formant" (sangeetaudio) always uses the sieve pitch detector
compareShifters = true;     % also save the OTHER shifter's version to Downloads to compare

if pitchDetector == "sieve"
    detectPitch = @detectPitchContourSieve;
else
    detectPitch = @detectPitchContour;
end

% 1. Load both vocal tracks (resample your take if the sample rates differ)
[songVocals, Fs] = audioread("song_vocals.wav");
[myVocals, FsMe] = audioread("my_vocals.wav");
songVocals = mean(songVocals, 2);
myVocals   = mean(myVocals, 2);
if FsMe ~= Fs
    myVocals = resample(myVocals, Fs, FsMe);
end

% Remove DC offset and mic rumble (everything below 70 Hz). No clipping needed:
% the pitch tools are level-independent and levels are set in the final mix.
[b, a]   = butter(2, 70 / (Fs/2), "high");
myVocals = filtfilt(b, a, myVocals);

% 2. Line up your take with her melody (+/- 1.5 s). Your pitch contour is slid
% against hers, keeping the lag where the two melodies move together best.
% (Works even if you sang in another octave or key; falls back to loudness.)
hopA = round(0.01 * Fs);                    % detectPitchContour uses 10 ms frames
[fS, ~] = detectPitch(songVocals, Fs);
[fU, ~] = detectPitch(myVocals, Fs);
nF = min(numel(fS), numel(fU));
fS = fS(1:nF); fU = fU(1:nF);
maxLagF = 150;
bestScore = -inf; bestLag = NaN;
for lagF = -maxLagF:maxLagF
    if lagF >= 0
        u = [nan(lagF, 1); fU(1:end-lagF)];
    else
        u = [fU(1-lagF:end); nan(-lagF, 1)];
    end
    both = ~isnan(u) & ~isnan(fS);
    if nnz(both) < 50, continue; end
    score = abs(mean(exp(2j * pi * log2(fS(both) ./ u(both)))));  % 1 = melodies move in parallel
    if score > bestScore
        bestScore = score; bestLag = lagF;
    end
end
if isnan(bestLag)
    envS = sqrt(movmean(songVocals.^2, hopA)); envS = envS(1:hopA:end);
    envU = sqrt(movmean(myVocals.^2,   hopA)); envU = envU(1:hopA:end);
    nEnv = min(numel(envS), numel(envU));
    [c, lags] = xcorr(envS(1:nEnv) - mean(envS(1:nEnv)), envU(1:nEnv) - mean(envU(1:nEnv)), maxLagF);
    [~, iBest] = max(c);
    bestLag = lags(iBest);
end
offset = bestLag * hopA;
if offset > 0
    myVocals = [zeros(offset, 1); myVocals];
elseif offset < 0
    myVocals = myVocals(abs(offset)+1:end);
end
len = min(length(songVocals), length(myVocals));
songVocals = songVocals(1:len);
myVocals   = myVocals(1:len);
fprintf("Aligned your take by %+.0f ms.\n", 1000 * offset / Fs);

% 3-4. Pitch contours (10 ms frames, NaN = silence/unvoiced) and the correction curve
[shift, f0Me, f0Song, tFrames] = correctionCurve(detectPitch, songVocals, myVocals, Fs, ...
    snapToNotes, maxShiftSt, retuneMs);

% sangeetaudio (the formant shifter) always uses Sangeet's pitch detector (the sieve),
% so both of its halves - pitch detection and Fourier shift - are his.
needSangeet = pitchShifter == "formant" || compareShifters;
if pitchDetector == "sieve"
    shiftS = shift; f0MeS = f0Me; f0SongS = f0Song; tFramesS = tFrames;   % already the sieve
elseif needSangeet
    [shiftS, f0MeS, f0SongS, tFramesS] = correctionCurve(@detectPitchContourSieve, songVocals, myVocals, Fs, ...
        snapToNotes, maxShiftSt, retuneMs);
end

% 5. Pitch-shift your voice. Both shifters keep your vocal tone (formants):
%    PSOLA re-spaces one-pulse grains in time; the formant shifter moves each harmonic
%    in the spectrum and rescales it onto your original spectral envelope.
if needSangeet
    shiftWith = @(name) shiftVoiceBoth(name, myVocals, Fs, tFrames, f0Me, shift, tFramesS, f0MeS, shiftS);
else
    shiftWith = @(name) shiftVoice(name, myVocals, Fs, tFrames, f0Me, shift);
end
tunedVocals = shiftWith(pitchShifter);

% 6. Mix with the STEREO instrumental, level-matched, then export
[inst, FsInst] = audioread("song_instrumental.wav");
if FsInst ~= Fs
    inst = resample(inst, Fs, FsInst);
end
mixLen = min(length(tunedVocals), size(inst, 1));
inst = inst(1:mixLen, :);

% Both versions go through the exact same mix, so the only difference is the autotune
[finalMix, vocTunedOut] = mixWithBacking(tunedVocals(1:mixLen), inst, Fs, ...
    vocalLevelDb, evenOutVoice, keepVoiceOnTop, duckPianoDb);
[rawMix, vocRawOut] = mixWithBacking(myVocals(1:mixLen), inst, Fs, ...
    vocalLevelDb, evenOutVoice, keepVoiceOnTop, duckPianoDb);

sound(finalMix, Fs);
audiowrite("autotuned_cover.wav", finalMix, Fs);

% 7. Save with / without autotune to your Downloads folder (replaced on every run)
outDir = fullfile(getenv("USERPROFILE"), "Downloads");
if ~isfolder(outDir)
    outDir = pwd;
end
voiceScale = 0.9 / (max(abs([vocTunedOut; vocRawOut])) + 1e-12);  % same scale: fair A/B
audiowrite(fullfile(outDir, "All I Ask - with autotune.wav"),    finalMix, Fs);
audiowrite(fullfile(outDir, "All I Ask - without autotune.wav"), rawMix,   Fs);
audiowrite(fullfile(outDir, "All I Ask - my voice only, with autotune.wav"),    voiceScale * vocTunedOut, Fs);
audiowrite(fullfile(outDir, "All I Ask - my voice only, without autotune.wav"), voiceScale * vocRawOut,   Fs);
fprintf("Saved with/without autotune versions to %s\n", outDir);

% 8. Same autotune with the other pitch shifter, so you can hear PSOLA vs formant shift
if compareShifters
    if pitchShifter == "formant", otherShifter = "psola"; else, otherShifter = "formant"; end
    otherVocals = shiftWith(otherShifter);
    [otherMix, vocOtherOut] = mixWithBacking(otherVocals(1:mixLen), inst, Fs, ...
        vocalLevelDb, evenOutVoice, keepVoiceOnTop, duckPianoDb);
    % your formant_shift.m method is labelled "sangeetaudio", the PSOLA one "original autotune"
    if otherShifter == "formant", tag = "sangeetaudio"; else, tag = "original autotune"; end
    audiowrite(fullfile(outDir, "All I Ask - with autotune (" + tag + ").wav"), otherMix, Fs);
    audiowrite(fullfile(outDir, "All I Ask - my voice only, with autotune (" + tag + ").wav"), ...
        min(max(voiceScale * vocOtherOut, -1), 1), Fs);
    fprintf("Also saved the %s version for comparison.\n", tag);
end
disp("Done! Playing autotuned_cover.wav.");


% =====================================================================
function y = shiftVoiceBoth(name, x, Fs, tF, f0, semis, tFS, f0S, semisS)
% Formant shifter (sangeetaudio) gets the sieve's contour; PSOLA gets the main one.
    if name == "formant"
        y = shiftVoice(name, x, Fs, tFS, f0S, semisS);
    else
        y = shiftVoice(name, x, Fs, tF, f0, semis);
    end
end

% =====================================================================
function [shift, f0Me, f0Song, tFrames] = correctionCurve(detectPitch, songVocals, myVocals, Fs, ...
    snapToNotes, maxShiftSt, retuneMs)
% Steps 3-4: both pitch contours, then the correction in semitones per frame.
[f0Song, tFrames] = detectPitch(songVocals, Fs);
[f0Me, ~]         = detectPitch(myVocals, Fs);

% 4. Correction curve in semitones, one value per frame
noteSong = 69 + 12 * log2(f0Song / 440);              % her melody as MIDI note numbers
noteSong = movmedian(noteSong, 11, "omitnan");        % ignore short piano-bleed blips
noteSong = fillmissing(noteSong, "previous", "MaxGap", 30); % hold her note through 300 ms gaps
if snapToNotes
    noteSong = round(noteSong);
end
noteMe = 69 + 12 * log2(f0Me / 440);

shift = nan(size(noteMe));
prev = 0; lastK = -inf;
for k = 1:numel(noteMe)
    if isnan(noteMe(k)) || isnan(noteSong(k))
        continue;
    end
    if k - lastK > 20
        prev = 0;              % new phrase: start from the nearest octave again
    end
    s = noteSong(k) - noteMe(k);
    s = s - 12 * round((s - prev) / 12);  % stay in the same octave as the last frame (no octave flips)
    if abs(s) > 7
        s = s - 12 * round(s / 12);       % fold into your octave: correct notes, not octaves
    end
    shift(k) = s; prev = s; lastK = k;
end
% Only correct small misses. A gap bigger than maxShiftSt is usually a different note
% you chose, or a piano note in her guide track, and forcing it sounds over-processed:
% corrections fade out over the next semitone.
shift = shift .* min(max(1 - (abs(shift) - maxShiftSt), 0), 1);
shift = fillmissing(shift, "previous", "MaxGap", 30);
shift(isnan(shift)) = 0;
shift = movmean(shift, max(1, round(retuneMs / 10)));   % retune speed
end

% =====================================================================
function y = shiftVoice(name, x, Fs, tFrames, f0, semis)
% Runs the chosen pitch shifter; both take the same pitch contour and correction curve.
    if name == "formant"
        y = formantShiftContour(x, Fs, tFrames, f0, semis);
    else
        y = psolaShift(x, Fs, tFrames, f0, semis);
    end
    y = y(:);
end


% =====================================================================
function [finalMix, vocOut] = mixWithBacking(voc, inst, Fs, vocalLevelDb, evenOutVoice, keepVoiceOnTop, duckPianoDb)
% Level your voice against the instrumental, keep it on top, and limit the result.
% vocOut is your voice exactly as it sits in the mix (for the voice-only files).

% Even out your loudness (like a compressor): quiet phrases are lifted toward your
% loud ones, so soft lines don't vanish under the piano. Silence is never boosted.
if evenOutVoice > 0
    phraseEnv = sqrt(movmean(voc.^2, round(0.3 * Fs)));
    singing   = phraseEnv > 10^(-35/20) * max(phraseEnv);
    target    = rms(voc(singing));
    g = ones(size(voc));
    g(singing) = (target ./ phraseEnv(singing)) .^ evenOutVoice;
    g = min(max(g, 10^(-6/20)), 10^(12/20));      % at most -6 dB cut / +12 dB lift
    g = movmean(g, round(0.2 * Fs));              % smooth gain changes (no pumping)
    voc = voc .* g;
end

% Set your voice level from the parts where you actually sing (silence would skew it)
vocEnv = sqrt(movmean(voc.^2, round(0.05 * Fs)));
active = vocEnv > 0.1 * max(vocEnv);
gain   = rms(inst(:)) * 10^(vocalLevelDb / 20) / (rms(voc(active)) + 1e-12);

% Keep your voice on top: the piano swells in the song's loud parts, so wherever it
% gets louder your voice is lifted with it (up to +9 dB) to stay vocalLevelDb above it,
% and the piano dips by duckPianoDb while you sing.
if keepVoiceOnTop
    rideWin   = round(0.3 * Fs);
    vEnv      = sqrt(movmean((gain * voc).^2, rideWin));
    pEnv      = sqrt(movmean(mean(inst, 2).^2, rideWin));
    singingNow = vEnv > 10^(-30/20) * max(vEnv);
    lift = ones(size(voc));
    lift(singingNow) = pEnv(singingNow) * 10^(vocalLevelDb / 20) ./ vEnv(singingNow);
    lift = movmean(min(max(lift, 1), 10^(6/20)), round(0.3 * Fs));
    voc  = voc .* lift;
    duck = 1 - (1 - 10^(-duckPianoDb / 20)) * movmean(double(singingNow), round(0.2 * Fs));
    inst = inst .* duck;
end

finalMix = gain * voc + inst;   % mono voice in the center of the stereo backing track

% Loudness: scale so only the rarest peaks (piano hits) go past 0.7, then round
% those off with a soft limiter instead of letting one peak make the whole song quiet
sortedAbs = sort(abs(finalMix(:)));
finalMix  = 0.7 * finalMix / (sortedAbs(round(0.9995 * end)) + 1e-12);
knee = 0.7;
over = abs(finalMix) > knee;
finalMix(over) = sign(finalMix(over)) .* (knee + (1 - knee) * tanh((abs(finalMix(over)) - knee) / (1 - knee)));
vocOut = gain * voc;
end

% =====================================================================
function y = psolaShift(x, Fs, tFrames, f0, semis)
% Time-domain pitch-synchronous overlap-add (TD-PSOLA).
% Cuts the voice into one-pitch-period grains centred on each vocal-cord pulse,
% then re-spaces the grains closer (higher pitch) or further apart (lower pitch).
% Because each grain keeps its own waveform, your vocal tone (formants) is
% preserved, and unvoiced sounds (s, t, breaths) pass through untouched.
    x  = x(:);
    Nx = numel(x);
    voicedFrames = ~isnan(f0);
    if ~any(voicedFrames) || numel(tFrames) < 2
        y = x;
        return;
    end
    t      = (0:Nx-1)' / Fs;
    voiced = interp1(tFrames, double(voicedFrames), t, "nearest", 0) > 0.5;
    P      = Fs ./ interp1(tFrames, fillmissing(f0, "nearest"), t, "linear", "extrap");
    alpha  = 2 .^ (interp1(tFrames, semis, t, "linear", 0) / 12);
    uvHop  = round(0.005 * Fs);            % 5 ms grains where there is no pitch
    pulse  = movmean(x, 5);                % lightly smoothed waveform for pulse picking

    % Analysis marks: one per vocal-cord pulse when voiced, every 5 ms otherwise
    marks = zeros(ceil(Nx / 40) + 10, 1);
    K = 0; n = 1;
    while n <= Nx
        K = K + 1; marks(K) = n;
        if voiced(n)
            p  = P(n);
            lo = round(n + 0.75 * p);
            hi = min(round(n + 1.25 * p), Nx);
            if lo > Nx, break; end
            [~, j] = max(pulse(lo:hi));
            n = lo + j - 1;
        else
            n = n + uvHop;
            if n <= Nx && voiced(n)      % entering a note: snap to its first pulse
                hi = min(n + round(P(n)) - 1, Nx);
                [~, j] = max(pulse(n:hi));
                n = n + j - 1;
            end
        end
    end
    marks = marks(1:K);
    isV   = voiced(marks);

    % Synthesis: walk forward at the NEW pitch period, copying the nearest grain
    y  = zeros(Nx, 1);
    ts = marks(1); k = 1;
    while K >= 2 && ts <= Nx
        while k < K && abs(marks(k+1) - ts) <= abs(marks(k) - ts)
            k = k + 1;
        end
        ta = marks(k);
        if k > 1, Lh = ta - marks(k-1); else, Lh = marks(2) - marks(1); end
        if k < K, Rh = marks(k+1) - ta; else, Rh = Lh; end
        if isV(k), a = alpha(ta); else, a = 1; end

        w   = [0.5 - 0.5*cos(pi*(0:Lh-1)'/Lh); 0.5 + 0.5*cos(pi*(0:Rh)'/Rh)];
        src = (ta-Lh:ta+Rh)';
        dst = round(ts) + (-Lh:Rh)';
        ok  = src >= 1 & src <= Nx & dst >= 1 & dst <= Nx;
        y(dst(ok)) = y(dst(ok)) + min(1, 1/a) * x(src(ok)) .* w(ok);

        if k == K, break; end
        ts = ts + Rh / a;
    end
end
