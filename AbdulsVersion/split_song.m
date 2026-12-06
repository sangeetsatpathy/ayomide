% 1. Load your original stereo song and standardize to 44.1 kHz
[song, FsOrig] = audioread("AllIAsk.mp3");
Fs = 44100;
song = resample(song, Fs, FsOrig);

% Trim to the first 30 seconds so splitting & recording run fast (set to inf for full song)
clipSeconds = 30;   % keep equal to recordSeconds in ayomide_record_song.m
maxSamples  = min(size(song, 1), round(clipSeconds * Fs));
song        = song(1:maxSamples, :);

if size(song, 2) < 2
    error("AllIAsk.mp3 must be a stereo file (2 channels) to separate center vocals.");
end

L = song(:, 1);
R = song(:, 2);

% 2. Set up STFT Overlap-Add framing (2048-sample window, 75% overlap)
frameLen   = 2048;
hopLen     = 512;
win        = hann(frameLen, "periodic");
numSamples = length(L);

vocals = zeros(numSamples, 1);
instL  = zeros(numSamples, 1);
instR  = zeros(numSamples, 1);

% Symmetric frequency axis for the two bands
freqs     = (0:frameLen-1)' * (Fs / frameLen);
symFreqs  = min(freqs, Fs - freqs);
guideBand = double(symFreqs >= 110 & symFreqs <= 5000);   % her melody, for pitch tracking only
eraseBand = double(symFreqs >= 110 & symFreqs <= 12000);  % where her voice is erased from the
                                                          % instrumental (12 kHz catches her "s" sounds;
                                                          % below 110 Hz keeps the piano's low end)

% 3. Separate center-panned vocals and erase lead singer from instrumental
for startIdx = 1:hopLen:(numSamples - frameLen + 1)
    idx = startIdx:(startIdx + frameLen - 1);

    fL = fft(L(idx) .* win);
    fR = fft(R(idx) .* win);

    fMid  = 0.5 * (fL + fR); % Center-panned audio (lead vocals, kick, bass)
    fSide = 0.5 * (fL - fR); % Stereo-panned audio (piano, synths, reverb)

    % Soft spectral mask to isolate the center-panned vocal guide
    ratio      = abs(fSide) ./ (abs(fMid) + 1e-8);
    centerMask = max(0, 1 - 1.8 * ratio) .^ 2;
    vocalMask  = centerMask .* guideBand;

    % Erase the WHOLE center channel inside eraseBand (that is where her voice is);
    % what is panned left/right (piano, room) stays. The side signal goes into BOTH
    % channels with the same polarity: (L-R) and (R-L) would cancel each other on
    % laptop speakers, phones and Bluetooth, making the instrumental vanish.
    fVocal = fMid .* vocalMask;
    fInstL = fL .* (1 - eraseBand) + fSide .* eraseBand;
    fInstR = fR .* (1 - eraseBand) + fSide .* eraseBand;
    vocals(idx) = vocals(idx) + real(ifft(fVocal, "symmetric")) .* win;
    instL(idx)  = instL(idx)  + real(ifft(fInstL, "symmetric")) .* win;
    instR(idx)  = instR(idx)  + real(ifft(fInstR, "symmetric")) .* win;
end

% 4. Undo the constant overlap-add gain & normalize peak volume, then save synced stems
% (Dividing by a constant instead of a per-sample window sum avoids blow-ups at the edges.)
olaGain = sum(win .^ 2) / hopLen;
vocals  = vocals / olaGain;
inst    = [instL, instR] / olaGain;

vocals = vocals / (max(abs(vocals)) + 1e-8);
inst   = inst / (max(abs(inst(:))) + 1e-8);

audiowrite("song_vocals.wav", vocals, Fs);
audiowrite("song_instrumental.wav", inst, Fs);   % keep it STEREO: summing L+R cancels the piano

disp("Done! Saved synced song_vocals.wav and song_instrumental.wav.");
