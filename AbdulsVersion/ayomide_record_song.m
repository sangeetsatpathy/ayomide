Fs = 44100;
nBits = 16;
nChannels = 1;
recordSeconds = 30;

% Play the singer-free backing track from split_song.m (run that first), NOT the
% original song - otherwise her voice leaks into your mic and gets "auto-tuned" too.
[backing, FsBacking] = audioread("AllIAsk.mp3");
if FsBacking ~= Fs
    backing = resample(backing, Fs, FsBacking);
end
backing = backing(1:min(size(backing, 1), recordSeconds * Fs), :);

% Records from whatever mic the computer is using right now (the Windows default input).
recObj = audiorecorder(Fs, nBits, nChannels);

disp("Put on headphones. Start singing.");
sound(backing, Fs);            % plays in your headphones (default output)
recordblocking(recObj, recordSeconds);
disp("Recording finished.");

audioData = getaudiodata(recObj);
audiowrite("my_vocals.wav", audioData, Fs);
