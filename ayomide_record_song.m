Fs = 44100;          % Sample rate in Hz
nBits = 16;          % Bits per sample
nChannels = 1;       % 1 for mono, 2 for stereo
recObj = audiorecorder(Fs, nBits, nChannels);

disp("Start singing.");
recordblocking(recObj, 5);
disp("Recording finished.");

audioData = getaudiodata(recObj); % Extract signal vector
writematrix(audioData, "andrewTest1.csv");