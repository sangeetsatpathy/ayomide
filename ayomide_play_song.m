audioData = readmatrix("audioNumbers.csv");
Fs = 44100;             % Must match the original recording sample rate
sound(audioData, Fs);

t = (0:size(audioData,1)-1) / Fs;

plot(t, audioData)
xlabel("Time (s)")
ylabel("Amplitude")
title("Audio Signal Over Time")
grid on

%%%%%%%%%%%
% Frequency-domain plot
L = size(audioData,1);
cutoffHz = 3000;

Y = fft(audioData);

P2 = abs(Y / L); % fft 1/N thing
P1 = P2(1:floor(L/2)+1, :); %selecting the positive half of the spectrum
P1(2:end-1, :) = 2 * P1(2:end-1, :);

f = Fs * (0:floor(L/2)) / L;
P1(f > cutoffHz) = 0;

figure
plot(f, P1)
xlabel("Frequency (Hz)")
ylabel("Magnitude")
title("Single-Sided Amplitude Spectrum")
grid on
xlim([0 cutoffHz])
