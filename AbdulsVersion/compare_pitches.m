% compare_pitches.m
% Prints the pitches behind both autotunes side by side, so you can see where they differ:
%   original autotune = autocorrelation detector (detectPitchContour) + PSOLA
%   sangeetaudio      = Sangeet's sieve detector (detectPitchContourSieve) + formant shift
% Run ayomide_play_song first (it is run for you if its results aren't in the workspace).

stepSec = 0.25;     % one printed row every 0.25 s (smaller = more rows)
onlyWhenSinging = true;  % false = also print rows where only Adele sings

if ~exist("f0SongS", "var") || ~exist("otherVocals", "var") || ~exist("tunedVocals", "var")
    ayomide_play_song;
end
if pitchShifter == "formant"
    vocSangeet = tunedVocals;  vocMine = otherVocals;
else
    vocSangeet = otherVocals;  vocMine = tunedVocals;
end

% What actually came out: both results measured with the SAME detector, so it is fair
[outMine, ~]    = detectPitchContour(vocMine, Fs);
[outSangeet, ~] = detectPitchContour(vocSangeet, Fs);

n = min([numel(tFrames), numel(f0Song), numel(f0SongS), numel(f0Me), numel(f0MeS), numel(outMine), numel(outSangeet)]);
herHz      = f0Song(1:n);                         % Adele, as my detector heard her
herHzS     = f0SongS(1:n);                        % Adele, as Sangeet's detector heard her
youMine    = f0Me(1:n);                          % your pitch, as my detector heard it
youSangeet = f0MeS(1:n);                         % your pitch, as Sangeet's detector heard it
tgtMine    = youMine    .* 2.^(shift(1:n)  / 12);   % where each autotune aimed
tgtSangeet = youSangeet .* 2.^(shiftS(1:n) / 12);
outMine    = outMine(1:n);
outSangeet = outSangeet(1:n);
t = tFrames(1:n);

% Hz -> note name, e.g. 261.6 -> "C4"; "-" when there is no pitch
noteNames = ["C","C#","D","D#","E","F","F#","G","G#","A","A#","B"];
nameOf = @(hz) noteName(hz, noteNames);
cents  = @(a, b) 1200 * log2(a ./ b);            % how far a is from b (100 cents = 1 semitone)
fmtHz  = @(hz) hzText(hz);

fprintf("\nYour pitch as each detector heard it, where each autotune aimed, and what came out.\n");
fprintf("diff = Sangeet's minus mine in cents (100 cents = 1 semitone). '-' = no pitch found.\n\n");
fprintf("  time | Adele: mine    Adele: Sangeet | you: mine      you: Sangeet   | aim: mine  aim: Sangeet | out: mine      out: Sangeet   | detect diff  out diff\n");
fprintf("-------+-------------------------------+--------------------------------+-------------------------+-------------------------------+---------------------\n");
step = max(1, round(stepSec / (t(2) - t(1))));
for k = 1:step:n
    rows = k:min(k + step - 1, n);               % median over the row's frames (steadier)
    m = @(v) median(v(rows), "omitnan");
    h = m(herHz); hs = m(herHzS); a = m(youMine); b = m(youSangeet);
    ta = m(tgtMine); tb = m(tgtSangeet); oa = m(outMine); ob = m(outSangeet);
    if all(isnan([h hs a b oa ob])), continue; end   % nobody singing: skip the row
    if onlyWhenSinging && isnan(a) && isnan(b), continue; end
    dDet = cents(b, a); dOut = cents(ob, oa);
    flag = "";
    if abs(dDet) > 50 || abs(dOut) > 50, flag = "  <-- differ"; end
    if abs(cents(hs, h)) > 50, flag = "  <-- heard Adele differently"; end
    if xor(isnan(a), isnan(b)), flag = "  <-- only one detector heard you"; end
    fprintf("%6.2f | %-14s %-14s | %-14s %-14s | %-10s %-12s | %-14s %-14s | %+8s %+9s%s\n", ...
        t(k), fmtHz(h) + " " + nameOf(h), fmtHz(hs) + " " + nameOf(hs), fmtHz(a) + " " + nameOf(a), fmtHz(b) + " " + nameOf(b), ...
        nameOf(ta), nameOf(tb), fmtHz(oa) + " " + nameOf(oa), fmtHz(ob) + " " + nameOf(ob), ...
        centsText(dDet), centsText(dOut), flag);
end

% ---- Summary ----
both = ~isnan(youMine) & ~isnan(youSangeet);
d = cents(youSangeet(both), youMine(both));
bothH = ~isnan(herHz) & ~isnan(herHzS); dH = cents(herHzS(bothH), herHz(bothH));
fprintf("\nSummary over %.0f s:\n", t(end));
fprintf("  frames with a pitch: mine %.0f%%, Sangeet's %.0f%%, both %.0f%%\n", ...
    100*mean(~isnan(youMine)), 100*mean(~isnan(youSangeet)), 100*mean(both));
fprintf("  where both heard you: agree within 50 cents %.0f%% of the time, an octave apart %.0f%%\n", ...
    100*mean(abs(d) < 50), 100*mean(abs(abs(d) - 1200) < 100));
okA = ~isnan(outMine) & ~isnan(tgtMine);  ea = cents(outMine(okA), tgtMine(okA));       ea = ea - 1200*round(ea/1200);
okB = ~isnan(outSangeet) & ~isnan(tgtSangeet); eb = cents(outSangeet(okB), tgtSangeet(okB)); eb = eb - 1200*round(eb/1200);
fprintf("  Adele, where both heard her: agree within 50 cents %.0f%%, an octave apart %.0f%% (this decides the aim)\n", ...
    100*mean(abs(dH) < 50), 100*mean(abs(abs(dH) - 1200) < 100));
fprintf("  result landed within 50 cents of its aim: mine %.0f%%, Sangeet's %.0f%%\n", ...
    100*mean(abs(ea) < 50), 100*mean(abs(eb) < 50));

% ---- Plot ----
figure("Name", "Pitch: mine vs Sangeet's");
subplot(2,1,1)
semilogy(t, herHz, "Color", [0.6 0.6 0.6], "LineWidth", 2); hold on
semilogy(t, herHzS, "Color", [1 0.7 0.7], "LineWidth", 1);
semilogy(t, youMine, "b.", "MarkerSize", 4);
semilogy(t, youSangeet, "r.", "MarkerSize", 4);
title("Your pitch as each detector heard it"); ylabel("Hz"); grid on
legend("Adele: my detector", "Adele: Sangeet's detector", "you: my detector", "you: Sangeet's detector", "Location", "best"); hold off
subplot(2,1,2)
semilogy(t, outMine, "b.", "MarkerSize", 4); hold on
semilogy(t, outSangeet, "r.", "MarkerSize", 4);
title("What came out of each autotune"); xlabel("time (s)"); ylabel("Hz"); grid on
legend("original autotune", "sangeetaudio", "Location", "best"); hold off


% =====================================================================
function s = noteName(hz, names)
    if isnan(hz), s = "-"; return; end
    midi = round(69 + 12 * log2(hz / 440));
    s = names(mod(midi, 12) + 1) + string(floor(midi / 12) - 1);
end

function s = hzText(hz)
    if isnan(hz), s = "-"; else, s = sprintf("%.0f Hz", hz); end
end

function s = centsText(c)
    if isnan(c), s = "-"; else, s = sprintf("%+.0f", c); end
end
