# Reference-Guided Auto-Tune Studio: Project Frame and How to Use It

This project replaces the lead singer on `AllIAsk.mp3` with a pitch-corrected version of your own voice. MATLAB uses the original singer's melody as an invisible pitch blueprint, while her voice is erased from the final audio.

## Run order

| Step | Run | Needs | Makes |
|---|---|---|---|
| 1 | `split_song` | `AllIAsk.mp3` (stereo) | `song_instrumental.wav`, `song_vocals.wav` |
| 2 | `ayomide_record_song` | `song_instrumental.wav`, a mic, **headphones** | `my_vocals.wav` |
| 3 | `ayomide_play_song` | all three WAVs above | `autotuned_cover.wav` (stereo; also plays it), plus with/without-autotune files in Downloads |

To retune an existing take, skip step 2. Re-run step 3 after changing any of its settings.

## The files

### 1. `split_song.m`: erase the singer, extract the pitch blueprint
- Loads the first 30 s of the song (set `clipSeconds = inf` for the full song) and resamples it to 44.1 kHz.
- Builds a short-time spectrum (2048-sample Hann window, 75% overlap) and splits each frame into **mid** = (L+R)/2 and **side** = (L−R)/2. Her voice is panned to the center, so it lives in the mid.
- **Instrumental:** the entire mid channel is removed from **110 Hz to 12 kHz** (`eraseBand`), and the side, where most of the piano and room sound is, is kept. Below 110 Hz the piano's low end stays. The 12 kHz top edge catches her "s" sounds.
- **Vocal guide:** center-dominant bins from 110 Hz to 5 kHz (`guideBand`). Its only use is measuring her melody; it is never heard in the final mix.
- Overlap-add uses a constant gain (`olaGain`) rather than a per-sample window sum, so the edges don't blow up.

**Limitation:** her reverb is spread across left and right, so a faint trace of it can remain. Mid/side separation can't remove that.

### 2. `ayomide_record_song.m`: record your dry voice
- Plays **only the instrumental** in your headphones and records 30 s from the mic into `my_vocals.wav`.
- Wear headphones, otherwise the backing track leaks into the mic.
- Setting: `recordSeconds`.

### 3. `detectPitchContour.m`: pitch tracker (default)
`[f0, tFrames] = detectPitchContour(audio, Fs)` returns a pitch in Hz every 10 ms (40 ms windows). `NaN` means silent or unvoiced.

How it works:
1. Low-pass at 1 kHz, so the vowel's resonances don't fool the tracker.
2. Normalized autocorrelation, corrected for the window's taper.
3. Picks the **earliest peak that is at least 85% as strong as the best one**, between 70 and 800 Hz, and requires a peak of at least 0.5 to count as pitched.
4. Parabolic interpolation for sub-sample accuracy.
5. Silence gate set relative to the track's own loudness.
6. Clean-up: octave-error repair, 5-frame median smoothing, and removal of pitched runs shorter than 30 ms.

### 4. `detectPitchContourSieve.m`: your harmonic sieve, frame by frame (optional)
Same inputs and outputs as `detectPitchContour`, plus an optional third output `conf` (0 to 1, the share of the frame's energy the pitch explains). Your prime-division sieve, scoring, least-squares refinement and octave check are **unchanged**. These were added around them:

| Added | Why |
|---|---|
| 80 ms Hann window centered on each 10 ms frame | 40 ms can't separate harmonics of a low voice |
| Zero-padded FFT (32768 points, 1.35 Hz bins) | so your Hz-based filter widths become real bin counts |
| `spikeMode = "peaks"` (default): one spike per spectral peak at least 6 dB above its surroundings, located by parabolic interpolation | real spectra never go "dead" between harmonics, so dead-zone windows merge them |
| Relative dead threshold, 5% (`spikeMode = "deadzone"` only) | a fixed `2e-6` depends on recording level |
| Voicing check: matched harmonics must hold at least 60% of the band's energy, using at least 3 different harmonics | otherwise noise and silence get a pitch |
| `prevF0` carried from frame to frame | turns your octave check on |
| Same clean-up as `detectPitchContour` | smooth contour |

Options are passed as a struct, for example `detectPitchContourSieve(x, Fs, struct("spikeMode","deadzone"))`. Available options: `winMs`, `nfft`, `window`, `spikeMode`, `minPromDb`, `deadMode`, `deadValue`, `minExplained`, `minHarmonics`, `gateFrac`, `carryPrev`, `cleanup`. Setting `wholeFile = true` reproduces your original single-FFT behavior, including your relative dead threshold (`deadThresholdRel * max`), as in your latest `pitchDetect.m`.

### 5. `ayomide_play_song.m`: retune and mix
1. Loads both vocal tracks, resampling your take if its sample rate differs. A 70 Hz high-pass removes DC offset and rumble.
2. **Alignment (±1.5 s):** slides your pitch contour against hers and keeps the lag where the two melodies move together best. This works even if you sing in another octave or key. It falls back to matching loudness envelopes.
3. Pitch contours for both tracks.
4. **Correction curve:** her note is median-filtered over 110 ms (ignores piano blips) and held through gaps up to 300 ms. The correction is folded into your octave, so it fixes notes, not octaves; it stays continuous across frames (no octave flips) and glides in over `retuneMs`.
5. **Pitch shift**, chosen by `pitchShifter`:
   - `"psola"` (default; `psolaShift`, at the bottom of the file): cuts your voice into one-period grains centered on each vocal-cord pulse and re-spaces them. Your vocal tone is kept, and "s" and breath sounds pass through untouched.
   - `"formant"` (`formantShiftContour.m`): your `formant_shift.m` method, run frame by frame. See section 6 below.
6. **Mix:** your mono voice goes into the **stereo** instrumental. Its level is matched using only the parts where you sing. The mix is then scaled so only the rarest 0.05% of peaks exceed 0.7, and those are rounded off by a soft limiter. It plays the result and saves `autotuned_cover.wav`.
7. **With / without autotune:** your untuned take goes through the exact same mix (`mixWithBacking`, at the bottom of the file), so the autotune is the only difference. Four files are saved to your **Downloads** folder and replaced on every run:
   - `All I Ask - with autotune.wav` and `All I Ask - without autotune.wav`: full mixes with the instrumental.
   - `All I Ask - my voice only, with autotune.wav` and `All I Ask - my voice only, without autotune.wav`: just your voice, both at the same volume for a fair comparison.
8. **Shifter comparison** (`compareShifters = true`): the same autotune is also run with the *other* shifter, and saved to Downloads as `All I Ask - with autotune (sangeetaudio).wav` and `All I Ask - my voice only, with autotune (sangeetaudio).wav` ("sangeetaudio" = your `formant_shift.m` method). sangeetaudio always uses the sieve pitch detector (your `pitchDetect.m`), whatever `pitchDetector` is set to, so its pitch detection and its Fourier shift are both yours. On the latest take it lands 87% of frames within 50 cents of the target, versus 95% for the original autotune. The sieve finds pitch in fewer frames (47% vs 56%), and frames without a pitch are left untouched. If `pitchShifter = "formant"`, the extra files say `(original autotune)` instead.

Settings at the top:

| Setting | Default | Effect |
|---|---|---|
| `snapToNotes` | `false` | `false` follows her exact pitch curve; `true` snaps to the nearest semitone (hard "T-Pain" sound) |
| `retuneMs` | `40` | glide time for corrections: smaller sounds more robotic, larger more natural |
| `vocalLevelDb` | `2` | your voice level relative to the instrumental (`+3` = louder voice) |
| `maxShiftSt` | `2.5` | largest correction in semitones; bigger gaps are left alone |
| `evenOutVoice` | `0` | `1` makes every phrase equally loud |
| `keepVoiceOnTop` | `true` | lifts your voice where the piano gets louder |
| `duckPianoDb` | `2` | how much the piano dips while you sing |
| `pitchDetector` | `"autocorr"` | `"sieve"` uses `detectPitchContourSieve.m` (your `pitchDetect.m`) instead |
| `pitchShifter` | `"psola"` | `"formant"` uses `formantShiftContour.m` (your `formant_shift.m`) instead |
| `compareShifters` | `true` | also saves the other shifter's version to Downloads (about 15 s extra) |

### 6. `formantShiftContour.m`: your formant shifter, frame by frame
`y = formantShiftContour(x, Fs, tFrames, f0, semis)` takes the same inputs as `psolaShift`. `formant_shift.m` shifts **one** FFT of the whole recording by **one** factor, but a song changes pitch constantly. Here the same steps run on overlapping 93 ms frames (hop 512 samples), each with its own f0 and shift:
1. **Buckets:** the bins from (h−0.5)·f0 to (h+0.5)·f0 around every harmonic, up to Nyquist (your `envCeilHz = f(end)`).
2. **Harmonic samples:** each bucket's peak value.
3. **Envelope:** your Lanczos `sincEnvelope` in dB (`lanczosA = 3`, `useDb = true`).
4. **Move:** each bucket is translated by whole bins so harmonic h lands at shiftFactor·h·f0, with magnitude and phase moved together.
5. **Rescale:** each moved bucket's peak is set onto the *original* envelope, which keeps your formants. A guard limits this to ±12 dB.
6. **Rebuild:** your `oneSidedToReal`, then overlap-add.

New for frame-by-frame use: a **running phase per harmonic**. A bucket moved by whole bins has the right frequency inside one frame, but the next frame must continue the tone where the previous one ended, or overlapping frames partly cancel (a rough, phasey sound). Each harmonic's phase advances by its *exact* frequency change every hop, which also removes the whole-bin rounding error (±11 Hz at this frame size). Unpitched frames ("s", breaths, silence) pass through untouched.

Your `oneSidedToReal`, `sincEnvelope`, `lanczosKernel` and `normSinc` are copied unchanged. Your `formant_shift.m` and `pitchDetect.m` in Downloads are left as they were.

Results:

| Test | Result |
|---|---|
| Synthetic voice (180 Hz with vibrato), no shift | output matches the input to 50.6 dB |
| Synthetic voice, +2 / −2 / +0.5 semitones | within 1 cent of the target; formant envelope within about 1 dB |
| Your take, PSOLA vs formant | both 93% of frames within 25 cents of the target, 98% within 50 cents |

Both work equally well on accuracy; choose by ear.

## What was fixed, and the results on your take

| Problem | Fix | Before | After |
|---|---|---|---|
| `mean(inst,2)` cancelled the piano, which is spread across left and right | keep the instrumental stereo | instrumental 27.7 dB under your voice | equal level |
| Only part of her voice was removed, and only below 5 kHz | remove the whole center channel, 110 Hz–12 kHz | her voice −8 dB | −36 dB |
| Pitch tracker grabbed false peaks, so the target notes were random | rewritten `detectPitchContour` | 46% of frames within 50 cents | 81–87% |
| The correction dropped to 0 whenever her pitch was missed | hold her note and glide between corrections | warbling | smooth |
| Phase-vocoder shifting (tone shifts, sounds metallic) | PSOLA | median error 72 cents | 17 cents |
| Hard clipping after loudness normalization | level matching plus soft limiter | 0.26% of samples clipped | 0% |
| ±0.5 s alignment, but you sang 0.4 s late | ±1.5 s, aligned on the melody | edge of the search range | locked on |
| Recording played the original song | plays the instrumental | | |

## Using your single-note sieve script
Your standalone script (with `deadThresholdRel = 0.05`) works for **one held note**. Every real note I cut from your take and her track came out within 50 cents. It still returns **one pitch for the whole clip**, so use `detectPitchContourSieve.m` for melodies. Leftovers in the standalone script:
- `highpassWidthHz2` is unused.
- `prevF0` is never updated.
- `Fs` is hardcoded to 44100, which must match how the CSV was made.

## Backups
Your original scripts and outputs are in `backup_before_fix\`.
