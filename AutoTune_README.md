# sangeetaudio: Reference-Guided Auto-Tune

This version uses only Sangeet's methods:
- **Pitch detection:** `detectPitchContourSieve.m`, his `pitchDetect.m` (prime-division harmonic sieve), run frame by frame.
- **Pitch shifting:** `formantShiftContour.m`, his `formant_shift.m` (Fourier bucket shift onto the original envelope), run frame by frame.

## Run order
In MATLAB, set the current folder to this folder and run:

| Step | Script | Needs | Makes |
|---|---|---|---|
| 1 | `split_song` | `AllIAsk.mp3` | `song_vocals.wav` (her voice, the pitch guide) and `song_instrumental.wav` (stereo, singer removed) |
| 2 | `ayomide_record_song` | `AllIAsk.mp3` | `my_vocals.wav` (your voice) |
| 3 | `ayomide_play_song` | the three WAVs above | `autotuned_cover.wav` (plays it), plus files in Downloads |

Keep `clipSeconds` in `split_song.m` at least as long as `recordSeconds` in `ayomide_record_song.m`.

## The files

| File | What it does |
|---|---|
| `split_song.m` | removes the center-panned singer with a mid/side STFT, and keeps her voice as the pitch guide |
| `ayomide_record_song.m` | plays the song in your headphones and records from the mic Windows is using |
| `ayomide_play_song.m` | aligns your take, works out the corrections, retunes your voice, and mixes it with the instrumental |
| `detectPitchContourSieve.m` | Sangeet's pitch detector: `[f0, tFrames] = detectPitchContourSieve(audio, Fs)`, a pitch every 10 ms, `NaN` where there is none |
| `formantShiftContour.m` | Sangeet's pitch shifter: `y = formantShiftContour(x, Fs, tFrames, f0, semis)` |
| `AllIAsk.mp3` | the song |

### What `ayomide_play_song` does
1. Loads both vocal tracks. A 70 Hz high-pass removes rumble.
2. **Aligns** your take with hers (±1.5 s) by matching the shape of the two melodies.
3. Tracks both pitches with Sangeet's sieve.
4. **Works out the correction** in semitones per frame:
   - folded into your own octave, so it fixes notes, not octaves;
   - capped at `maxShiftSt`;
   - smoothed over `retuneMs`.
5. **Shifts** your voice with Sangeet's formant shifter.
6. **Mixes** your voice with the stereo instrumental: level-matched, kept above the piano, then soft-limited.
7. **Saves to Downloads** (replaced on every run):
   - `All I Ask - with autotune (sangeetaudio).wav` / `All I Ask - without autotune.wav`
   - `All I Ask - my voice only, with autotune (sangeetaudio).wav` / `All I Ask - my voice only, without autotune.wav`

### Settings at the top of `ayomide_play_song.m`

| Setting | Default | Effect |
|---|---|---|
| `snapToNotes` | `false` | `true` snaps to the nearest semitone (hard "T-Pain" sound) |
| `retuneMs` | `40` | glide time for corrections: smaller sounds more robotic |
| `vocalLevelDb` | `2` | your voice level relative to the instrumental |
| `maxShiftSt` | `2.5` | largest correction in semitones; bigger gaps are left alone |
| `evenOutVoice` | `0` | `1` makes every phrase equally loud |
| `keepVoiceOnTop` | `true` | lifts your voice where the piano gets louder |
| `duckPianoDb` | `2` | how much the piano dips while you sing |

## Sangeet's pitch detector, frame by frame
These parts are his and **unchanged**:
- the prime-division sieve (`estimateF0`) and its scoring (`scoreCandidate`)
- the least-squares refinement and the octave check
- `spikeEnergyAndCenter` and `findTallestSpikeCenter`
- all of his parameters

These were added around them:
- 80 ms Hann windows every 10 ms, zero-padded to 2^15 points
- one spike per spectral peak (`spikeMode = "peaks"`). His dead-zone search is still available with `struct("spikeMode","deadzone")`.
- a voicing check: at least 60% of the energy must be explained, using at least 3 harmonics
- `prevF0` carried from frame to frame, which turns his octave check on
- clean-up of octave jumps and short blips

`struct("wholeFile", true)` reproduces his original single-FFT behavior.

## Sangeet's formant shifter, frame by frame
These parts are his:
- **Buckets:** one bucket around each harmonic, with its peak value sampled.
- **Envelope:** Lanczos sinc interpolation in dB (`lanczosA = 3`).
- **Move and rescale:** each bucket is moved by whole bins, then its peak is rescaled onto the original envelope.
- **Rebuild:** conjugate-symmetric spectrum, then inverse FFT.

His helper functions `oneSidedToReal`, `sincEnvelope`, `lanczosKernel` and `normSinc` are copied unchanged.

These were added:
- overlapping 93 ms frames, each with its own pitch and shift
- a running phase per harmonic, so the moved tones continue smoothly from frame to frame
- a ±12 dB limit on how much any bucket's level can change

## Results
- **Synthetic voice:** shifted within 1 cent of the target, with the formant envelope kept within about 1 dB.
- **No shift:** the output matches the input to 50.6 dB.
- **A real take:** about 97% of corrected frames land within 50 cents of their target.
