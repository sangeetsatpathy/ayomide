# Ayomide: An Autotune Implementation

Sangeet Satpathy, Abdul-Bazit Alamutu, Andrew Mendes

## Use

Ayomide allows you to upload your favorite song, sing along with it, and after singing, your song will be autotuned and downloaded!

## Detecting Spike Regions

![Original spectrum with detected spike windows, lowpassed spectrum, and high-pass stage 1](ayomide_images/spike-detection.png)

The first plot shows the original frequency spectrum of an uploaded file of me singing a pitch for 5 seconds. The yellow highlights are the result of the algorithm to detect the spike ‘window’.

### How it works

I run a lowpass filter on the original spectrum to smooth out the jaggedness. Then, we run a high pass filter to act as some sort of “derivative” filter. The result is the third plot, “high-pass stage 1”. In this plot, we look for the places at which the magnitude is not 0.

For terminology: we consider the high-passed spectra “dead” at a frequency if the magnitude is less than tau away from 0. We make tau a relative percent of the max value, so that it works for loud and soft signals alike.

To do this, we run a simple 2-pointers approach to keep track of how long our ‘dead zone’ is. Once we detect something that breaks out of the deadZone, we start a ‘spike’. Once we detect a dead zone again, we keep track of it to make sure it is a sustained dead zone; if we find a sustained dead zone, we consider the spike ‘ended’, and close its interval. We continue this to find all the spike windows. O(n) pass.

For each boundary we find, we also keep track of the total energy within that bucket. This will be useful for the pitch detection algorithm.

## Pitch Detection Algorithm

The ‘pitch’ of a signal is the first ‘spike’ among the harmonics. But we may get other noisy spikes as well.

**Idea:** the tallest spike is some harmonic of the fundamental, F = k·f₀. Dividing F by primes one at a time builds up the divisor k (e.g. ÷2 then ÷2 gives ÷4). At each step, the best candidate is the one whose harmonics best explain the spikes. Stop when dividing further no longer helps.

So how do we ‘score’ how well a proposed f₀ = c does?

- Captured energy = sum of w_i over matched spikes.
- Empty slots = predicted harmonics with no matching spike.
- W = sum of w_i over all spikes

**Score(c) = captured energy − λ · (empty slots) · W / (number of spikes)**

The idea of this score is to determine the energy we captured by our proposed plan, while also penalizing the spikes that we miss. Lambda is a parameter we set arbitrarily. We didn’t really need to tune it, because performance seemed adequate.

![Detected f0 = 157.80 Hz: red dashed lines are predicted harmonics, green markers are matched spikes](ayomide_images/pitch-detection.png)

## Pitch Shifting Algorithm

![Original note at 150 Hz, naive shift to 225 Hz (envelope stretches with the spikes, wrong), and formant-preserving shift to 225 Hz (envelope stays put, right)](ayomide_images/pitch-shift-concept.png)

A person’s voice determines the ‘envelope’ around the harmonics. The act of changing ‘pitch’ means multiplying each of the harmonic’s frequencies by some scaling factor.

HOWEVER, simply doing this results in the second plot in the image, which is not a correct pitch change.

We instead need the last plot. So we run a windowed sinc interpolation on the original harmonics, treating it as a signal itself. The windowed sinc interpolation gives us the dashed orange line.

Then, from the scaled plot (the middle plot), we re-scale the magnitude for the harmonic to match the dashed orange line.

![Original spectrum with harmonic samples and sinc envelope (f0 = 116.4 Hz), spikes moved ×1.25 without rescaling, and formant-preserving result with spikes rescaled onto the original envelope](ayomide_images/formant-shift-result.png)

Above is the output of our sinc interpolation.

The first plot represents our original signal, with our sinc interpolated curve. The interpolation starts at the fundamental frequency.

We then scale the frequencies outward by some factor – 1.25 in this example — giving us the second plot.

The last plot scales down the magnitudes of each bucket according to the interpolated curve.
