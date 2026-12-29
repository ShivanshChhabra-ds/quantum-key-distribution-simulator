# How it works

## Pulses

Alice picks a random bit, a random basis and one of two brightness levels for each pulse. A real laser
can't send exactly one photon, so the number of photons follows a Poisson distribution, and some pulses
hold two or more. Each photon survives the fibre and the detector with some probability, and with 1%
probability it lands in the wrong detector. Detectors also click by themselves now and then. When both
click, Bob picks a random bit.

The random numbers for pulse i depend only on the seed and i (Philox, a counter-based generator). The
work can be split over any number of threads without changing the result.

One basis, X, carries the key. The other, Z, is only used to estimate errors.

## Error correction

Bob's bits differ from Alice's in about 1% of places. Alice sends the syndrome of an LDPC code, and Bob
searches for the nearest bit string with the same syndrome. The codes work on frames of 65,536 bits. They
are generated from a formula, and `tools/design_codes.cpp` searched for column weights that correct the
most errors.

The Shannon limit says how many bits must be revealed at least. At 9% errors the best codes here reveal
about 14% more than that. At 1% errors a session reveals nearly 50% more, and that is the weakest part of
the project: published systems often assume 16%. The base matrix is coarse, so at low error rates one
extra row is a big step.

The decoder uses integers instead of floating point, so that the CPU and GPU versions can agree exactly.

An early version had a fault worth knowing about. In one session every frame was marked as corrected, but
the final comparison showed that the keys differed. A decoder can settle on a wrong bit string that
happens to have the right syndrome. Each frame now carries a 32-bit tag, and a frame that fails it is
published and given up instead of ruining the whole key.

## How much does Eve know?

Eve learns nothing useful from pulses with exactly one photon without causing errors. From pulses with
two or more she can keep a photon and wait. So the bound needs two numbers: how many key bits came from
single photons, and how high their error rate could be. Neither can be observed directly.

The decoys solve the first problem. Eve can't tell a bright pulse from a dim one, since a pulse with two
photons looks the same either way. If she favours multi-photon pulses, the dim pulses, which have fewer
of them, arrive less often than they should. Comparing the two rates gives a lower limit on the
single-photon count. The error rate comes from the Z basis plus an allowance for statistical bad luck.

Because this is a simulator, the true values are known as well. In the 25 km run without Eve, the bound
said at least 1,917,328 single-photon bits, and the true number was 2,229,700. The bound on their error
rate was 6.3%, and the truth was 1.0%. The gap is the price of a finite number of pulses.

The key length is fixed before the session from what an honest line should give, with a three-sigma margin.
If the observed counts don't support it, the session aborts. That is why the simulated points in the
figure sit exactly on the planned curve.

## Privacy amplification

The corrected key is multiplied by a random Toeplitz matrix of zeros and ones. The output is shorter, and
Eve's partial knowledge of the input tells her almost nothing about it. For a 3.5-million-bit key the
direct method needs about 2 x 10^12 steps, so the product is computed as a polynomial multiplication with
a number theoretic transform. This is the same idea that ML-KEM uses at 256 coefficients. Here it runs at
4 million, modulo 2^64 - 2^32 + 1.

## The attack that works

In the blinding attack, Eve shines bright light into Bob's detectors. They stop responding to single
photons and click only when she wants them to. She measures each pulse, then makes Bob see her result.
If he chose the other basis, he sees nothing, and she hides the missing clicks by triggering him more
often. Error rates, click rates and decoy statistics all look normal. The simulated session hands over
1,290,479 bits of "secret" key, and Eve has every one.

This was demonstrated against commercial systems in 2010 (Lydersen et al., Nature Photonics). The maths of
the security proof is fine. It assumes that the detectors behave as described, and here they don't.

## What is simplified

- Detectors have no dead time and no after-pulses.
- Alice and Bob are assumed to have an authenticated channel, which QKD needs and doesn't provide.
- The proof fixes acceptance limits for each observed count. This code checks one thing, whether the
  counts support the planned length.
- Alice's laser is assumed to have a random phase for every pulse, as the decoy method requires.
