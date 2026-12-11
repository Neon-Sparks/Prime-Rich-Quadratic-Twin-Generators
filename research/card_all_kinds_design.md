# The graphics card for every kind: design

11 December 2026. A design, not a result: the cost figures below are estimates and none has been measured. The
order of preference on a machine with a card is the kind's own card path, then a general exact card path, then
the processor, chosen by a short measured trial. Every card path must give the same result as GMP.

## Where each kind stands

| Kind | Card today |
|---|---|
| K·2^m ± 1 kinds | yes |
| `gfermat`, `cyclo-plus`, the +1 number of `cyclo` | yes, n = 11 to 23 |
| `cyclo-minus`, the −1 number of `cyclo` | being built (step 1) |
| `roof`, `gm-norm`, `em-norm` | no |
| `gspiral`, `gspiral-mirror`, `gmult`, `espiral` | no |

## Build order

1. **`cyclo-minus` and the −1 number of `cyclo`.** A third member code of the base kinds' card step.
2. **One shared change.** The checked test becomes a checked power x ← x²·g^bit for a small base g and any
   exponent. The Gerbicz–Li identity holds with g in place of 3.
3. **`roof`, `gm-norm`, `em-norm`.** One new member code: a three-term modulus B^D − t'·B^Q + u'.
4. **A general Montgomery engine on three primes.** The fallback for every kind, the only card path for
   `gmult`, and the source of the general products the proofs need.
5. **`gspiral`, `gspiral-mirror`, `espiral`.** Arithmetic in base z with Gaussian or Eisenstein digits. Built
   after step 4 has been measured.
6. **The proofs' powerings.** Low gain: proofs run only on probable primes.

## Per kind

| Kind | Number and reduction | Card step | Estimated cost against `gfermat` | Proof |
|---|---|---|---|---|
| `cyclo-minus`, `cyclo` −1 | x² − x − 1, x = b^(2^(n−1)). With Y = X^M: Y² ≡ Y + 1, Y³ ≡ 2Y + 1 | Balanced base-b digits, zero-padded length 2D. Fold: low = C0 + C2 + C3, high = C1 + C2 + 2·C3. A top carry c returns as +c at place 0 and +c at place M. Coefficient count 5D/2 | about 1.0 | Lucas chain: needs products of two residues (step 4) |
| `roof` | 2^(2m) − k·2^m + 1. Work modulo 2^f·N = B^D − t'·B^Q + u', B = 2^w | Fold B^D ≡ t'·B^Q − u' twice in 128 bits; t' is three or four digit taps. The host reduces modulo N | about 1.2 to 1.5 | The test is the proof |
| `gm-norm` | 2N = Y² − 2sY + 2, Y = 2^h | Same kernel, single-digit constants | about 1.2; batches of one or two numbers | The test is the proof |
| `em-norm` | 3N = Y² − 3sY + 3, Y = 3^h, base B = 3^w | Same kernel; exponent (N − 1)/3 in binary | about 1.2; same small batches | The test is the proof |
| `gspiral`, `gspiral-mirror` | N = Norm(z^L ∓ i); the ring Z[i][Z]/(Z^L ∓ i) | Real and imaginary digit vectors of length L; two forward transforms, pointwise re² − im² and 2·re·im, two inverses; the fold by ±i is a swap; carry by rounded Gaussian division by z | about 1.3 to 2 | CM point multiplication; GMP is enough |
| `espiral` | Z^L ≡ −ω in Z[ω] | As above; L = 3·2^k padded to a power of two | a third more | As above |
| `gmult` | c·z^L ≡ i, c = (1 + i)^j; not monic | General engine | about 3 to 3.5 | As above |

## Where the card may lose

- `gm-norm` and `em-norm` below about 50,000 digits: each number has its own size, so a batch holds one or two.
- `gmult` below about 20,000 digits.
- 64- and 128-bit multiply-high is slow on consumer cards, so the three-term fold and the Gaussian carry may
  cost more than estimated.

The trial decides on each machine: first word-for-word agreement with GMP over a few hundred steps, then a timed
batch of a few seconds on each path the kind has.

## Tests each path must pass

1. A plain model of each fold against GMP: random steps and worst-case digits that reach the bound.
2. The bound: exhaustive largest coefficient for small D; every size the card takes stays inside it.
3. The card's kernel against the model, word for word, with two and three primes.
4. Verdicts against GMP on known primes and composites of each kind.
5. Injected faults: the check catches them, GMP takes over, the verdict is unchanged.
6. Round trips into and out of the card's digits.
7. The trial's choice with fixed timings, including a machine with no card.

No test is to run longer than 30 minutes; most should take under a minute.

## Checked in small arithmetic when the design was written

- The `cyclo-minus` fold identity (random tests).
- The aligned multiples for `roof`, `gm-norm` and `em-norm` are exact multiples of N, and a power modulo the
  multiple reduced modulo N equals the power modulo N.
- Base-z squaring modulo Z^L − i matches the result modulo N for z = 3 + 5i, L = 8.

## Risks

- The growth of the three-term fold must be proved, or digits carried between the two folds.
- If the generator of the norm is not primitive the ring map fails; such numbers go to the processor.
- Conversions on the host at each checkpoint of the check add cost.
