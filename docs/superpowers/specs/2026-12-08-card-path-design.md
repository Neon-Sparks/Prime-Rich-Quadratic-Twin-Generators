# The card path in `kt`: the test of K·2^m − 1 on a graphics card (design)

Date: 8 Dec 2026, revised 9 Dec 2026 after a second reader's check. Status: **the author has left the
choices in it to me (9 Dec 2026) and asked to be kept informed; nothing of `kt` is built yet.** The go for this
build came from T45 (the card trial made 4.3 and 6.0 times the yardstick at 50,000 and 100,448 digits, by the
rule fixed before the run). Before the build the arithmetic itself is put to short trials (T49): the author
asked for several ways to be tried with short tests, and longer tests only for the best few. Everything in
this document that the author did not decide is my call and is listed again at the end.

## What and why

`kt` gets a second place to run its tests: a graphics card. In a record hunt the card runs the test of the −1
side (the Fermat test with the Gerbicz check, the checked order of T31) for a batch of candidates side by side.
The processor keeps everything else: the sieve, the start of every test, the verdicts, the proofs of the twins
and the record.

Why:

- **Speed.** On this PC the trial's squarings stand for 77, 3.5 and 0.87 tests per second at 10,000, 50,000 and
  100,448 digits. PFGW on the whole processor makes 0.82 and 0.145 at the two larger sizes; `kt` on the whole
  processor makes 0.33 and 0.058 with the best settings found (T47: 4 numbers per thread on 6 of 12 threads; the
  rule that picks them is the default since T48).
- **Record sizes.** The processor path's table ends at 281,000 digits and its whole-PC rate falls far below
  PFGW's from 50,000 digits up. The card's transform has no such edge: the same kernels reach 500,000 digits
  with a longer length. The largest known twin has 388,342 digits.
- **Use to others.** The kernels are OpenCL, which cards of all three makers run. A user without a card loses
  nothing: the processor path stays, behind the same switch.

## Goals

1. A hunt on the card finds the same −1 primes and the same twins as the same hunt on the processor, and its
   record says which device tested.
2. Every squaring on the card is covered by a check at run time, and every "prime" still comes from GMP on the
   processor with a certificate, as today.
3. Whole-hunt rate (start values, checks and read-backs counted) of at least 85% of what T45's squarings alone
   stand for: at least 3.0 tests/s at 50,000 digits and 0.74 at 100,448 on this card.
4. Sizes from 5,000 to 500,000 digits.
5. One program: the same `kt` runs on a PC with a card and on one without.

## Not in this build

- The +1 side on the card (it is tested about once in several thousand candidates; GMP does it).
- The proofs on the card (LLR and Proth stay with GMP on the processor).
- The sieve on the card (still an estimate, not measured: research notes, Section 5).
- The second form (cyclotomic twins). It comes after this build. It can share the kernels' arithmetic but not
  the set of primes: it needs three (T46).
- Family hunts (K = k·c² is too large for the card's reduction; they stay on the processor).
- Several cards at once, and the processor testing at the same time as the card. The design must not stand in
  their way; neither is built now.
- A weighted transform without the zero half (idea C4). It exists for every K over the squared fields of
  2^31 − 1 and 2^61 − 1 (`research/prior_work.md`, card arithmetic); by a count of multiplications it about
  equals T49's variant B for 40-bit K. A later trial, not part of this build.

## What would make it a failure

- A prime missed or a composite called prime because the card computed something wrong and nothing noticed.
- A `kt` that no longer starts, or no longer builds, on a PC without a card or without an OpenCL driver.
- A hunt on the card whose record cannot be resumed on the processor, or the other way round.
- A card path so tied to this one card that it fails on the next driver or on another maker's card without
  saying why.

## Approaches considered

1. **The whole checked chain on the card (chosen).** The card does the squarings, the products of the Gerbicz
   check and the check's own squarings; per batch it hands back the last residues and the two sides of the
   check. The processor makes the start values and judges. One read-back per test, the card never waits for
   the processor inside a test (idea C5: after any pause the card needs a quarter of a second to come back to
   speed), and the product kernel exists already (T45: 1.45 times a squaring).
   Weak point: the check's products run on the same device as the squarings. A random fault still breaks the
   identity, but a consistent mistake of the code (the wrong modulus in one lane, say) would pass it. Three
   things outside the card cover that: the head and the end of every chain are GMP's; one block of one lane
   of every batch is done again with GMP; and the kernels are tested bit for bit against a model and GMP.
2. **Squarings on the card, the check's products on the processor with GMP.** The check would be independent of
   the card's arithmetic. But every block of every number would be read back and multiplied by GMP: at 100,448
   digits about 30,000 GMP products per batch of 64, most of a core for as long as the batch runs, and more at
   larger sizes; and the card would wait or the processor fall behind. Rejected for the cost; its one
   advantage is bought more cheaply by the block that is done again in approach 1.
3. **CUDA in place of OpenCL.** Nvidia cards only. The trial ran on OpenCL at the speeds above; nothing
   measured says CUDA would be faster. Rejected: it would shut out other makers' cards for no shown gain.
4. **Another program for the card's part** (a published card program run beside `kt`). Rejected: none tests
   K·2^m − 1 with K > 1 on a card, and a result of `kt` must be `kt`'s own.

## The arithmetic (T45's is the starting point; T49 chooses)

**What is fixed here is the shape, not the numbers.** T49 tries variants with runs of a few seconds each
(cheaper butterflies; three primes with digits of about 41 bits at half the length; pass layouts and local
memory), and one longer test of the best two or three decides. So the kernels and their plain-Rust model take
as parameters: the digit size, the set of primes (two or three), whether digits are signed, the length and its
pass layout, and the kind of modular product. `kt bench --device gpu` gets a short timing mode (2,000
squarings after a warm-up, checked against GMP) so that a variant can be tried in seconds on any card. What
follows describes T45's variant.

**Digit size and length per size:** the smallest length of the table whose digits fit, as the processor path
does with `VLAYOUTS`; the table comes out of T49. Sizes below 10,000 digits were never measured on the card; a
length of 2^11 is allowed and is timed in T49's part C before goal 4's lower end is promised.

- A residue of N = K·2^m − 1 is kept as digits of d bits (17 at 10,000 digits, 21 above). One step on the
  card: the exact square by a transform modulo two 31-bit primes, zero-padded to a power of two; the fold
  T = Lo + H·2^s → H + K'·Lo; a short second step that takes the factor K' out again. The step computes
  z → z²·R⁻¹ mod N for a fixed power of two R, so the card works on residues times R ("R-form"); the processor
  converts at the start and at the end with one GMP product each.
- Digits are left a little above 2^d; every value stays exact and nothing is negative.
- K below 2^47 (record hunts use 40 bits). Lengths 2^12 to 2^18; the bound that keeps the rebuilt coefficients
  below the product of the two primes holds for 21-bit digits up to a length of 2^19.
- The product of two residues: the same passes with a pointwise product in the middle.

## The test on the card

For a batch of B candidates of one m, with n = m squarings split as n = r + t·L:

1. **Processor:** per candidate x₀ = 3^K mod N and r squarings with GMP (as today), then the R-form.
2. **Card:** t blocks of L squarings. After each block d ← d·x (one product per number). Before the last
   product d is kept aside.
3. **Card:** the check's right side: L squarings of the kept d, then the product with the start value.
4. **Read back** per number: the last residue, d and the right side. **Processor:** both sides taken out of
   the R-form and reduced with GMP; equal and not zero means the chain stands; then the residue against 9.
5. **A failed check, or anything the card reports as failed:** the number is tested again on the processor path
   and counted (`gerbicz_failures`). Three failures in a row or ten in a hunt stop the hunt with an error that
   says the card is not reliable.
6. **One block again with GMP:** in every batch, for one lane (they take turns), the residues before and after
   one block are read back and the block is repeated with GMP. A difference stops the hunt. This is a witness
   from outside the card that its arithmetic is right over time; it is not a guard of every lane, since a lane
   has its turn once in B batches. A lane with a wrong modulus is expected to fail the check of step 4 anyway,
   because the processor reduces both sides modulo the true N and the card's two sides are then different
   representatives; check 4 below finds out whether that holds.
7. **A probable prime** goes to the processor: LLR with GMP, then Proth, the certificate, as today. This runs
   on the processor's threads while the card goes on with the next batch.

With the product at 1.45 squarings, t = √(n/1.45) makes the check cost about 0.4% at 100,448 digits. t and L
come from the same rule as on the processor with that constant.

## The hunt with a card

- **Never idle (C5).** Three stages run at once: the processor prepares the start values of batch i + 1, the
  card runs batch i, the processor judges batch i − 1. The results are applied in test order, as today, so the
  record does not depend on the device, the batch or the threads.
- **Batch size.** Per size from a short trial at the start of a hunt, as T47 does for lanes: a few batch sizes
  around the one the length suggests, about a second each after a warm-up, the fastest taken (T45: the best
  batch was 512, 128 and 64 at the three sizes, and a batch wrong by a factor of two cost 13 to 49%; T46: 10 to
  37%). The trial runs before the sieve, and its rate is the test's cost in the sieve's depth rule. The choice
  is stored in the record.
- **The card's batch and the hunt's batch.** Today a hunt works in batches of about ten seconds of candidates
  (at most 4,096; `HuntConfig::batch`), and stops and saves between them. On the card the hunt's batch is one
  card batch: B candidates, however long they take. The 60-second checkpoint of the processor path does not
  apply inside a card batch; the save in the middle of a batch (below) takes its place at large sizes.
- **Sieve depth.** The rule stays "stop when a removed pair costs more than a test", with the test's cost now
  the card's wall seconds per test and the sieve's cost its wall seconds per removed pair.
- **Stop and resume.** A hunt stops at a batch boundary, as today. A batch takes about 75 s at 100,448 digits
  and, by my estimate, about half an hour at 500,000. So from 200,000 digits up a batch can be saved in its middle (step 2 of
  the build): only at a point where the check has just passed, the residues and d go to a file, and a resumed
  hunt continues the batch from there.
- **The record** gets new fields: the device ("cpu" or the card's name), the card's batch, the card's trial and
  the arithmetic's parameters. The existing field `trial` stays the processor's load trial (T47). The device is
  not a setting that a resume must match: like the threads it may change between sessions. `reduce_resolved`
  and `chain` keep the processor's choice for the size where it has one, so that a resume on the processor
  matches. **Above the end of the processor's table (about 281,000 digits today) the processor has no checked
  chain:** there a card hunt's record says so, and a resume without a card is refused with a plain message
  until T44 has lengthened the table. Goal 1 and check 5 are claimed up to the table's end only.

## How the user chooses

- `kt hunt record ... --device cpu|gpu|auto`. `cpu` is today's behaviour. `gpu` asks for the card and fails
  with a plain message if none is found or its self-test fails. `auto` (the default once the tests below have
  passed; `cpu` until then) takes the card if one is found, passes its self-test and makes more tests per
  second in its trial than the processor does in its load trial. Both trials count squarings of numbers per
  second; divided by the squarings of one test they are tests per second. Where the processor's trial does not
  run (threads or level set by the user, or a size above its table) the card is taken.
- `kt devices` lists the cards found, and `kt selftest --device gpu` runs the checks below on the user's own
  card, so that someone with another card can say whether it works before trusting a hunt to it.
- Without a card or a driver nothing changes: the OpenCL library is looked for when the program runs, not
  when it is built. The trial program links it at build time, which is why it sits outside the workspace (the
  build machines have no OpenCL). `kt-gpu` must not: it loads the library at run time (the binding's
  dynamic-loading feature if it has one that works on Windows and Linux, which the builder checks first; if
  not, a small loader of our own for the few calls used). A cargo feature that leaves the card out of the
  build is the fallback and would break goal 5 for downloaded programs, so it is the last resort.

## Where the code goes

- A new crate `generator/kt-gpu` in the main workspace: the kernels (from `kt-gpu-spike`, which stays as the
  record of T45 and T46), the card's set-up, the batch test, the model of every kernel in plain Rust.
- `kt-core` gets a small interface, "a device that runs checked Fermat tests of a list of forms", with two
  implementations: the processor (today's code behind it, unchanged in what it computes) and the card. The hunt
  talks to the interface only. The second mode will add its own forms to the same interface.
- `kt-cli`: the option, the two commands.

## How it is checked

Each of these is written into `TESTS.md` with its predictions before it runs.

1. **The model against GMP** (runs anywhere, also on the build machines): every kernel has a plain-Rust model;
   10,000 random steps and the edge cases of T45 (K near 2^47, all digits at their largest) agree with GMP bit
   for bit.
2. **The card against the model** (runs where there is a card): the same inputs through the kernels, every
   buffer compared word for word. This is also what `kt selftest` runs.
3. **Whole tests:** at 5,000, 50,000 and 100,448 digits, the card's verdicts for 512 candidates equal the
   processor's; the −1 sides of the known twins of T39 with K below 2^47 and of the largest known twin
   (388,342 digits) pass; their neighbours K + 2 fail. The 144,654-digit twin has K above 2^47: the card
   refuses it with a plain message and the processor tests it, and the check asserts exactly that.
4. **Faults:** one word changed on the card in the middle of a chain is found by the check and the number is
   tested again with the right verdict; a lane given the wrong K is found, and the test records by which of
   the two guards (the check of step 4, or the block done again when it is that lane's turn).
5. **Hunts:** the same seed on the card and on the processor gives the same record (tests, −1 primes, twins)
   at 5,000 and 10,000 digits; a hunt stopped on one device resumes on the other.
6. **Speed** (with the card's power read from its sensor where the maker's tool gives it; on this card
   `nvidia-smi`; a card without such a reading reports its rate without the power; the rate counts the tests
   per wall second of the test phase, start values, checks and read-backs included, the sieve apart, as T47 did): whole-hunt tests per second at 10,000, 50,000 and
   100,448 digits against goal 3, against `kt` on the processor with T47's rule and against the yardsticks;
   and at 200,700, 388,342 and 500,000 digits, where there is no rate of ours to compare with yet.

## Order of the build

1. The interface in `kt-core` with the processor behind it; no change in behaviour (the existing tests show it).
2. `kt-gpu`: kernels, models, checks 1 and 2, with the arithmetic T49 chose and the short timing mode.
3. The batch test with the check and the block done again; checks 3 and 4.
4. The hunt's three stages, the batch trial, the record's fields, `--device`; checks 5 and 6 up to 100,448 digits.
5. Lengths to 2^18, the save in the middle of a batch, the record sizes of check 6.
6. Lengths of 3·2^k (idea C3), with a second pair of primes whose p − 1 both hold a factor 3: a separate test,
   since it changes the first pass. At 240,561 bits 30% of a power-of-two length is unused.

Steps 1 to 4 are the card path; 5 makes it record-capable; 6 is a gain on top.

## Left to the builder

- The exact form of the interface, and how the three stages share the processor's threads.
- The list of batch sizes the trial tries, and the lengths' pass layouts (the tuned ones of T45 are in
  `logs/t45.sh`, not in the trial program's defaults; T49 may replace them).
- Whether the "block again with GMP" reads its two residues in the same read-back as the batch's end.

## My calls in this design (left to me by the author, 9 Dec 2026)

1. The whole checked chain on the card, with the three outside checks, and not the products on the processor.
2. OpenCL, one program for PCs with and without a card.
3. The processor does not test beside the card in this build (it would add a few percent to the rate for about
   65 W more).
4. `--device auto` becomes the default only after the tests above pass; until then the card is asked for by name.
5. Goal 3: 85% of the trial's figure as the pass mark for the whole hunt.
6. Record sizes (step 5) before the lengths of 3·2^k (step 6).
7. The second mode starts after step 4, so that it builds on a card path that already hunts.
8. The arithmetic is chosen by short trials (T49) before step 2, not taken over from T45 unchanged.
9. The OpenCL library is loaded at run time; leaving the card out of a build is the last resort.
10. Above the end of the processor's table a card hunt cannot be resumed without a card until T44 is done.
