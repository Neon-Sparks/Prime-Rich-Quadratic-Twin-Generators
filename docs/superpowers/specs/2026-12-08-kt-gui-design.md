# `kt gui`: a browser front end for twin hunts (design)

Date: 8 Dec 2026. Status: approved by the author on 8 Dec 2026 ("Yes I approve"); nothing is built. The building
plan is written when the build starts (see "When").

## What it is for

The author's request (8 Dec 2026): "an optional GUI for our software so that the user can start the software and
it be easier to use". The author has not yet used `kt` themself, and the project is shared so that others,
including institutions with much larger machines, can hunt for larger twins. Today every use of `kt` means typing
a command with the right options. The front end lets someone start a hunt, follow it, stop it, resume it and see
the proven twins without a terminal.

It covers hunts only (decided by the author: the best-k search of Stage 1 is finished and stays out).

## Goals

1. Start a record hunt from a form: digits, number of twins, optional time limit, a name.
2. Follow a running hunt: which phase it is in, tests per second, tests done, primes on the −1 side, twins found
   against the target, expected time to the next twin and to the target, the error-check counts.
3. Stop a hunt safely and resume it later, also one that was started from the command line.
4. See the proven twins of a hunt and prove one again with one click.
5. See earlier hunts in the results folder and open or resume them.
6. Work the same on Windows and Linux, on a home PC and on a server without a screen.
7. Teach the command line: for every hunt the page shows the equivalent `kt hunt record ...` command.

## Not in this version

- Stage 1 tools, `kt time`, `kt bench`, `kt sieve`, family hunts (`kt hunt family`).
- Reaching the page from another device with a login. (A server is reached through an SSH tunnel, see below.)
- More than one hunt at a time in one `kt gui` process (a hunt uses all threads).
- Charts, history graphs, notifications.
- An installer or a ready-made download (a separate decision of the author's).

## What would make it a failure even if it works

- The front end changes any result, record or certificate. A hunt started from the page must write exactly the
  files the same command would write.
- It can be reached from the network by default.
- It can do something for hunts that the command line cannot, or hides what it runs.
- It makes `kt` hard to build on a cluster (large graphics or web toolchains).
- It slows the tests. Pass mark: with the page open and polling, the −1 tests per second of a hunt are within 1% of
  the same hunt without it (a pre-registered test in TESTS.md).

## Approaches considered

1. **A page in the browser, served by `kt` itself (chosen).** `kt gui` starts a small web server inside `kt` that
   only this computer can reach, and opens the page. One program, nothing else to install, the same on every
   system. On a server without a screen it still works: the page is reached from the user's own computer through
   an SSH tunnel. Cost: it looks like a web page, not a program window, and `kt` gains one small library.
2. **A program window built into `kt`** (a native GUI library). Feels more like an application on a home PC. It
   needs a screen and graphics drivers, so it is useless on the servers institutions use, and it adds large
   dependencies that make the build bigger and harder elsewhere.
3. **A separate desktop application with an installer** around the command line. The most polished on a home PC;
   a second project with its own toolchain to maintain, and the same problem on servers.

The author asked which is better and left the choice to me. I chose 1, mainly because of institutions: their
machines have no screen, and the command line plus a page that works through a tunnel serves both them and a home
user. This is my call, not something the author specified.

## How it behaves

### Starting it

- `kt gui [--port P] [--results DIR] [--no-open]`. `kt` started with no arguments (a double-click on Windows) also
  starts it, and prints one line saying how to get the command-line help.
- It listens on 127.0.0.1 only. There is no option to listen on other addresses in this version.
- It prints the address and opens it in the default browser unless `--no-open` is given. The address carries a
  random token made at start; requests without the token are refused, and so are requests whose Host header is
  not 127.0.0.1 or localhost with the right port. (This keeps other web pages open in the same browser from
  driving it.)
- On a server: `kt gui --no-open --port P` there, `ssh -L P:127.0.0.1:P server` from the user's computer, then
  the printed address in the local browser. The README says so.
- Default port: a fixed number, and the next free one if it is taken (the builder picks the number).

### The page

One page, no outside resources (it must work with no internet), embedded in the program. Sections from top to
bottom, shown only when they have content:

```
kt: twin prime hunt                         this computer: 12 threads, AVX-512

New hunt
  Digits [ 10000 ]   Twins to find [ 3 ]   Stop after [ 23 ] hours
  Name   [ hunt_10000 ]                     Advanced settings >
  Command: kt hunt record --digits 10000 --exact-digits --twins 3 --minutes 1380 --tag hunt_10000
  [ Start ]

Running: hunt_10000                         [ Stop ]  safe, resume any time
  Sieve finished (depth 2^40), now testing
  18.2 tests per second, 91,584 tested, 208 primes on the -1 side
  Twins: 1 of 3, next one expected in about 3 h 20 min
  Error checks: 91,584 passed, 0 failed, 0 fallbacks

Twins found
  800339819235 x 2^33178 +/- 1   10,000 digits   proven
  [ Prove again ]  [ Copy ]  certificate: results/stage2/certs/...

Earlier hunts
  t34_5000   5,000 digits   3 twins   42.8 min   finished   [ Open ]  [ Resume ]
```

- **New hunt.** Digits is required. Twins defaults to 1. "Stop after" is optional. The name is the tag; the
  default is `hunt_<digits>`, with `_2`, `_3`, ... if that tag exists. Advanced settings: threads, seed, bits of K,
  sieve depth, reduction, order of the tests, and "exactly this many digits" (on by default here, because a
  person who types 10000 expects 10,000-digit twins; the command line's default stays off). Everything else
  keeps the command line's defaults. The command line that the form stands for is shown and updates as the form
  changes.
  The settings in full, as they stand on 8 Dec 2026 (the list follows `kt hunt record`'s options at build time):

  | On the page | Command-line option | Default | Can change on resume |
  |---|---|---|---|
  | Digits | `--digits` | none, required | no |
  | Twins to find | `--twins` | 1 | yes |
  | Stop after (hours) | `--minutes` | no limit | yes |
  | Name | `--tag` | `hunt_<digits>` | no (it names the hunt) |
  | Advanced: threads | `--threads` | all of the computer's threads | yes |
  | Advanced: exactly this many digits | `--exact-digits` | on (off on the command line) | no |
  | Advanced: seed (which K range and test order) | `--seed` | a random number per new hunt (0 on the command line) | no |
  | Advanced: bits of K | `--k-bits` | 40 | no |
  | Advanced: number of K in the pool | `--k-count` | about 20 expected twins, at most 10^9 | no |
  | Advanced: sieve depth | `--depth` | auto | no |
  | Advanced: arithmetic | `--reduce` | auto (the own transform where the CPU allows) | no |
  | Advanced: order of the tests | `--chain` | auto (checked with the own transform) | no |
  | Advanced: spot checks, 1 in N | `--spot-check` | 100; only used with the plain order | yes |

  The number of K and the spot checks were added to the list after the approval (my call; they exist on the
  command line and matter at large sizes). Set when `kt gui` is started, not on the page: the results folder
  and the port. Not on the page at all: `--max-tests` and `--batch`, which are tools for timing tests.
- **The seed** (the author's decision, 8 Dec 2026, on my recommendation). The seed is not random in `kt`: it is
  a number from which the start of the K window and the order of the tests are worked out, the same way every
  time. With the command line's default of 0, every user who starts a hunt of the same size would search the
  same window and find the same twins. So the page fills the field with a random number for each new hunt,
  shows it, and puts it in the shown command; it is stored in the record as now, so the hunt can be resumed and
  repeated. The user can type their own. The command line keeps 0, so the project's tests stay repeatable.
- **No seed is known to be bad, and the page says what can be known.** Every seed gives a valid window. The
  sieve removes the K that cannot give a twin (for one, K must be a multiple of 3), whatever the seed. Which
  windows hold few twins is a matter of chance and cannot be known without searching them, so there is no list
  of seeds that will not work. What is known beforehand is the expected number of twins in the pool (the model
  of T13/T18/T34), and from it the chance that the pool holds fewer than the user asked for. A new hunt sizes
  its pool for about 20 expected twins, but the pool is capped at 10^9 odd K: at 10,000 digits it holds about
  5, at 20,000 digits about 1. Before the start the page shows "this pool is expected to hold about X twins;
  the chance that it holds fewer than the N you asked for is about Y%", and `kt hunt` prints the same line, so
  the page shows nothing the command line does not. If Y is above 10% the page says so in the warning colour
  and names the ways out: fewer twins per hunt, or a second hunt with another seed. When a pool ends below the
  target, the page says "this K range is used up" and offers a new hunt of the same settings with a new seed.
  A hunt that moves to the next K range by itself (idea B3 in `research/stage2_novel_ideas.md`) is to be added
  to `kt` as an extra option (the author, 8 Dec 2026), before the front end is built. The page then has it as a
  setting, "keep going in a new K range when this one is used up"; on the page it is on by default, because a
  person who asks for 3 twins wants 3 twins (my call), and off by default on the command line so that existing
  commands behave as before. With it on, the warning above becomes a plain note.
- **Running.** Phases in order: timing a test, sieving (with the current stage), testing. The figures are those
  the hunt already prints and stores. The page asks for the status every 2 seconds.
- **Stop** sets the same stop request as Ctrl+C. The hunt ends at the end of the current batch; the page says
  "stopping at the end of the current batch" with the batch's expected length (seconds at small sizes, much longer
  at very large ones), then "stopped, can be resumed".
- **Twins found.** For each: K, m, digits, status, the certificate file. "Prove again" runs kt's proof tests of
  both sides with GMP arithmetic in this process and shows the verdict and time. It is offered only while no hunt
  is running in this `kt` (one job at a time, so it cannot take cores from a hunt); the page shows the expected
  time before it starts, and it can be cancelled. Next to it the page shows the command of the independent
  checker (`python software/recheck_cert.py <file>`), which stays the independent one.
- **Earlier hunts.** Every record-hunt record in the results folder: name, digits, twins, time, state. "Open"
  shows its twins and figures. "Resume" asks only for the number of twins, the time limit and
  (under Advanced) the threads and the spot checks, because the other settings are stored in the record and
  cannot change. A hunt that another `kt` process is running (its lock is
  held by a live process, see "Locks" below) is shown as "running in another kt" and cannot be started here.
  Records of family hunts in the same folder are listed as one line each, marked "family hunt: command line
  only", with no controls.
- **Errors** from a hunt (a refused setting, a CPU without the needed vector level, a full disk) are shown in the
  hunt's own words.
- **Leaving.** Closing the browser tab does not stop anything. A "Quit kt" control stops the running hunt safely
  and ends the program. If the program is closed in another way (Ctrl+C, closing its console window) the hunt
  stops as it does today. If the page cannot reach `kt` it says "kt is not running".

### Locks left behind by a killed run (a change to `kt` itself, my call)

Today the lock of a hunt is a plain file, `<results>/<tag>.lock`. A `kt` that is killed (the console window
closed in the middle of a batch, a power cut, a cluster's time limit) leaves it behind, and the next start is
refused until a person deletes the file. With a front end started by double-click this would happen often:
Windows gives a program a few seconds after its window is closed, and a batch can last longer.

- The lock file records the computer's name, the process id and the start time of the `kt` that holds it.
- When a hunt finds a lock: if it was written on this computer and that process is no longer running, the lock
  is stale; `kt` says so in one line, takes it over and goes on. If the process is running, the start is refused
  as today. If the lock was written on another computer (a shared folder on a cluster), `kt` cannot tell: it
  refuses and names the computer and the file, as today's message does.
- This holds for `kt hunt` on the command line and for the page alike, so the page does nothing the command line
  cannot. A hunt's record is written safely at every checkpoint already, so taking over a stale lock loses at
  most the work since the last checkpoint, as a kill does today.
- When the console window is closed or the system shuts down, `kt` asks the hunt to stop, as with Ctrl+C. If the
  batch does not end in the time the system allows, the process is killed and the stale-lock rule above covers
  the next start.

### Look

Calm and plain: system fonts, one column, readable on a narrow screen, light or dark following the system
setting, no neon colours or glow. The project's colours: #1f4e79 for the main accent, #c0763b for warnings and
the stop control, #7a8a99 for secondary text. Every control has a text label and works from the keyboard.

## How it is built (my calls unless marked)

- **Inside `kt`**, as a new subcommand of `kt-cli`. The hunt runs in a thread of the same process through
  `kt_core::search::hunt` with its existing stop flag, so the GUI path and the command-line path are the same
  code.
- **Progress.** `hunt` today prints its progress lines. It gets one addition: an optional receiver for structured
  progress (phase, counts, rate, expected times, the last lines). The command line keeps printing exactly what
  it prints now. The page's figures come from that receiver and, for earlier hunts, from the record files.
- **No state of its own.** The front end reads and writes only what `kt hunt` reads and writes (records, sieve
  files, certificates, the tag lock; the lock gains the holder's details, see "Locks"). A hunt started on the command line appears on the page and the other way
  round.
- **The web side:** a small synchronous HTTP library in pure Rust with no async runtime (builder's choice), JSON
  through the `serde_json` already in the workspace, and one static page of plain HTML, CSS and JavaScript with
  no framework and no build step.
- **One hunt at a time** per process; a second start is refused with a clear message.

## Left to the builder

The HTTP library, the default port, the JSON shapes, the module layout, how the browser is opened on each system,
the exact layout within the sketch above, and the wording of messages (plain words, as in the README).

## How it is checked

- Tests written first (TDD) for: the status of a hunt as JSON from a record and from a running hunt; refusal
  without the token and with a foreign Host header; the form's settings turning into the same `HuntConfig` (and
  the same shown command) as the command line's parser gives; a 300-digit hunt started through the API that
  finds a twin, is stopped, resumed, and leaves the same record as the command line; "Prove again" on a known
  twin and on a changed K; a held tag lock shown as running elsewhere.
- The page itself is exercised in a browser by the builder (start, stop, resume, prove again, narrow width, dark
  mode, keyboard only) and then by the author.
- Locks: a lock whose process is gone is taken over with a message; a lock of a live process and a lock from
  another computer are refused.
- The slowdown pass mark above, as a pre-registered test. Method (my call): on an otherwise idle PC, five pairs
  of throughput runs at 5,000 digits with a fixed number of tests (about 3 minutes each), in the order without,
  with, with, without, ..., the page open in a browser and asking for the status every 2 seconds in the "with"
  runs. Pass: the mean rate with the page is at least 0.99 of the mean without. If the run-to-run spread is too
  large to tell 1% (the difference is inside two standard errors), the result is reported as "no slowdown
  found, at most x%", with x the upper end of that range, and it passes only if x is at most 2%; the 1% mark is
  then reported as not resolved, not as met.
- The whole workspace keeps passing clippy and the existing tests, on 8 and on 4 lanes.

## When

After the optimisation work the author asked for is done or paused, so that the form's settings match the final
options, and never while a timed hunt is running on the PC (compiling would spoil its rate). The building plan
is written at that point, against the options as they then are, not now; the form's settings and the shown
command are produced from one list of the hunt's options, so an option added later is one entry, not a
redesign. The author then tries it and says what should change.

## Settled after the reviewer's read (8 Dec 2026)

A reviewer read this document as the builder would and asked five things. All were settled without the author;
they are my calls and the author can overrule any of them:

1. Locks left by a killed run: the stale-lock rule above, in `kt` itself.
2. "Prove again": only while no hunt runs, with an expected time and a cancel control.
3. Are the hunt's options final: no; the plan is written when the build starts, and the form comes from one
   option list.
4. How the 1% slowdown is measured, and what happens if the spread is larger than 1%: the method above.
5. Family hunts in the results folder: listed, marked command line only, no controls.
