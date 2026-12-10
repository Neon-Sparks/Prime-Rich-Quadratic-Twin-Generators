# The window front end of `kt` (design)

Date: 11 Dec 2026. Status: **draft for the author's approval; nothing of it is built.** A picture of the screens is
in `2026-12-11-window-front-end-mockup.html` beside this file (open it in any browser, also on a phone).

What the author asked for, in his words: "the user should be able to easy switch between what kind of primes to
search"; "the software should allow the user to choose what kind of prime to search for and whether single, double
etc and what system to use out of the ones we have added"; "all options needed should be available". One kind per
hunt. Every prime found is proved by the program. Plain words: the people who use it are not specialists. Colours
fixed by the author: #1f4e79 (deep blue), #c0763b (copper), #7a8a99 (grey-blue); calm and professional, with no
glow, no bright saturated palettes and no synthwave or cyberpunk styling. The rest is left to us ("use the right
menus, inputs and options").

**How this relates to the design of 8 Dec 2026** (`2026-12-08-kt-gui-design.md`, approved, not built). That design
covered twin hunts only. This one covers every kind, the device choice, estimates before a start, and the phone.
It keeps that design's main choice (a page served by `kt` itself, reached only from this PC) and its lock rule, and
changes one thing: the hunt runs as a separate `kt` process, not as a thread inside the page's server (Section 1.4
says why). Where the two differ, this one is meant to replace the earlier one.

How claims are marked: "exists" and "to build" in Section 5 refer to the work branch of 10 Dec 2026 (kinds,
`--kind`, `--finds`, `kt kinds`, `--next-window`). Statements about other projects' libraries that were not checked
against their current documentation are marked **[not checked]**.

---

## 1. Technology

### 1.1 What it must do

- Ship inside the existing Windows installer (Inno Setup, per user, no administrator rights) and the Linux
  `tar.gz`, built on GitHub's standard Windows and Ubuntu runners by the existing workflow.
- Keep the download small, and add no runtime that the user must install.
- Work on a PC with no graphics card, over Remote Desktop, and on a server with no screen (reached through an SSH
  tunnel, as in the 8 Dec design).
- Be usable with the keyboard alone, with a screen reader, at 200% scaling, and in Windows' high-contrast mode.
- Never slow a hunt measurably (the 8 Dec design's pass mark: at most 1%).
- Take new kinds of prime without new screen code.

### 1.2 The options compared

| | egui / eframe | Slint | iced | Tauri (system webview) | **Page served by `kt`, opened in the browser** |
|---|---|---|---|---|---|
| Look and polish | Plain, tool-like; can be themed, but text layout and form controls look home-made | Good; ready styles (Fluent, Material), declarative layout | Good with work; few ready controls (no date picker, limited tables) | As good as the HTML and CSS | As good as the HTML and CSS (same as Tauri) |
| Screen readers | Through AccessKit; partial **[not checked]** | Through AccessKit; partial **[not checked]** | None that works today, as far as known **[not checked]** | The webview's (good on Windows; WebKitGTK on Linux fair) | The browser's: best of all five (Narrator, NVDA, JAWS, Orca) |
| Scaling, high contrast | Scaling yes; no system high-contrast mode | Scaling yes; high contrast partial **[not checked]** | Scaling yes; no high contrast | Yes (`forced-colors`) | Yes: browser zoom, `forced-colors`, `prefers-reduced-motion`, `prefers-color-scheme` |
| No graphics card, Remote Desktop | Needs OpenGL or wgpu; over Remote Desktop and on PCs without a driver this can fail or fall back to slow software drawing **[not checked per PC]** | Has a software renderer: works | wgpu, or a software renderer (tiny-skia): works | Webview falls back to software drawing: works | Works: the browser handles it |
| Server with no screen | No | No | No | No | Yes, through an SSH tunnel |
| Packaging, Windows | One `.exe`; fine | One `.exe`; fine | One `.exe`; fine | Needs WebView2 (present on Windows 11; on Windows 10 usually, not always) **[not checked]** | Nothing new |
| Packaging, Linux | Needs X11/Wayland and GL libraries at run time | Needs fontconfig, xkbcommon and similar at run time | Same | Needs WebKitGTK 4.1 installed by the user, or a much larger AppImage | Nothing new |
| Licence | MIT / Apache-2.0 | GPL-3.0, or a royalty-free licence with attribution, or paid **[not checked: terms change]**; GPL fits `kt` (GPL-3.0) | MIT | MIT / Apache-2.0 | A small HTTP crate (for example `tiny_http`, MIT / Apache-2.0) |
| CI build time added | Moderate (a few hundred crates) | Larger (compiler for `.slint` files, many crates) | Moderate to large (wgpu) | Large; Ubuntu runner needs WebKitGTK and GTK development packages | Small (one small crate; the page is one static file built into the program) |
| Download added | A few MB | A few MB | A few MB | A few MB plus the webview's needs | Well under 1 MB (estimate) |
| Phone | No | No | No | No | Possible later (Section 2.9), off by default |

### 1.3 Decision: a page served by `kt` itself, opened in the browser

Recommended: **`kt gui` serves one page on this PC only and opens it.** In three lines:

1. It is the only choice that works everywhere the program must work: no graphics card, Remote Desktop, a server
   with no screen, both systems, with nothing more to install and a download under 1 MB larger.
2. Browsers give the best accessibility there is (screen readers, zoom, high contrast, reduced motion) for free.
3. It adds one small crate to the build and nothing to the runners, and the same page can later be put in its own
   window (Tauri or `wry`) without changing a line of it, if a window of its own is wanted.

**Making it feel like a program, not a web site.** On Windows, the Start-menu entry **kt** starts `kt gui`; it
opens the page in Microsoft Edge's app mode (`msedge --app=<address>`: its own window, no address bar, its own
taskbar entry) when Edge is present, and in the default browser otherwise **[not checked: Edge's app mode on every
Windows 10 build]**. On Linux, the default browser (a desktop file is shipped; the archive has no menu entry yet).
`kt gui` started from the Start menu runs without a console window (a small second program, `ktw.exe`, built as a
Windows "window" program, which only starts `kt gui`; `kt.exe` stays a console program).

Alternatives in short. **egui**: quickest to write, but weak screen-reader support, home-made look, and it can fail
over Remote Desktop. **Slint**: the best native choice (software renderer, good look); kept as the fallback if the
author wants a native window and the browser route is refused. **iced**: no screen-reader support. **Tauri**: same
page as the recommendation, but WebKitGTK on Linux and WebView2 on older Windows 10 put back the "install this
first" problem, and the Ubuntu build grows. It remains the way to give the page its own window later.

### 1.4 How the front end talks to the engine

Two ways were weighed.

**A. In-process.** `kt gui` calls `kt_core::search::hunt` in a thread, with a progress receiver (the 8 Dec design).

**B. Child process (chosen).** `kt gui` starts `kt hunt … --progress json` as a separate process, the same
`kt` program with the same options a user would type, and reads one JSON object per line from it.

| | A. In-process | B. Child process |
|---|---|---|
| A crash in the card's driver or an out-of-memory abort | Takes the page's server down with the hunt | Ends the hunt only; the page shows "the hunt ended unexpectedly" and offers Continue |
| Closing the page or its server during a hunt | Stops the hunt (or needs the server to stay alive) | The hunt goes on by itself; a new `kt gui` finds it again (below) |
| Stop and resume | Stop flag in memory | A stop request through a control file; resume is the same command again: exactly the command-line path |
| Long runs (months) | The server must run for months | Only the hunt must; the page can come and go |
| Same result as the command line | Yes, if the two paths stay the same code | Yes by construction: it *is* the command line, and the page shows the command |
| Cost | No new engine output needed | The engine must write machine-readable progress (below) |

**Reasons for B:** a hunt can last months, card drivers do crash, and the page should be something one opens and
closes freely. It also makes "the page can do nothing the command line cannot" true by construction.

**What the engine must add for B, so the page never reads human text:**

1. **`--progress json`**: one JSON object per line on standard output instead of the human lines (the human lines
   go to standard error, unchanged, so nothing is lost). Every object has `"v": 1` (format version), `"event"`,
   `"tag"` and a time. Events: `started` (version, process id, kind, settings, results folder, command),
   `device` (chosen device and why), `trial` (rates measured), `sieve` (stage, bound reached, survivors, share
   done), `sieve_done` (depth, survivors, expected tests per find), `progress` (tests of each member, rate, finds,
   target, expected seconds to the next find, checks: passed, failed, fallbacks, spot checks, disagreements),
   `proving` (which member, how far), `find` (kind, K, m, each member as text with its digits and proof, the
   certificate's path, re-checked yes/no), `check_failed` (what failed and what the program did), `warning`,
   `stopped` (reason code), `error` (a stable code from a fixed list, and the program's message). The codes, not the
   messages, are what the page translates into plain words (Section 3).
2. **A status file** `<results>/<tag>.status.json`, rewritten (atomically) with the latest `progress` object at most
   every 2 seconds. A page that was closed and opened again, or a hunt started from the command line, is shown
   from this file. It is removed or marked "stopped" when the hunt ends.
3. **A control file** `<results>/<tag>.control`, read by the hunt about once a second: `stop` (as Ctrl+C now),
   later `pause` and `continue`. A control file works whoever started the hunt, needs no open pipe, and works the
   same on both systems (Ctrl+C cannot be sent reliably to a Windows process without a console).
4. **The lock records its holder** (computer name, process id, start time) and a stale lock on this computer is
   taken over with one line of notice: the rule already designed on 8 Dec, still to build.

The page's server reads, besides the hunts, only `kt kinds --json`, `kt devices --json`, `kt hunts --json` and
`kt estimate … --json` (Section 5), all run as short child processes. The front end keeps two small files of its
own in the user's settings folder (`%APPDATA%\kt\` or `~/.config/kt/`): its settings and the rates it has measured
on this PC. Everything about hunts stays in the results folder, as now.

### 1.5 Safety of the page

As in the 8 Dec design: it listens on 127.0.0.1 only; the address carries a random token made at start; requests
without the token, or with a Host header other than 127.0.0.1 or localhost at the right port, are refused. The page
loads nothing from the internet. `kt` makes no network connections of its own; the page says so where it matters
(Section 2.3).

---

## 2. The screens

### 2.0 Map

Five places, in a bar across the top (on a phone, a bar at the bottom with the same five):

1. **New hunt** (the Start screen), with **More settings** (the Advanced section) folded inside it;
2. **Running**: the hunt in progress (with a dot on the tab while one runs);
3. **Hunts and finds**: earlier hunts, to continue them; every find, to look at it again;
4. **Settings**;
5. **Help**.

A find opens its own page (Section 2.3) from a notice on the Running screen and from the list of finds.

One hunt runs at a time in one `kt gui` (a hunt uses all threads). A second start is offered only after the first
stops, or with a clear warning that both will share the PC and each go slower (Settings: "Allow more than one hunt
at a time", off).

### 2.1 New hunt (Start)

Top to bottom, as a new user looks for things. Right of the form on a wide screen, below it on a narrow one: the
**estimate panel** and the **command line**.

**1. What to look for: a two-step choice.**

- *Step 1, "How many primes together?"*, as large buttons in one row: **Single** (one prime) · **Double** (two
  primes) · **Triple** (three primes) · **Quadruple** (four primes). The words are the program's own
  (`size_word` in `kind/mod.rs`). Default: Double.
- *Step 2, "Which form?"*, a list of cards for the chosen count. Each card shows: the plain name; the equation; one
  plain line; "Proved by …"; and where it runs ("processor and graphics card" or "processor only", with the
  reason). Kinds that are planned but not built may be shown greyed, marked "Planned"; this is one switch in
  Settings, off for users by default and on in the mock-up.

The cards today (from the registry `KINDS`, worded for people):

| Count | Plain name | Equation | One line | Proved by | Devices |
|---|---|---|---|---|---|
| Single | Riesel prime | K·2^m − 1 | A prime just below K times a power of two. | the Lucas–Lehmer–Riesel test | processor, graphics card |
| Single | Proth prime | K·2^m + 1 | A prime just above K times a power of two. | Proth's test | processor only |
| Double | Twin primes | K·2^m − 1 and K·2^m + 1 | Two primes that differ by 2. | Lucas–Lehmer–Riesel and Proth | processor, graphics card |
| Double | Sophie Germain pair | p = K·2^m − 1 and 2p + 1 | A prime p for which 2p + 1 is prime too. | Lucas–Lehmer–Riesel, both | processor, graphics card |
| Double | Cunningham pair, second kind | p = K·2^m + 1 and 2p − 1 | A prime p for which 2p − 1 is prime too. | Proth's test, both | processor only |
| Triple | Twin with a Sophie Germain prime | K·2^m − 1, K·2^m + 1, K·2^(m+1) − 1 | A twin pair whose lower prime p also has 2p + 1 prime. | Lucas–Lehmer–Riesel and Proth | processor, graphics card |
| Triple | Cunningham chain, first kind | p, 2p + 1, 4p + 3 with p = K·2^m − 1 | Three primes, each twice the one before plus 1. | Lucas–Lehmer–Riesel | processor, graphics card |
| Triple | Cunningham chain, second kind | p, 2p − 1, 4p − 3 with p = K·2^m + 1 | Three primes, each twice the one before minus 1. | Proth's test | processor only |
| Quadruple | Bi-twin chain | K·2^m ± 1 and K·2^(m+1) ± 1 | Two twin pairs, the second at twice the size of the first. | Lucas–Lehmer–Riesel and Proth | processor, graphics card |

"Processor only" for the kinds whose first number is K·2^m + 1: the card tests K·2^m − 1 only (`card_refusal` in
`kt-cli`).

**How new kinds fit.** The cards are built from `kt kinds --json` (Section 5): count, plain name, equation, line,
proof, devices, size limits, and a list of the kind's own settings with type, range, default and help (the "options
list" of the cyclotomic design, Section 5.2 there). So:

- the cyclotomic twins b^(2^n) − b^(2^(n−1)) ± 1 appear as one more card under Double;
- generalised Fermat primes b^(2^n) + 1 under Single;
- the author's own forms (the roof and spiral forms) under whatever count they have, or under a fifth button
  "Other" if a form is not a fixed number of primes.

A kind whose size is not set in digits (the cyclotomic kind is set by n, and b's range) brings its own settings
under the card, built from its options list, and shows the digits worked out from them. A kind with an extra range
shape (twins also have the family shape k·n² ± 1) shows it under More settings.

**2. Size.** "Size of the largest number, in decimal digits": preset buttons **1,000 · 5,000 · 10,000 ·
50,000 · 100,000 · 200,000 · Other…** with a typed field. Under it, the limits for the chosen kind and device in one
line, for example: "Graphics card: 5,000 to about 1,183,600 digits. Processor: any size; above about 20,000 digits
the processor is slow." A size outside the card's range switches the device line to "processor" with the reason.
No upper limit is built in for the processor (author's decision of 10 Dec 2026). A size where the expected time per
find is over a year gets a calm copper notice: "At this size one find is expected only after about N years on this
PC."

**3. The estimate panel (shown before the start).** Three lines and a link:

- "Expected time per find on this PC: about **X**"
- "Chance of at least **n** find(s) in **T**: about **Y%**" (T and n from the stop rule below; "until I stop it" shows
  the chance in 1 day, 1 week and 1 month)
- "Based on: measured on this PC on <date>" / "estimated from a measurement at <size>" / "not measured yet"
- **How this is worked out** (opens a short note).

How it is computed, from what the engine already knows:

- *Tests per find.* Each kind already gives the expected number of tests of its first number per find after a sieve
  to depth B, for numbers of size N (`Kind::tests_per_find(ln N, B)`, from the Hardy–Littlewood heuristic). The
  depth B is not known until the sieve has run; the estimate uses the depth the hunt's own depth rule would reach at
  the measured test time (to build: the rule as a function, without sieving).
- *Rate.* Tests per second on the chosen device at this size: from the processor's load trial or the card's batch
  trial, run by `kt estimate` (to build; about 5 to 60 seconds, longer at very large sizes). Each measurement is
  kept in the front end's rate file, by device, the sign of the kind's first number and size.
- *Time per find* = tests per find ÷ rate. *Chance of at least n finds in T*: with λ = T ÷ time per find,
  1 − Σ_{i<n} e^(−λ) λ^i / i! (finds come at random, like raindrops). The time for the start-up and the sieve is left
  out and the note says so.
- *Before any rate has been measured at this size:* if a rate was measured on this PC at another size on the same
  device, the estimate is scaled from it (test time grows about as digits² × log digits) and marked "estimated from
  a measurement at 10,000 digits". If nothing has been measured, the panel says "Not measured on this PC yet" and
  offers **Measure now (about 30 seconds)**. It does not guess from another PC; Help has the table of the guide's
  reference PC for comparison.
- Every hunt also updates the rate file with its real rate, so the estimates get better with use.

**4. Device.** A drop-down: **Automatic (recommended)** · **Processor** (with its name and threads) · each card by
name and memory. Under it: "Automatic uses the graphics card when it is faster, and the processor otherwise." A card
that cannot run this kind or size is listed greyed with the reason. Button **Check this device**: runs the
self-test (`kt selftest`; for the processor to build) and shows "Passed" or the failure in plain words (2.8).

**5. How long to run.** Two ticks, both off by default:

- [ ] Stop after a time: [ 8 ] [hours ▾] (minutes, hours, days), or "until" a date and time;
- [ ] Stop after finds: [ 1 ].

With neither ticked: "Runs until you stop it." With both: "Stops at whichever comes first." Summary sentence under
it. (On the command line, "until stopped" needs a new option: Section 5.)

**6. Where results go.** Results folder (default `Documents\kt-results` on Windows, `~/kt-results` on Linux) with
**Change…** and **Open folder**. Name of this hunt (filled in, e.g. `twin-10000-a3f9`; letters, digits, `-`, `_` and
`.` only).

**7. Use of this PC.**

| Setting | Default | Engine |
|---|---|---|
| Processor threads: All (N) / a number | All | exists (`--threads`; it turns the load trial off) |
| Run at low priority, so the PC stays quick for other work | on | to build (`--priority low`) |
| Pause while these programs run: [list] | none | to build (later stage) |
| Run only between [time] and [time] | off | to build (later stage) |
| Keep the graphics card free while I use the PC | off | to build (later stage) |

**8. More settings** (folded; Section 2.1.1) and the **command line** box.

**Buttons:** **Start hunt** (blue, the main button), **Measure speed first** (outline). Enter in the form starts.

#### 2.1.1 More settings (the Advanced section)

Every option of `kt hunt`, in groups, each with its plain label, the option in small grey type, its default and a
**Details** link. Changing one updates the command line box at once.

| Group | Label | Option | Notes |
|---|---|---|---|
| Range | Range shape: K range / family k·n² (twins only, processor only) | `hunt record` / `hunt family` | family shows k, c from, c to, table file |
| Range | Bits of K | `--k-bits` | 40 |
| Range | How many K values | `--k-count` | automatic: about 20 expected finds |
| Range | Starting point (seed) | `--seed` | a random number for each new hunt, shown (8 Dec design) |
| Range | Exactly this many digits | `--exact-digits` | on in the window (off on the command line) |
| Range | When the range is used up: go on in the next range | `--next-window` | automatic (on unless "How many K" is set) |
| Sieve | Sieve depth | `--depth` | automatic |
| Tests | Arithmetic on the processor | `--reduce` | automatic |
| Tests | Order of the tests | `--chain` | automatic (checked) |
| Tests | Spot checks, 1 in N | `--spot-check` | 100; plain order only |
| Tests | Speed trial at the start | `--load-trial` | on |
| Tests | Numbers per batch | `--batch` | automatic |
| Tests | Vector width of the processor | environment `KT_SIMD` | automatic; shown in the command as `KT_SIMD=…` |
| Device | Graphics card number | `--card` | from the device list |
| Stop | Stop after this many tests | `--max-tests` | none |

**Tools** (at the end of More settings; each one a small form with a result box): **Test one number or pair** (`kt
test`), **Time one test** (`kt time`), **Sieve only** (`kt sieve`), **Card speed** (`kt bench --device gpu`),
**Processor speed on a file of numbers** (`kt bench --file`). The card's tuning settings of `kt bench` (`--outer`,
`--local`, …, `--primes`) are under Tools → Card speed → Details, not in the hunt form.

**The command line box.** A read-only box with the exact command the window will run, a **Copy** button and the line
"The same command in a terminal does the same thing." Example:
`kt hunt record --kind twin --digits 10000 --exact-digits --seed 48213 --tag twin-10000-a3f9`.

### 2.2 Running

- **Heading:** the kind's plain name and the size ("Twin primes, 10,000 digits"), the hunt's name, the device.
- **Stages**, as a row of five steps with the current one marked: *Checking the device* → *Measuring speed* →
  *Sieving* → *Testing* → (on a find) *Proving*. Sieving has a bar ("stage 4 of about 7"; the share done comes from
  the bound reached against the expected depth). Testing has no bar: there is no end, only finds.
- **Figures** (large numbers with small labels, two or three columns): tests done; tests per second; expected time
  to the next find; finds so far (of the target, if any); time running (this session and in total); the planned
  end, if any.
- **Checks:** "Error checks: 91,584 passed, 0 failed". Under 0 failed the line is grey. A failed check turns the box
  copper and explains (Section 3, message M-CHECK-FAILED), with **What should I do?** opening the advice of the
  guide (driver, heat, overclocking, self-test, use the processor meanwhile).
- **Buttons:** **Pause** (stage 4; until then not shown), **Stop** (copper; "stops at the end of the current batch
  and saves; you can continue later"; at large sizes it names the expected wait), **Continue** after a pause.
- A line in grey at the bottom: "Closing this window does not stop the hunt. Use Stop."
- **On a find:** a notice at the top of the screen (not a pop-up that takes the keyboard), announced to screen
  readers once: "Found and proved: twin primes, 10,000 digits. [Show it]".
- **Details** (folded): the program's own last 20 lines, the chosen arithmetic and its reason, sieve depth,
  survivors, expected tests per find, the device trial results, the process id.

### 2.3 A find

- Heading: "**Proved:** twin primes, 9,999 digits", with a tick symbol in blue.
- Each member on its own line, as an expression and with its digits and its proof: "903674398635 · 2^33176 − 1 —
  9,999 digits — proved prime by the Lucas–Lehmer–Riesel test".
- The certificate: file name, "written and checked again by the program", **Show certificate** (opens the text in
  the page).
- **Check it again with the separate checker**: runs `recheck_cert.py` (it shares no code with `kt`) and shows OK or
  FAIL with the time taken. It needs Python 3 and gmpy2; if they are missing, the button explains how to install them
  and shows the command to run by hand. At large sizes the page shows the expected time first.
- **Open the results folder** · **Copy the numbers**.
- **Report text**: a ready text in a box with **Copy**: the expressions in the Prime Pages' style (`K*2^m-1`), the
  digits, the proofs used, the program and version, the certificate's name, and the PFGW commands that re-prove each
  member. Under it: "Nothing has been sent anywhere. kt makes no network connections. Whether and where you announce
  this find is your choice." and a link to the steps in Help (prover account, proof code, submission).

### 2.4 Hunts and finds (results and history)

Two tabs.

**Hunts**: every hunt record in the results folder (and in other folders the user adds), newest first. Columns
(cards on a phone): name; kind and size; finds (of target); tests done; time spent; device last used; **state**:

| State | Shown as | Action |
|---|---|---|
| running in this window | "Running" (blue) | Show |
| running elsewhere on this PC (lock held by a live process) | "Running in another kt (process 1234)" | Show (read-only, from its status file); Stop |
| lock from another computer | "Locked by computer NAME" | none; Details |
| stopped, can continue | "Stopped" | **Continue** |
| target reached | "Finished" | Continue with a new target |
| range used up | "Range used up" | **New range** (same settings, new seed) |
| stopped by an error | "Stopped: <short reason>" | Continue (after the fix), Details |
| family hunt | as above, kind "twin primes, k·n² family" | as above |

**Continue** opens a short form with only what may change on a resume (stop rules, device, threads, spot checks),
because the rest is fixed by the record; it says so in one line.

**Finds**: every find across the hunts: kind, the find as text (shortened, full on hover and on its page), digits,
date, "proved", "checked by the separate checker: yes / not yet". Opens the find's page (2.3). A filter by kind.

### 2.5 Settings

- Results folder (default for new hunts); other folders to list in Hunts.
- Appearance: follow the system / light / dark; text size (also browser zoom); reduce motion (follows the system).
- Show planned kinds of prime (greyed) in the chooser: off.
- Use of this PC, as defaults for new hunts (2.1, item 7).
- When kt starts: continue hunts that were stopped by a shutdown: off (to build, later).
- Start kt when I log in (Windows): off (later).
- Allow more than one hunt at a time: off.
- Measured speeds on this PC: a table (device, kind's first number, size, rate, date) with **Clear**.
- Where the front end keeps its settings: the folder, and **Open**.

### 2.6 Help and about

The user guide shipped with the program, shown in the page (it is already Markdown in the install folder), with a
search box; a short "First steps" page; the reference PC's table of expected times; "Reporting a find"; the
version, licence (GPL-3.0), the repository's address as text (the page opens no links by itself), and "Check for
updates: see the Releases page" (no automatic check: the program makes no network connections).

### 2.7 First run

When no settings file exists:

1. A welcome panel over the Start screen, three short steps, each with **Skip**:
   1. "Looking for graphics cards…" runs `kt devices` and shows the result in a sentence ("Found: NVIDIA GeForce
      RTX 4070" / "No graphics card found; kt will use the processor. That is fine.").
   2. "Check the card (about a minute)?" runs the self-test once, if a card was found.
   3. "Your results will be saved in Documents\kt-results. [Change…]"
2. Then the Start screen with a suggested first hunt filled in: twin primes, 5,000 digits, stop after 15 minutes,
   with the line "A short first hunt to see that everything works. A find is likely, not certain." and the
   estimate panel measuring by itself (it says so).

### 2.8 Error states

Every error is shown where it happens, in plain words, with what to do, and the program's own message under
**Details**. None uses a pop-up that blocks the page.

| Situation | What the page does |
|---|---|
| No graphics card or no OpenCL | Device list: "No graphics card found. kt will use the processor." Details: install or update the card maker's driver (Linux: the OpenCL loader too). Not shown as an error. |
| Card fails its self-test or its check at the hunt's size | Copper box: the card is marked "failed its check" in the device list and not used by Automatic until it passes again; the hunt runs on the processor and says so. Advice as in 2.2. |
| A failed check during a hunt | Running screen, copper box (M-CHECK-FAILED). The number was tested again with exact arithmetic, so the result stands; repeated failures mean the device is not reliable. |
| Disk full | The hunt stops and saves what it can; copper box: "The disk with the results folder is full…" with **Open folder** and **Continue** (enabled when space is free). Engine: a stable error code (to build). |
| Record locked by another run | Hunts list and Start: "This hunt is running in another kt (process 1234, started 10:42)." A stale lock on this PC is taken over with a notice; a lock from another computer is explained and not touched. |
| Settings differ on Continue | Cannot happen from the window (it fixes those fields); from a hand-made start: "This name is already used by a hunt with other settings. Choose another name." |
| Resume needs the card, or a processor with AVX2/AVX-512 | "This hunt was started on the graphics card at a size the processor cannot take. Continue it on a PC with a card." |
| The hunt process ended unexpectedly | "The hunt ended unexpectedly. Its last saved point is kept. [Continue] [Details]" (exit code and last lines). |
| The page lost contact with `kt gui` | Grey bar: "kt is not running. Hunts keep running; open kt again to see them." |
| Separate checker missing | On the find page: "The separate checker needs Python 3 and gmpy2…" with the commands. |

### 2.9 Closing the window during a hunt (decided)

- **The hunt keeps running.** It is its own process (1.4). The Running screen says so in a permanent line, and Stop
  is the way to end it. A browser cannot reliably ask a question when a tab closes, so the page does not try.
- **The page's server** (`kt gui`) ends by itself 10 minutes after the last page was closed. The hunt is not
  affected. Opening **kt** again starts a new server, which finds the running hunt from its lock and status file
  and shows it.
- **Windows tray icon** (stage 4): while a hunt runs and no page is open, an icon in the notification area shows
  "kt: hunting, 1 find" with **Open** and **Stop**. Not on Linux in the first versions.
- **Shutdown or log-off:** the hunt is asked to stop, as with Ctrl+C; anything not saved in time is covered by the
  stale-lock rule. "Continue hunts stopped by a shutdown when kt starts" is an option (off).
- **The phone.** The author follows work from a phone. The page is reachable only from this PC in every stage
  planned here. A later, separate option "Let devices on my home network view this page (read-only)" with its own
  token and a clear notice is possible; it needs the author's decision and a security review, and is not in the
  build order below.

---

## 3. Wording

British English, final text. A new user never sees "vfft", "Gerbicz", "LLR", "OpenCL", "tag", "seed" or "sieve
depth" without a plain explanation next to it; technical names appear in small grey type, in tooltips, or under
**Details**. Numbers use commas for thousands. "Find" is the noun for any result (twin, pair, chain, prime).

### 3.1 Navigation and Start

| Id | Text | Where / tooltip |
|---|---|---|
| N1 | New hunt | tab |
| N2 | Running | tab; tooltip when idle: "No hunt is running." |
| N3 | Hunts and finds | tab |
| N4 | Settings | tab |
| N5 | Help | tab |
| S1 | What do you want to look for? | Start heading |
| S2 | How many primes together? | step 1 |
| S3 | Single · Double · Triple · Quadruple | step 1 buttons; small text under each: "one prime", "two primes", "three primes", "four primes" |
| S4 | Which form? | step 2 |
| S5 | Proved by … | on each card, e.g. "Proved by the Lucas–Lehmer–Riesel test and Proth's test" |
| S5a | Runs on the processor and the graphics card / Runs on the processor only | on each card |
| S5b | Why only the processor? The graphics card part of kt tests numbers of the form K·2^m − 1; this form starts with K·2^m + 1. | tooltip of "processor only" |
| S5c | Planned: not available yet | greyed card |
| S6 | K and m are whole numbers the program chooses. K is odd; 2^m means 2 multiplied by itself m times. | tooltip on every equation |
| S7 | Size | heading |
| S8 | Size of the largest number, in decimal digits | label |
| S9 | Other… | preset button opening a typed field |
| S10 | Graphics card: 5,000 to about 1,183,600 digits. Processor: any size; above about 20,000 digits the processor is slow. | limits line (numbers from the engine) |
| S11 | At this size one find is expected only after about {N} years on this PC. Smaller sizes give finds much sooner. | copper notice, time over a year |
| E1 | Expected time per find on this PC: about {time} | estimate panel |
| E2 | Chance of at least {n} find(s) in {time}: about {p}% | estimate panel |
| E3 | Chance of a find in 1 day: {p}% · 1 week: {p}% · 1 month: {p}% | when "until I stop it" |
| E4 | Measured on this PC on {date}. | basis line |
| E5 | Estimated from a measurement at {size} digits on this PC. | basis line |
| E6 | Not measured on this PC yet. | basis line |
| E7 | Measure now (about {seconds} seconds) | button |
| E8 | Measuring the speed of this PC… | while measuring; screen readers told once |
| E9 | How this is worked out | link; opens: "Finds come by chance. From the size and the kind, the program knows how many numbers it must test, on average, for one find. It measures how many numbers this PC tests per second. The first divided by the second is the average time per find. Some finds come much sooner, some much later. The time to set up and to sieve is not included." |
| D1 | Device | heading |
| D2 | Automatic (recommended) | option; help: "Uses the graphics card when it is faster for this hunt, and the processor otherwise." |
| D3 | Processor: {name}, {n} threads | option |
| D4 | Graphics card: {name}, {memory} | option |
| D5 | Not for this hunt: {reason} | greyed option |
| D6 | Check this device | button; tooltip: "Runs a short self-test that checks the device calculates correctly. About a minute." |
| D7 | Checking… / Passed: this device calculates correctly. / Failed: see below. | results |
| R1 | How long to run | heading |
| R2 | Stop after a time | tick; units: minutes, hours, days; "or until" a date and time |
| R3 | Stop after finds | tick |
| R4 | Runs until you stop it. / Stops after {time}. / Stops after {n} find(s). / Stops after {time} or {n} find(s), whichever comes first. | summary |
| F1 | Where results go | heading |
| F2 | Results folder | label; buttons "Change…", "Open folder" |
| F3 | Name of this hunt | label; tooltip: "Used for the file names. To continue this hunt later, pick it in Hunts and finds." |
| F4 | Use letters, digits, - _ and . only. | validation |
| F5 | This name is already used. Pick it in Hunts and finds to continue it, or choose another name. | validation |
| U1 | Use of this PC | heading |
| U2 | Processor threads | label; options "All ({n})" and a number; help: "Fewer threads leave more of the PC free and make the hunt slower. Setting a number turns off the speed trial at the start." |
| U3 | Run at low priority, so the PC stays quick for other work | tick |
| U4 | Pause while these programs run | list, "Add program…" |
| U5 | Run only between {time} and {time} | tick |
| U6 | Keep the graphics card free while I use the PC | tick |
| B1 | Start hunt | main button |
| B2 | Measure speed first | outline button |
| B3 | More settings | fold |
| C1 | The same command in a terminal | heading of the command box; button "Copy"; line: "Typed in a terminal, this command does the same thing." |

### 3.2 More settings and Tools

| Id | Text | Details (tooltip) |
|---|---|---|
| A1 | Range shape: K range / Family k·n² | "K range: the usual search. Family: twins of the form k·n² ± 1 for one chosen k; processor only." |
| A2 | Bits of K | "How large K may be. More bits give a wider range at the same size." (`--k-bits`, 40) |
| A3 | How many values of K | "Automatic: enough for about 20 finds on average." (`--k-count`) |
| A4 | Starting point | "A number that picks where in the range the search starts and in which order it tests. Each new hunt gets a random one, so two people do not search the same numbers. Any number works." (`--seed`) |
| A5 | Exactly this many digits | "Every number found has exactly the size asked for. Without it, some may have one digit fewer." (`--exact-digits`) |
| A6 | When the range is used up, go on in the next range | (`--next-window`) |
| A7 | Sieve depth | "Before testing, the program removes numbers with small factors. Automatic stops when removing costs more time than testing." (`--depth`) |
| A8 | Arithmetic on the processor | "Automatic picks the fastest. Options: the program's own fast arithmetic for 8 or 4 numbers at once (vfft), its own arithmetic for one number (fft), or exact arithmetic with the GMP library (special, generic)." (`--reduce`) |
| A9 | Order of the tests | "Checked (recommended): a quick test first whose every step is covered by an error check (the Gerbicz check); the full proof only for numbers that pass. Plain: the proof test straight away, with spot checks." (`--chain`) |
| A10 | Spot checks, 1 in N | "In the plain order, test about 1 in N numbers again with exact arithmetic. 0 turns them off." (`--spot-check`) |
| A11 | Speed trial at the start | "About four seconds to pick how many numbers each thread tests at once." (`--load-trial`) |
| A12 | Numbers per batch | "Automatic: about 10 seconds of work." (`--batch`) |
| A13 | Vector width of the processor | "Automatic uses the widest the processor has (AVX-512, else AVX2)." (`KT_SIMD`) |
| A14 | Graphics card number | (`--card`) |
| A15 | Stop after this many tests | "For timing runs." (`--max-tests`) |
| A16 | Reset to automatic | button per group |
| T1 | Tools | heading |
| T2 | Test one number or pair / Time one test / Sieve only / Card speed / Processor speed on a file of numbers | tool names |
| T3 | These tools write no files, except a certificate if you ask for one. | note |

### 3.3 Running

| Id | Text | Notes |
|---|---|---|
| G1 | {Kind name}, {digits} digits | heading |
| G2 | Checking the device · Measuring speed · Sieving · Testing · Proving | stages |
| G2a | Sieving: removing numbers with small factors before testing. Stage {i} of about {n}. | sieve line |
| G2b | Testing: each number gets a quick test with an error check; numbers that pass are proved. | testing line |
| G2c | Proving: a candidate passed; the program is proving each of its numbers. This can take {time}. | proving line |
| G3 | Tests done · Tests per second · Expected time to the next find · Finds so far · Running for · Planned end | figure labels |
| G4 | Error checks: {n} passed, {f} failed | checks line; tooltip: "Every test carries a check that catches calculation errors (the Gerbicz check)." |
| M-CHECK-FAILED | A check found a calculation error. The number was tested again with exact arithmetic, so no result is affected. One error can be chance. More than one means this device is not calculating reliably: it may be too hot, overclocked, or need a new driver. | copper box; link "What should I do?" |
| G5 | Pause / Continue | buttons |
| G6 | Stop | copper button; tooltip: "Stops at the end of the current batch and saves. You can continue later from Hunts and finds." |
| G7 | Stopping at the end of the current batch (about {time})… | after Stop |
| G8 | Stopped and saved. You can continue it from Hunts and finds. | after stop |
| G9 | Closing this window does not stop the hunt. Use Stop. | permanent grey line |
| G10 | Found and proved: {kind}, {digits} digits. Show it | find notice |
| G11 | Paused. The PC is free; nothing is lost. | paused state |
| G12 | The range is used up: every candidate was tested. Start a new range with the same settings? | stop reason |
| G13 | Finished: {n} find(s), as asked. | stop reason |

### 3.4 A find, hunts, settings, messages

| Id | Text | Notes |
|---|---|---|
| P1 | Proved: {kind}, {digits} digits | find heading |
| P2 | proved prime by {proof} | per member |
| P3 | Certificate: {file}. Written and checked again by kt. | certificate line |
| P4 | Show certificate | button |
| P5 | Check it again with the separate checker | button; tooltip: "A small program that shares no code with kt repeats both proofs. It needs Python 3 and gmpy2." |
| P6 | Checked again: OK ({time}). / The separate checker did not accept this certificate. Please report it. | result |
| P7 | Open the results folder · Copy the numbers | buttons |
| P8 | Text for reporting this find | heading of the report box; button "Copy text" |
| P9 | Nothing has been sent anywhere. kt makes no network connections. Whether and where you announce this find is your choice. | under the report |
| H1 | Hunts · Finds | tabs |
| H2 | Running · Running in another kt (process {pid}) · Locked by computer {name} · Stopped · Finished · Range used up · Stopped: {reason} | states |
| H3 | Continue · New range · Show · Open folder | actions |
| H4 | Only the stop rules, the device and the threads can change when you continue. The rest is fixed by the hunt's record. | continue form |
| H5 | No hunts in this folder yet. Start one from New hunt. | empty state |
| H6 | Checked by the separate checker: yes / not yet | finds list |
| X1 | No graphics card found. kt will use the processor. That is fine. | |
| X2 | The graphics card failed its check, so kt will not use it. The hunt runs on the processor. | |
| X3 | The disk with the results folder is full. The hunt has stopped and saved what it could. Free some space, then press Continue. | |
| X4 | This hunt is running in another kt (process {pid}, started {time}). | |
| X5 | A hunt of this name was left locked by a program that is no longer running. kt has taken it over. | notice |
| X6 | This hunt is locked by kt on another computer ({name}). It is not touched from here. | |
| X7 | This hunt was started on the graphics card at a size the processor cannot take. Continue it on a PC with a card. | |
| X8 | The hunt ended unexpectedly. Its last saved point is kept. | with Continue, Details |
| X9 | kt is not running. Hunts keep running; open kt again to see them. | connection bar |
| X10 | The separate checker needs Python 3 and the gmpy2 package. To install gmpy2: python -m pip install gmpy2 | |
| X11 | Details | fold with the program's own message |

---

## 4. Layout and style

**Colours.** The three fixed colours and neutrals. Contrast ratios computed with the WCAG 2 formula (my
arithmetic; to be confirmed with a checker when built).

| Role | Light | Ratio | Dark | Ratio |
|---|---|---|---|---|
| Page background | #f5f7fa | | #121a22 | |
| Surface (cards, panels) | #ffffff | | #1a242e | |
| Text | #1b2733 | 15.2 on white | #e6ebf0 | 14.5 on #121a22 |
| Secondary text | #56636f | 6.2 on white, 5.8 on #f5f7fa | #7a8a99 (grey-blue) | 5.0 on #121a22 |
| Accent: main buttons, links, selection | #1f4e79 (deep blue) | 8.7 white on blue; 8.1 on #f5f7fa | #8fb4d9 (blue, lighter) | 8.1 on #121a22 |
| Copper: warnings, Stop, failed checks | #c0763b for borders, bars, icons (3.6 on white: for non-text only); #8f5524 for copper text and the Stop button's fill (6.0 white on it) | | #c0763b (4.9 on #121a22: text allowed) | |
| Grey-blue: borders, dividers, inactive | #7a8a99 (3.6 on white: borders and icons only, never body text) | | #7a8a99 | |

Rules: copper #c0763b and grey-blue #7a8a99 are never used for small text on light backgrounds; their darker forms
are. Meaning is never carried by colour alone: "failed" has a word and a symbol, "proved" a tick and a word. No
gradients, no glow, no shadows beyond a 1 px border and a faint shadow under raised panels.

**Type.** The system's own fonts: `"Segoe UI", system-ui, -apple-system, "Noto Sans", Ubuntu, sans-serif`; numbers
with tabular figures; commands and expressions in `"Cascadia Mono", Consolas, "DejaVu Sans Mono", monospace`.
Sizes: 14 (small, never below), 16 (body), 18 (large labels), 20 (headings), 28 (big figures on Running); line
height 1.5.

**Spacing.** A 4 px grid: 4, 8, 12, 16, 24, 32, 48. Controls at least 40 px high (44 px on touch screens);
radius 6 px.

**Widths.** Content at most 1,100 px wide, centred. From 900 px: two columns on Start (form; estimate panel and
command line on the right, staying in view). 600 to 900 px: one column, estimate panel under the size. Below 600 px:
one column, the tab bar moves to the bottom, figure tiles two to a row, tables become cards. Tested at 320 px wide
and at 200% zoom without sideways scrolling (except the command line box, which wraps).

**Keyboard.** Tab order follows reading order: tabs, step 1, step 2 (one stop for the group; arrow keys move within
it, as for radio buttons), size, device, run length, results, use of this PC, More settings, Start. Enter starts from
the form; Escape closes a fold or a dialog. Shortcuts shown in tooltips: Alt+1 to Alt+5 for the tabs. Every control
is a real HTML control (button, input, select, radio), so screen readers name it; live figures are in a region that
announces only finds, stops and failed checks, not every number change.

**Focus.** A 3 px outline in deep blue (light blue in dark mode) with a 2 px gap, on every focusable element; never
removed.

**Motion.** None needed: no animations except the stage marker moving and bars filling, both turned off under
`prefers-reduced-motion`. No blinking. Figures update at most once a second.

**High contrast.** Under `forced-colors: active` the page uses the system's colours and keeps borders on all
controls and panels.

---

## 5. Engine work and build order

### 5.1 What the engine and command line need

| Need | State | Note |
|---|---|---|
| Kinds registry with name, description, members | exists (work branch) | `kt_core::kind::KINDS` |
| `kt kinds` | exists (text) | |
| `kt kinds --json` with count, plain name, equation, plain line, proof, devices, size limits, kind's own options list | to build | plain names and lines as in 2.1; the options list is the cyclotomic design's 5.2 |
| `--kind`, `--finds`, `--primes`, `--next-window` | exists (work branch) | |
| `--progress json` (events of 1.4) | to build | human lines move to standard error in this mode |
| Status file `<tag>.status.json` | to build | |
| Control file `<tag>.control` with `stop` | to build | |
| Lock with holder; stale-lock takeover | to build | rule of the 8 Dec design |
| Run with no target ("until stopped") | to build | today no target means 1 find unless `--minutes` or `--max-tests`; e.g. `--finds none` |
| `kt devices --json` | to build | text exists |
| `kt selftest --device gpu --json` | to build | text exists |
| `kt selftest --device cpu` | to build | short checked tests against GMP |
| `kt estimate --kind --digits --device [--card] --json`: rate, predicted depth, tests per find, time per find | to build | from the load trial, batch trial and `Kind::tests_per_find`, which exist |
| The depth rule as a function of test time, without sieving | to build | for the estimate |
| `kt hunts --results DIR --json`: records, state, lock holder, finds | to build | records exist |
| Sieve progress: stage and share done | to build | stages exist; share done is new |
| Stable error codes (no card, card check failed, disk full, locked, settings differ, needs card, needs vector width) | to build | messages exist |
| Disk-full detection: stop and save | to build | |
| `--priority low` | to build | below-normal priority on Windows, nice on Linux |
| Pause and continue through the control file | to build | hold between batches, and at a passed check inside a long card batch |
| Pause while named programs run; time windows; card free while the PC is in use | to build | later |
| `kt report <certificate>`: the report text and PFGW commands | to build | |
| Separate checker for `kt-cert-1` and `kt-cert-2` | exists | `recheck_cert.py`, needs Python 3 and gmpy2 |
| `kt gui` (server, token, page) and `ktw.exe` | to build | |
| Installer: Start-menu entry opens `ktw.exe`; Linux desktop file | to build | |

### 5.2 Build order (each stage usable on its own)

1. **Start, run, stop, continue, find, for every kind, with automatic settings.** `kt gui`, the page, the token;
   Start with the two-step kind choice, size presets, results folder and name, stop rules; Running with stages and
   figures from `--progress json`; Stop through the control file; Hunts list with Continue; the find page (members,
   digits, proof, certificate, open folder, copy). Engine: `--progress json`, status and control files, lock holder
   and stale lock, "until stopped", `kinds --json`, `hunts --json`, error codes. The command line box is shown
   from the start (read-only). Windows Start-menu entry through `ktw.exe`.
2. **Estimates and devices.** `kt estimate`, the rate file, the estimate panel and the chance of a find; the device
   list from `devices --json`; **Check this device**; every error state of 2.8; first run.
3. **Everything else of a hunt.** More settings with every option; Tools; the report text and **Check it again with
   the separate checker**; the Finds tab; Settings; Help with the guide.
4. **Use of this PC.** Low priority (could move to stage 1 if small), real Pause, pause while programs run, time
   windows, card free while in use; the Windows tray icon; continue after a shutdown.
5. **New kinds.** Cyclotomic twins, generalised Fermat primes, and the author's forms appear as cards from
   `kinds --json`, with their own settings from their options lists: no screen code per kind. Each kind's tests
   come with it, not with the front end.

Checks for every stage: the 8 Dec design's tests still apply (same records and certificates as the command line;
refusal without the token; the 1% slowdown pass mark), plus a hunt killed in the middle and continued from the
page, a page closed and opened during a hunt, and the screens at 320 px, 200% zoom, dark mode, high contrast and
keyboard only.

---

## 6. Open points and what I was least sure of

1. **Browser page against a native window.** The author asked for a "GUI"; a page in Edge's app mode looks like a
   program on Windows, but on Linux it is a browser tab. If he wants a real window everywhere, Slint is the
   fallback, at the cost of weaker screen-reader support and a larger build.
2. **Edge app mode and WebView2 on Windows 10**: not checked on real machines.
3. **Accessibility of egui, Slint and iced**: changes quickly; the table states what was known, not re-checked.
4. **Pause.** A real pause needs engine work; until then "Pause" is not shown and Stop plus Continue does the job.
   At sizes where a card batch lasts minutes the wait to stop is long; the mid-batch save exists from 200,000
   digits.
5. **Estimates before any measurement.** I chose not to guess from another PC; a user sees "not measured yet" and a
   30-second button. The depth predicted without sieving may differ from the sieve's real depth; the estimate is
   corrected as soon as the sieve finishes.
6. **The phone.** Viewing hunts from a phone needs the page on the home network. That is a security change and is
   left out of the build order until the author decides.
7. **Plain names of the kinds** (2.1). "Cunningham pair, second kind" and "bi-twin chain" have no plainer names in
   use; the one-line description carries the meaning.
8. **The words "single, double, triple, quadruple"** for step 1 are the author's and the code's; "Other" is kept for
   forms that are not a fixed number of primes.

## 7. My calls in this design

The browser page (keeping the 8 Dec choice); the hunt as a child process with JSON progress, a status file and a
control file (changing the 8 Dec choice of a thread); hunts keep running when the window closes; the server ends 10
minutes after the last page closes; low priority on by default; random starting point per new hunt (from 8 Dec);
"exactly this many digits" on in the window; no estimate from another PC; the darker copper and grey-blue for text;
no network access for the page beyond this PC.
