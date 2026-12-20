# EasySpin development guide for coding agents

EasySpin is a MATLAB toolbox for analyzing, simulating and fitting EPR spectra and magnetometry data. Read [releasing/README.md](releasing/README.md) only for build or release work. This guide covers [CONTRIBUTING.md](CONTRIBUTING.md), which is for human contributors.

## Layout

- `easyspin/`: public functions, one per file, and the test runner `estest`.
- `easyspin/private/`: internal helpers, callable only from `easyspin/*.m`.
- `tests/`: one test per file, named `<function>_<description>.m`. Reference data is in `tests/data/`, helpers such as `areequal` in `tests/private/`.
- `docsrc/`: hand-written HTML documentation.
- `examples/`: example scripts grouped by topic.
- `releasing/`: build and doc scripts (`docbuilder.pl`, `buildsystem/esbuild.m`).
- `documentation/` (built docs) and `scratch/` are gitignored.

## Physics conventions

- Units: spin operators in hbar, couplings (`A`, `D`, `J`, `ee`, `Q`, `nn`, ...) in MHz, `Exp.mwFreq` in GHz, fields in mT, Euler angles in radians, temperatures in K.
- Microwave polarization is fixed in the lab frame. Positive B points along z(Lab), negative B along -z(Lab).
- Orbital angular momentum (`Sys.L`) is not fully supported throughout EasySpin.
- Spin dynamics mostly uses the rotating-wave approximation, but simulating without it must remain possible.

## Terminology

- A **sequence** is pulses and delays (`Exp.Sequence`). An **experiment** is a sequence plus an incrementation/sweep scheme (3pESEEM, HYSCORE, MimsENDOR).
- saffron has two engines, a full-space one and one operating on two electron manifolds at a time.
- `Sys.lwAnisoG` is an orientation-dependent Gaussian FWHM, not a strain (`HStrain` is a deprecated alias). Its future Lorentzian counterpart is `lwAnisoL`. `lw` and `lwpp` are isotropic convolutional broadening.

## Code

- When asked for a specific fix, make it at the most general level that makes sense. Ask first if that changes a public interface.

### Style

- **Target MATLAB R2021b**, core MATLAB only. `chkmlver` enforces R2021b, so version checks for older releases are dead code.
- Use 2-space indentation, camelCase names, and two spaces before a trailing `%` comment unless it is aligned with neighboring comments.
- Readability beats performance and cleverness. Keep the spin physics simple, general and visible, and avoid special-case implementations unless they are much faster. Prefer speedups that restructure the physics over generic numerical machinery (e.g. fewer grid points, not batched `expm`). Write intent out explicitly, with a comment, rather than compressing it into generic loops.
- Leave physical factors out where they don't apply instead of setting them to 1.
- Use analytical derivatives instead of finite differences when feasible.
- Cite equations from papers (author, journal, DOI, equation number).
- Public functions accept strings for char arrays and string arrays for cell arrays of char arrays. Add this to any public function you change.
- Pass a function only the data it needs, in few arguments: one or two struct fields as separate arguments, the whole struct when it uses many (list those fields in its header).
- Share code between related functions, but keep private helpers few, with simple interfaces. Keep few-line steps inline rather than in one-line helpers.

### Structure and shared helpers

- Inputs to most physics functions are the structures `Sys` (spin system), `Exp` (experiment) and `Opt` (options). Common helpers:
  - `validatespinsys` normalizes and checks `Sys`.
  - The `p_*.m` helpers (`p_sweepaxis`, `p_temperature`, `p_sampletype`, ...) parse shared `Exp` fields. Reuse them, and put new shared parsing into a small `p_*` helper, not a general `Exp` parser.
  - `adddefaults(User,Default)` merges defaults, and `parseoption` parses enumerated string options.
  - `logmsg(level,fmt,...)` writes log output, controlled by `Opt.Verbosity`.
- Simulation functions (`pepper`, `garlic`, `salt`, `chili`, `saffron`) consist of a public wrapper and a local `<name>_single(Sys,Exp,Opt)`. The wrapper checks the arguments, parses the `Exp` and `Opt` fields that don't depend on `Sys` once (with `p_*` helpers, saffron also with `s_sequencer`), stores derived flags in lower-camel `Opt` fields (e.g. `Opt.methodID`), and calls `compisoloop` with `@<name>_single` to loop over components and isotopologues. `_single` doesn't parse these again; it calls `validatespinsys` and does everything that depends on `Sys`. New simulation functions follow this pattern.

### Conventions

- **Timing and progress:** time with `t = tic; toc(t)`. Loops print a counter about every 10% via `logmsg(1,...)`, without backspaces. No remaining time, progress bars or per-stage timings. Low-level solvers (`resfields`, `resfreqs_matrix`, `endorfrq`) don't report run time; top-level functions report it in the `=end=` banner, formatted by `elapsedtime`.
- **Powder grids:** a function that treats equivalent spins differently (`Opt.Nuclei`, `Opt.Spins`, hybrid core nuclei, ...) must pass `electronLabels`/`nucLabels` to `p_gridsetup`, or the grid is too small.
- **MEX files:** the `*.c` sources in `easyspin/private/` ship with binaries for Windows, Linux and macOS (`.mexw64`, `.mexa64`, `.mexmaci64`). After changing C code, recompile with `easyspin compile`, using the release that built the committed binaries (currently R2024b), and check that they load in R2021b. Avoid `//` comments. After an interface change, the Linux and macOS binaries must be rebuilt, or the callers break there.

### Editing files

- Text files are UTF-8. Some files have CRLF line endings, others LF; keep each file's. Shell edits (`sed -i`, `perl -pi`) can convert a whole file, and `perl -pi` leaves `.bak` files on Windows, so check `git status --short` and `git ls-files --eol <file>` afterwards.
- Remove trailing whitespace only after text. Whitespace-only lines stay as in HEAD.

## Tests

Before writing or changing a test, read [tests/README.md](tests/README.md). Run tests with `estest`, with `easyspin/` on the path:

```matlab
estest pepper_c2h       % one test
estest pepper* garlic*  % all tests matching any of the patterns
estest pepper* -t       % with timings
estest pepper_c2h -d    % display results, for investigating a failure
estest blochsteady_simple -r   % regenerate regression reference data
```

From the shell (`matlab` is on PATH), MATLAB startup dominates the run time, so put all patterns into one call:

```sh
matlab -batch "addpath('easyspin'); estest resfields* pepper* eigfields*"
```

- **Never run the full suite (plain `estest`)**: it takes very long. Run the tests of the changed functions and their affected callers. `estest * -t` is parsed as `estest()*(-t)` and runs the full suite.
- Tests of `cardamom`, `saffron` and `spidyan` are very slow. Run them only when those functions changed.
- Regenerate reference data (`-r`) only when you are sure the new results are correct.
- If a test crashes with "Out of memory", rerun it alone before suspecting the code. The `saffron_thyme_*` tests need the most memory.
- Hide figures when running code that plots (`set(groot,'DefaultFigureVisible','off')`). Run each example wrapped in a function, since many call `clear`.

## Documentation

- **Header help:** except for GUI functions, every public function starts with `% name  one-line description`, then usage, inputs and outputs, followed by `if nargin==0, help(mfilename); return; end`.
- **Doc pages:** `docsrc/` has one hand-written HTML page per public function (`pepper.html` etc.). `funcsalphabet.html` and `funcscategory.html` list all functions.
- **HTML:** in HTML you write or edit, close `<p>`, `<li>`, `<tr>` and `<td>` explicitly.
- **Audience:** users without advanced math. Use nontechnical but precise language, and leave derivations to code comments and tests.
- **Tab completion:** `easyspin/functionSignatures.json` holds the signatures of the public functions. The test `function_signatures_completeness` checks that it is complete.
- **Release notes:** add an entry to `docsrc/releases.html` only for significant user-visible behavior changes and incompatibilities, not for small feature extensions, latent-bug fixes or stricter validation of unusual input. Ask when unsure, and keep entries concise.

## Checklist: adding or changing a public function

- Add or update tests.
- Update the header help, the doc page and the user guides in `docsrc/`.
- Update `functionSignatures.json` for new functions and interface changes.
- Add new functions to `docsrc/funcsalphabet.html` and `docsrc/funcscategory.html`.
- Add a release note only if the change meets the bar above.

## Commits

- Don't commit anything unless asked.
- Commit messages are one short, specific, lowercase line without body or trailers (such as Co-Authored-By), prefixed with the affected function where that applies (`resfreqs_perturb: fix bug in g strain calculation`). Reference issues as `(closes #N)`.
- Keep separate lines of work in separate commits, unless the changes are small and don't affect interfaces significantly.
- Before proposing a commit, check `git status` for stray files (`.bak` files, scratch output).
