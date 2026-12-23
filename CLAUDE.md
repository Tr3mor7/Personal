# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Layout

Each top-level folder is a standalone project with its own README, tests,
`.gitignore` and dependencies. Keep it that way:

* A project never imports, references or shares files with another project, so
  any folder can be moved to its own repository as is.
* A new project gets its own folder, README, tests and `.gitignore`, plus a row
  in the table in the root `README.md`.
* Change only the project the task is about.

| Project | Language | Run the tests |
|---|---|---|
| `gromacs-tiling/` | Python 3.6+, standard library only | `python3 -m unittest discover -s tests` (from the project folder) |
| `martini3-backmap/` | Python 3.8+, NumPy only | `python -m unittest discover -s tests -v` |
| `tape-motion-tracking/` | MATLAB R2020a+ (core also runs in GNU Octave) | `addpath('tests'); test_track_tape_motion` |
| `drv2605l-haptic-lra-erm/` | Arduino (ESP32 / Uno / Nano) | `python3 -m unittest discover -s tests` (from the project folder; needs `g++` or `clang++`) |

## Scope rules

* **`gromacs-tiling` only does tiling.** It tiles coordinates and rebuilds the
  topology and index to match. It must never create, edit or rewrite `.mdp`
  files; the index group names stay the same precisely so the user's `.mdp`
  files work unchanged. Don't add equilibration, minimisation or run-parameter
  logic to it.
* GROMACS commands are run as `gmx_mpi`, not `gmx`.
* Don't add dependencies a project doesn't already have (for example, keep
  `gromacs-tiling` on the standard library and `martini3-backmap` on NumPy only)
  unless asked.

## Script conventions

* **Scripts prompt for their input and output paths.** Run with no arguments, a
  script asks for each input file, output folder and output file name in turn,
  with defaults shown in brackets, and asks before overwriting anything.
  Command-line flags may supply the same paths, and a path given as a flag is
  used without asking. MATLAB tools use file and folder dialogs (`uigetfile`,
  `uigetdir`) for the same purpose. `martini3-backmap` is the exception: it
  takes flags only and overwrites existing output without asking.
* Never hard-code personal paths, file names or data locations.
* Keep the analysis core separate from the prompts so it can be tested without
  interaction (for example `track_tape_motion.m` vs. `tape_motion_batch.m`).
* Tests use small synthetic data generated in the test itself, and fakes for
  external programs (such as a fake `gmx_mpi` on `PATH`), never real data or
  recordings.
* Never commit simulation outputs, recordings, photos, spreadsheets or study
  data. Check `git status` before committing, and add any missing file type to
  that project's `.gitignore`.

## Labels and naming

* Keep course details out of code and labels: no course codes, assignment,
  lab or class names, instructor names or due dates in file names, column
  headers, sheet names, plot titles, comments, defaults or READMEs. Name things
  after what they measure or do.
* Labels must match what the code actually does (e.g. a column called
  `…Every30Frames…` must really sample every 30 frames).

## READMEs

Every project README covers: the problem, what the tool does, requirements,
inputs and outputs, how to run it, and how to run the tests. Write in plain,
direct prose.

## AI disclosure

Every project README, and the root README, ends with an `## AI disclosure`
section. Use this wording:

```
## AI disclosure

This code was written with the support of Claude Code (Anthropic's AI coding assistant).
The project and its design were directed and reviewed by Gurnoor Hayer.
```

When the work started from the author's own scripts, say so, as in
`tape-motion-tracking/README.md` ("…assistant), starting from scripts by
Gurnoor Hayer.").

## Git

* Work on a branch and open a pull request for review; don't push to `main`.
* Ask before pushing.
