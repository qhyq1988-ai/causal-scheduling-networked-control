# Causal scheduling for rate-limited tracking

[![Reproduce E1–E6](https://github.com/qhyq1988-ai/causal-scheduling-networked-control/actions/workflows/reproduce.yml/badge.svg)](https://github.com/qhyq1988-ai/causal-scheduling-networked-control/actions/workflows/reproduce.yml)

When can an encoder save transmissions by deciding **when** to send after seeing the data? This repository compares fixed and causal occupancy under matching observation, payload and deadline rules. It includes integer optimizers, finite certificates, an event-driven joint simulation and the data behind six figures.

A fixed schedule can be irregular. Its occupied slots are chosen in advance. A causal schedule can condition occupancy on the observed prefix. Silence is observable at the known delivery bound. The objective counts the largest number of paid frames over all admissible histories. A charging rule for a terminal heartbeat is stated separately. This cost does not determine the number of reserved slots, radio energy or wall-clock performance.

![Exact fixed and causal totals for the nested graph](docs/E2_matched.svg)

On the same ten-command graph, 256 sequential releases require 197 fixed transmissions or 134 causal transmissions. The saving is 63. Subtracting the linear benchmark of 128 from the causal cost answers a different question and gives 6.

## Changes in v1.1.0

- [Fixed and causal waiting times](experiments/certificates/fixed_delay.py) compare complete normalized value vectors on 144 binary graphs and check a seven-letter case by all eight transitions.
- [The joint bounds](reference/tables/E6_bounds.csv) now include both closed endpoints, 12.07 and 12.55 seconds. The prediction age stays at 6.24 seconds. One extra hundredth of a second is certified for the final hold only.
- The full run checks 17 paired feedback ablations and eight pairs of mission horizons. See the [protocol and peak definitions](docs/REPRODUCING.md#receiver-and-peak-definitions) for the interpretation of intermediate RK4 states.
- The original [v1.0.0 snapshot](https://github.com/qhyq1988-ai/causal-scheduling-networked-control/releases/tag/v1.0.0) remains available. Existing replay records and E1–E5 reference data are unchanged.

## Reproduce from a clean checkout

Use 64-bit CPython 3.12 with assertions enabled. No solver, GPU or account is needed. Install the pinned packages once. The calculation then runs offline. Use a writable directory with a new name for each run.

```sh
git clone https://github.com/qhyq1988-ai/causal-scheduling-networked-control.git
cd causal-scheduling-networked-control
git checkout v1.1.0
python -m venv .venv
```

Activate with `source .venv/bin/activate` on Linux or macOS, or `.\.venv\Scripts\Activate.ps1` in PowerShell. Then run

```sh
python -m pip install --only-binary=:all: -r requirements.txt
python run.py --out build/full
```

Success prints **PASS E1-E6** and writes [the run record](docs/REPRODUCING.md#output-layout) to `build/full/run.json`. Omit `--out` to get a new directory automatically. The default run regenerates all 314 replay records. The separate command `python run.py --check-inputs` verifies the bundled sample and reference digests only.

## Explore the results

| Group | Main comparison | Regenerated evidence | Figure |
|---|---|---|---|
| E1 | A speed change moves the decision deadline across a slot | [Pulse optima](reference/tables/E1_pulses.csv) and [3,000 tree tests](reference/tracking/tree.json) | [Deadlines](docs/E1_deadline.svg) |
| E2 | Fixed versus causal schedules on the same task | [Two axes](reference/tables/E2_matched.csv) and [ten commands](reference/tables/E2_nested.csv) | [Paid frames](docs/E2_matched.svg) |
| E3 | Minimum expansion over every input subset | [927 small graphs](reference/tables/E3_threshold.csv) and [complete alphabets](reference/tables/E3_cube.csv) | [Paid fraction](docs/E3_expansion.svg) |
| E4 | One or two distinct contacts with a common slope | [49,152 exact budgets](reference/contacts/budgets.csv) and [excess](reference/tables/E4_excess.csv) | [Excess over N/2](docs/E4_excess.svg) |
| E5 | Rolling deadlines, terminal opportunity and paid payload rules | [Periods](reference/tables/E5_periods.csv), [budgets](reference/tables/E5_costs.csv) and [full vectors](reference/rolling/states.npz) | [First gap](docs/E5_heartbeat.svg) |
| E6 | Two nonlinear joints with an 80-bit frame | [Bounds](reference/tables/E6_bounds.csv), [trials](reference/tables/E6_trials.csv) and [ablations](reference/tables/E6_ablation.csv) | [Guarantees](docs/E6_bounds.svg) |

### Three checks to try first

- In the two-axis pulse task, the first bit becomes due exactly at the second slot when the first speed is 1. A truthful causal encoder pays once. At speed 0.999 it pays twice. The fixed optimum stays at two.
- For one binary arrival per ordinary slot, closing immediately at the last slot costs N even with a long decoding allowance. With one optional charged heartbeat and delay three, truthful and free payloads first differ at N = 14, at seven and six payments. At delay four both limiting rates are 1/3.
- For the joint task on [12.07, 12.55] seconds, truthful causal and fixed designs need two and three frames, including initialization. Permitting a prediction index in the fixed angle field reduces that fixed optimum to two. For 100 seconds with truthful fields the causal optimum is only bracketed between 15 and 17, with a fixed lower bound of 19.

## Scope and reuse

Read the [experimental protocol and data dictionary](docs/REPRODUCING.md) for inputs, stopping rules, assumptions, tolerances and limitations. The full-state calculations and rational enclosures verify finite claims. The asymptotic classifications require mathematical arguments beyond these plotted curves. The joint results use simulated physics. Some additional tests intentionally perturb the equilibrium or test ambiguity instead of tracking.

The original research software is distributed under the [MIT license](LICENSE). The [derived input profile](evidence/README.md) uses [UR3 CobotOps](https://doi.org/10.24432/C5J891) under CC BY 4.0 with separate attribution and reconstruction instructions. Two sensitivity cases and their matched diagnostics use that waveform. No robot hardware was used.

For a reproducible citation, identify the repository, tag, exact commit and experiment group. This repository contains research software and data. It makes no claim of journal publication. Development and verification of the reproduction package used OpenAI Codex.
