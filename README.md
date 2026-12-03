# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Rapisterr/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Rapisterr/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): read an irregularly sampled vibration series, classify its underlying trend, and estimate the start of any lasting or temporary change.

## Usage

Python 3.13, standard library only. `main.py` reads a UTF-8 JSON line from a `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes a UTF-8 JSON line to the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`), same stem.

Input: `{"timestamps": [...], "values": [...]}` — equal-length arrays, times strictly increasing elapsed days in [0, 3650], values finite positive amplitudes.

Output: `{"label": "<label>", "onset_time": <number|null>}` — exactly these two keys. `onset_time` is a finite number within the input time range for a change, else `null`.

Labels: `sustained_rise` / `step_stable` / `spike_recovery` / `no_change` / `insufficient_data`.

## Method

All work happens in log10 amplitude space, where multiplicative level changes become additive shifts:

1. **Floor split** — inactive "floor" readings (a tight low cluster separated by a large value gap) are excluded from counting. Fewer than 15 active readings, or an active span under 14 days, is `insufficient_data` (rules A/B).
2. **Glitch removal** — a reading far from its neighbours while the neighbours agree is an isolated glitch, not a level.
3. **Operating-level split** — when two level clusters interleave in time, the lower one is dropped from level tracking only (a plain median would fake a step when the mix of levels shifts).
4. **Spike check** — a dense, brief, tall run of elevated readings with a recovery to baseline afterwards (and no second run of comparable height, which would be a cycle) is `spike_recovery`.
5. **Rule C** — 2–5 elevated readings only at the very end, starting under 7 days before the last active reading, is `insufficient_data` (unless the tail decays, starts after a long gap, or matches an earlier level).
6. **Two-segment fit** over window levels (3-window moving median, so daily/weekly cycles do not drag the breakpoint): a rising second segment is a `sustained_rise` (onset from the line intersection); otherwise a `step_stable` (onset from a least-squares changepoint over the readings near the breakpoint).

Deterministic, no randomness. Runs in ~0.15 s on a 30,000-reading series (cap is 1.2 s per case).

## Results

- Public examples (kit grade-local): **8/8**
- Synthetic edge cases (glitch, long gap, restart transient, step across inactive period, tail-only rise = rule C, <15 readings, <14-day span, bimodal levels, cycles, sparse spikes): **33/33**
