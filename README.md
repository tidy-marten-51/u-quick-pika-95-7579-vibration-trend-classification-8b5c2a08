# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tidy-marten-51/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tidy-marten-51/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for make.fun's "Vibration Trend Classification and Onset Estimation" bounty ($20 USDC, winner takes all). Given one vibration-amplitude series (timestamps in elapsed days, positive values), it classifies the trend as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, and estimates the onset time of a change when there is one.

## How it works

`main.py` (Python 3.13 standard library only, deterministic) reads one JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line `{"label": ..., "onset_time": ...}` per `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

1. **Floor split** — inactive low readings (a tight low cluster well below the main level, interleaved with it in time or separated by a ratio ≥ 5) are treated as floor, not signal. A step's low part sits entirely before its high part, so it is never split off.
2. **Glitch removal** — isolated readings far from a rolling median are dropped from shape analysis (their timestamps still count for the data-sufficiency rules).
3. **Rules A/B** — fewer than 15 active readings, or an active span under 14 days, is `insufficient_data`.
4. **Change-point fits** — a step fit in log space and a flat-plus-linear rise fit in linear space (prefix sums, fast even at 30,000 points). A change is real when the post/pre median ratio clears 1.15, or a tall brief peak clears 1.8×.
5. **Shape** — post-onset segment medians separate a spike (peak then recovery toward baseline) from a sustained rise (level keeps climbing) and a step (level plateaus).
6. **Onset** — for a rise, a line fitted to the first few post-onset readings is extrapolated back to the pre-onset level; for a step or spike, the smoothed series' crossing of the mid-level between baseline and early post-onset level, near the fitted change.
7. **Rule C and confirmation** — a departure seen only in the last 2–5 elevated readings inside 7 days is `insufficient_data`; a change needs ≥ 6 pre-onset readings spanning ≥ 10 days and ≥ 7 post-onset readings spanning ≥ 14 days, else `no_change`.

## Local results

All 8 dev cases pass the kit's reference checker (100/100): sustained rise, both steps, the spike, the three no-change cases, and the insufficient-data case. Output is byte-identical across repeated runs.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```
