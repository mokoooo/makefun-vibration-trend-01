[![u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/mokoooo/makefun-vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/mokoooo/makefun-vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Classifies a vibration time series by its trend shape and estimates when the trend started.

## Input / output

Reads one JSON line per `.in` file in `$MAKEFUN_INPUT_DIR` — `{"timestamps": [...], "values": [...]}` — and writes one JSON line per `.out` file in `$MAKEFUN_OUTPUT_DIR` (same stem): `{"label": ..., "onset_time": ...}`.

Labels:

- `sustained_rise` — a lasting upward trend
- `step_stable` — a step up to a new stable level
- `spike_recovery` — a transient spike that returns to baseline
- `no_change` — no significant trend
- `insufficient_data` — too few readings, or too short a span, to decide

`onset_time` is the estimated start of the trend, or `null` when there is none (or not enough data).

## How it works

All levels are compared in log10 space, so the classifier is scale-invariant. Sensor-floor readings are separated from the active signal by the largest gap in sorted log values, isolated glitches are removed, and the remaining trend is fitted to decide the label and the onset.

## How it runs

`main.py` (Python 3.13, standard library only, no network):

```sh
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
```

## License

MIT — see `LICENSE`.
