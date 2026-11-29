# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tothimai196xx-lgtm/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/tothimai196xx-lgtm/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies an irregularly sampled vibration series into one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`, and estimates the onset of any change.

## Method

- Work in log10 space; split off low inactive-floor readings with a
  2-means split on log values, accepted only when a real valley exists
  and the lower cluster looks like floor (time-overlapping, or far below
  and sparsely sampled) — never a pre-step level or a spike cluster.
- Drop isolated glitches with a two-sided median filter.
- Enforce the spec's rules A (fewer than 15 active readings) and B
  (active span under 14 days), and rule C (a 2–5 reading elevated tail
  at the very end, checked before model fitting so a tail bump cannot
  hijack the shape models; an earlier confirmed change wins over C).
- Fit flat / step / flat-then-linear / flat-then-quadratic /
  flat-high-flat (spike) models on equal-count binned medians and pick
  the valid one with the lowest error; a rise must still be rising at
  the end, a spike must recover toward baseline.
- Onset is the midpoint between the last pre-change reading and the
  first sustained post-change reading (the oracle's bracketing
  convention); rises use a clear-departure crossing, accelerating rises
  use the fitted quadratic's onset.
- Confirmed-change gates (≥6 pre-onset readings spanning ≥10 days,
  ≥7 post-onset readings spanning ≥14 days) are enforced; unconfirmed
  departures fall back to `insufficient_data`.

Python 3.13, standard library only. `main.py` reads one JSON line from
each `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes
one JSON line `{"label": ..., "onset_time": ...}` per case to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

## Dev score

8/8 public examples pass the reference checker (onsets within tolerance;
dev-1, dev-4 and dev-6 match the reference onset exactly). Typical
runtime ~50 ms per case (cap 1.2 s); a 30,000-reading series runs in
~0.2 s and is deterministic.

---

<sub>Entered on [make.fun](https://make.fun/?ref=wxz47nrz&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
