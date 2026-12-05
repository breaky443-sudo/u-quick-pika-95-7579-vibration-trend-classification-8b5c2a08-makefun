[![Vibration Trend Classification](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/breaky443-sudo/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-makefun/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/breaky443-sudo/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-makefun/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Classify an irregularly sampled vibration series and estimate when its
baseline changed. One JSON line in, one JSON line out:

```json
{"timestamps": [0.0, 1.2, ...], "values": [8.5, 9.2, ...]}
```
```json
{"label": "step_stable", "onset_time": 50.9925}
```

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data` (rules A/B/C from the brief).

## How it works

Python 3.13 standard library only, offline, fully deterministic
(no randomness, no time, no dict-order dependence).

1. **Inactive floor removal.** Readings logged while the sensor is
   inactive sit at a low floor (e.g. ~0.05 against a ~1.0 baseline).
   Values below 0.35x the median are inactive, not the baseline.
2. **Glitch removal.** A single reading far in log space from both
   neighbours (while the neighbours agree) is a sensor glitch and is
   dropped from the analysis. Glitches still count for rules A/B.
3. **Rules A/B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data` whatever the shape.
4. **Departure detection, in log space.** Amplitudes are
   multiplicative, so everything is compared in log space. A departure
   is a trailing 5-reading median that beats every sustained level the
   series has shown before it — the max over finished 12-reading block
   medians — by more than 0.10 in log, and stays out (the next 5
   readings' median is out too). Recurring operating levels are already
   in that running max, so switching between them is not a change, and
   brief restart transients are smoothed out by the medians. Onset is
   the midpoint between the last baseline reading and the first
   departed reading, since a departure may fall in a sampling gap.
5. **Shape.** After onset, if the tail returns most of the way to the
   baseline after a clear peak it is `spike_recovery`; else if the
   level keeps climbing through the end it is `sustained_rise`; else
   it is a step to a persistent plateau (`step_stable`). No departure
   at all is `no_change`.
6. **Rule C / confirmation.** A departure seen only in the last 2–5
   elevated readings, less than 7 days from the midpoint to the end,
   is `insufficient_data` (a decaying tail or a return to an earlier
   high regime is not C — it is `no_change`). A change is only
   confirmed with at least 7 readings at/after onset spanning at
   least 14 days.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Every `*.in` file in the input directory is classified and the matching
`*.out` file is written next to it in the output directory.

## Local verification

- Official checker (`examples/reference/checker/main.ts`) on the 8
  public dev cases: **8/8 pass** (dev-1 sustained_rise 39.09,
  dev-2/5/8 no_change, dev-3 insufficient_data, dev-4 step_stable
  74.34, dev-6 step_stable 50.99, dev-7 spike_recovery 38.99).
- Two runs over the dev set are byte-identical.
- Synthetic checks: flat + level switching, +30% step, linear rise,
  spike with recovery, <15 readings, <14-day span, and a 3-reading
  tail-only departure (rule C) are all classified as expected.
- A 30,000-reading case runs in ~0.2 s, well inside the 1.2 s cap.

## License

MIT — see `LICENSE`.
