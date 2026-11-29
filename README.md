# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.12/3.13, stdlib only) classifies a vibration series as
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or
`insufficient_data`, and estimates the change onset time.

Method: detect the low inactive floor by the largest ratio gap in sorted
values (verified by time overlap, so a genuine low baseline is never split
off); drop isolated glitches by local-median deviation; apply rules A
(<15 active readings) and B (active span <14 days); find change points with
a winsorized mean scan plus a short-window bump scan; refine onset with a
continuous piecewise-linear kink fit (log and linear space) walked back to
the first elevated reading; classify the post-onset shape from early/late
third medians, peak and slope (rise / step / spike-with-recovery); finally
check rule C (2–5 elevated readings only at the very end, last-active minus
bracket midpoint <7 days), excluding decaying restart transients and returns
to an earlier high regime. Deterministic, no network, no clock.
