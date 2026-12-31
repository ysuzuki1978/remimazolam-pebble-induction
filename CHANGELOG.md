# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/), and this project adheres to
[Semantic Versioning](https://semver.org/).

## [1.1.0] — 2027-01-01

### Changed
- Run window: the patient (age, weight, height, sex, ASA-PS) and the bolus are
  shown on two lines at the top, so the values behind the prediction stay
  visible during induction.
- Run window: Ce is drawn in seven-segment digits that fill the remaining
  screen (about 100 px high on Pebble Time 2, previously a 42 px font).
- Run window: ke0 moved onto the Cp line (without the "/min" unit) and the
  button hint moved onto the LOC line until LOC is recorded.

The PK model, ke0 and the RK4 integration are unchanged; the host validation
still passes.

## [1.0.0] — 2026-05-30

First public release.

### Added
- Real-time remimazolam effect-site concentration (Ce) predictor for Pebble
  Time 2 (`emery`) and Pebble Time (`basalt`).
- Patient/bolus input form (Age, Weight, Height, Sex, ASA-PS, bolus in mg) with
  persistence across launches.
- Run window: live Ce (µg/mL), ke0 in use, elapsed time, plasma Cp; SELECT
  records the concentration at loss of consciousness (LOC).
- Faithful C port of the Masui 2022 PK model, numerical ke0 (bisection of the
  effect-site equation), and RK4 effect-site integration (dt = 0.01 min).
- Host validation harness comparing the C port to the original JavaScript
  engine (ke0 within ~3e-7, Ce within ~1e-7 µg/mL) and a bracket-validity check
  across 320 in-range patients.
- MIT license, medical disclaimer, and documentation for public release.

### Fixed
- Numerical ke0 now runs on **real Pebble Time 2 hardware**. newlib's
  double-precision `__ieee754_sqrt` and `__ieee754_exp` fault on this loader (an
  `ldrd` constant-table load); the cubic root finder and ke0 evaluation were
  reworked to single-precision float using only `+ − × ÷` with libm-free sqrt
  (Newton–Raphson) and exp (range reduction + Taylor). The algorithm and
  host-validated results are unchanged.

[1.1.0]: https://github.com/ysuzuki1978/remimazolam-pebble-induction/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/ysuzuki1978/remimazolam-pebble-induction/releases/tag/v1.0.0
