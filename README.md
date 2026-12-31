# Remi Induction — Remimazolam effect-site concentration predictor (Pebble Time 2)

A Pebble watchapp that predicts the **effect-site concentration (Ce)** of
remimazolam in real time during anaesthetic induction, and records the
concentration at loss of consciousness (LOC).

Ported from the induction module of the web app `remimazolam_TCI_TIVA`. The
pharmacokinetic/dynamic engine — the Masui 2022 model, ke0, and the RK4
effect-site integration — is reproduced to within ~3e-7 of the original
JavaScript engine on the host (see [Validation](#validation)), per the project
requirement that the concentration calculation must not be altered.

> ## ⚠️ Disclaimer — research / educational use only
>
> **This software is provided for research and educational purposes only. It is
> NOT a medical device, is NOT approved by any regulatory authority, and must
> NOT be used for clinical decision-making, diagnosis, treatment, or patient
> care.** Effect-site concentrations are model predictions and may differ from
> real concentrations. The author accepts **no responsibility or liability**
> for any use of this software. It is distributed **WITHOUT ANY WARRANTY**. Use
> entirely at your own risk. See [LICENSE](LICENSE) and
> [DISCLAIMER.md](DISCLAIMER.md).

## What it does

1. **Patient form** — enter Age, Weight, Height, Sex, ASA-PS and the induction
   bolus (mg). Values persist across launches.
2. **Start** — initialises the central compartment with the bolus and advances
   the 3-compartment PK + effect-site ODE by RK4 every 0.6 s (one tick =
   exactly 0.6 s of simulated time, matching the original engine).
3. **Live display** — the patient and bolus as entered (two lines at the top),
   effect-site Ce (µg/mL) in seven-segment digits that fill the rest of the
   screen, elapsed time, and plasma Cp with the ke0 in use.
4. **LOC** — press SELECT at loss of consciousness to record Ce and the elapsed
   time.

Buttons in the run window: **SELECT** = record LOC · **UP** = pause/resume ·
**BACK** = return to the form.

## Screenshots

The two form screens were captured on the Pebble Time 2 (`emery`) emulator,
the run window on a physical Pebble Time 2.

| Patient form | Edit a value | Live prediction, LOC recorded |
|:---:|:---:|:---:|
| <img src="screenshots/input_form.png" width="190"> | <img src="screenshots/numwindow.png" width="190"> | <img src="screenshots/run_loc.png" width="190"> |
| Age / Weight / Height / Sex / ASA-PS / Bolus | up / down + select | Patient and bolus, Ce, time, LOC record, Cp and ke0 |

## Scientific basis

The pharmacokinetic model, the effect-site rate constant ke0, and the
parameters are from the published Masui population PK model for remimazolam:

> Masui K, Stöhr T, Pesic M, Tonai T. A population pharmacokinetic model of
> remimazolam for general anesthesia and consideration of remimazolam dose in
> clinical practice. *J Anesth.* 2022;36(4):493–505.

Published pharmacokinetic models (equations and parameters) are scientific
facts and are implemented here as such. Please cite the original paper. This
project is an independent implementation and is not affiliated with or endorsed
by the model's authors.

## Build & run

Requires the Pebble SDK (`pebble-tool`). This project targets **emery**
(Pebble Time 2) and **basalt**.

```sh
pebble build
pebble install --emulator emery      # run in the emulator
pebble install --phone <ip>          # install to a paired watch/phone
pebble logs --phone <ip>             # view APP_LOG output
```

Active SDK during development: 4.9.169 (arm-none-eabi-gcc 14.2) for v1.0.0;
v1.1.0 was built with SDK 4.44 and the on-device ke0 for the default patient
was confirmed unchanged (0.221).

## Validation

`validation/` proves the C port reproduces the original JavaScript engine:

```sh
bash validation/run_validation.sh
```

- `reference_gen.js` replays the **original** JS engine (a frozen copy of
  `masui-ke0-calculator.js` plus the verbatim `updateStateRK4`) over 8
  representative/boundary patients × 21 timepoints and emits `reference_data.h`.
- `test_pk_model.c` compiles `src/c/pk_model.c` on the host and compares ke0,
  the PK parameters, and the Cp/Ce time series against those golden values.
  Result: **ke0 within ~3e-7, Ce within ~1e-7 µg/mL** of the JS engine.
- `bracket_check.js` confirms, across the full input space (320 patients,
  BMI 12–50), that the ke0 root always lies in the bisection bracket
  **[0.12, 0.35]** and no exponential rate constant intrudes there.

## ke0 and the libm constraints on Pebble Time 2 hardware

`ke0` is found as the root of the Masui effect-site equation `f(ke0)=0`. The
original web app uses a Newton-refined Brent search; here it is a fixed-bracket
**bisection** of the same `f`, which converges to the *same* root (a
mathematical invariant — confirmed equal to the JS value on the host).

Getting the numerical solver to run on **real Pebble Time 2 hardware** required
working around its C library:

- The Cortex-M33 has a **single-precision** FPU only; `double` is soft-float.
- newlib's double-precision `__ieee754_sqrt` and `__ieee754_exp` **fault on
  this loader** — they load their constant tables with an `ldrd` instruction
  that faults (confirmed by disassembling the crash program counters). `bare
  sqrt`, and even `pow(x, 0.5)` (which newlib special-cases into
  `__ieee754_sqrt`), crash. `pow(x, 0.75)` survives because its general path
  computes exp/log inline and never calls those routines.

The fix: the cubic root finder and the ke0 evaluation are computed entirely in
**single-precision float** (hardware FPU) using **only `+ − × ÷`**, with
libm-free square root (Newton–Raphson) and exponential (range reduction +
Taylor series). No `sqrt`/`exp`/`pow(.,0.5)` calls remain in the hot path. The
algorithm is unchanged and still matches the JS engine on the host to ~3e-7, so
ke0 and the concentration calculation are preserved. **Verified on physical
Pebble Time 2 hardware**: the numerical ke0 (e.g. 0.2206 for the default
patient) computes on-device. A physiological-range guard falls back to the
published Masui **regression** estimate if the evaluation ever misbehaves, so a
grossly wrong ke0 is never used.

The older SDK 4.9.77 (gcc 4.7.2) was evaluated but its newlib `libm` faults on
this target, so it is not used.

## Project layout

```
src/c/pk_model.{c,h}   PK/ke0/RK4 core — platform-independent (host + ARM), math.h only
src/c/fmt.{c,h}        float/time formatting (Pebble snprintf lacks %f)
src/c/ui_input.c       patient/bolus form (MenuLayer + NumberWindow)
src/c/ui_run.c         real-time Ce display + LOC recording (app_timer)
src/c/bigdigits.{c,h}  seven-segment digits for the large Ce readout
src/c/main.c           entry point, shared state, persistence
src/c/app.h            shared types and window navigation
validation/            host validation harness (see above)
```

## Version

Current: **v1.1.0**. See [CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE) © 2026 Yasuyuki Suzuki. Provided WITHOUT WARRANTY; see the
disclaimer above and [DISCLAIMER.md](DISCLAIMER.md).
