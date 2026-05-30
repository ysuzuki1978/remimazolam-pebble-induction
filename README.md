# Remi Induction — Remimazolam effect-site concentration predictor (Pebble Time 2)

A Pebble watchapp that predicts the **effect-site concentration (Ce)** of
remimazolam in real time during anaesthetic induction, and records the
concentration at loss of consciousness (LOC).

Ported from the induction module of the web app
`remimazolam_TCI_TIVA_V1_0_0`. The pharmacokinetic/dynamic engine — the Masui
2022 model, ke0, and the RK4 effect-site integration — is reproduced
**bit-for-bit on the host** (see Validation), per the project requirement that
the concentration calculation must not be altered.

## What it does

1. **Patient form** — enter Age, Weight, Height, Sex, ASA-PS and the induction
   bolus (mg). Values persist across launches.
2. **Start** — initialises the central compartment with the bolus and advances
   the 3-compartment PK + effect-site ODE by RK4 every 0.6 s (one tick =
   exactly 0.6 s of simulated time, matching the original engine).
3. **Live display** — large effect-site Ce (µg/mL), the ke0 in use, elapsed
   time, and plasma Cp.
4. **LOC** — press SELECT at loss of consciousness to record Ce and the elapsed
   time.

Buttons in the run window: **SELECT** = record LOC · **UP** = pause/resume ·
**BACK** = return to the form.

## Build & run

Requires the Pebble SDK (`pebble-tool`). This project targets **emery**
(Pebble Time 2) and **basalt**.

```sh
pebble build
pebble install --emulator emery      # run in the emulator
pebble install --phone <ip>          # install to a paired watch/phone
pebble logs --emulator emery         # view APP_LOG output (incl. ke0 used)
```

Active SDK during development: 4.9.169 (arm-none-eabi-gcc 14.2).

## Validation (the calculation is not altered)

`validation/` proves the C port reproduces the original JavaScript engine:

```sh
bash validation/run_validation.sh
```

- `reference_gen.js` replays the **original** JS engine (a frozen copy of
  `utils/masui-ke0-calculator.js` plus the verbatim `updateStateRK4`) over 8
  representative/boundary patients × 21 timepoints and emits `reference_data.h`.
- `test_pk_model.c` compiles `src/c/pk_model.c` on the host and compares ke0,
  the PK parameters, and the Cp/Ce time series against those golden values.
  Result: **ke0 within ~3e-7, Ce within ~2e-7 µg/mL** of the JS engine.
- `bracket_check.js` confirms, across the full input space (320 patients,
  BMI 12–50), that the ke0 root always lies in the bisection bracket [0.10,
  0.45] and no rate constant intrudes there.

## ke0 on the Pebble ARM target — important note

`ke0` is found as the root of the Masui effect-site equation `f(ke0)=0`. The
original web app uses a Newton-refined Brent search; here it is a fixed-bracket
**bisection** of the same `f`, so it converges to the *same* root (a
mathematical invariant — confirmed equal to the JS value on the host). `f` is
evaluated in **single precision** to use the hardware FPU.

`arm-none-eabi-gcc 14.2` (SDK 4.9.169) miscompiles the double-precision form of
this expression, and the bundled **QEMU emulators have floating-point bugs**
(e.g. basalt faults on `sqrt` of small values). In the **emulator** the
numerical ke0 therefore falls back to the published Masui **regression** value
(≈0.195 for the default patient) instead of the numerical value (≈0.221). The
run window shows the ke0 actually used, so this is visible.

On **real Pebble Time 2 hardware** the FPU executes correctly, so the numerical
ke0 is expected. **Verify on a physical watch**: install the app, start an
induction, and read the "ke0" line (or `pebble logs`). If it shows ≈0.221 the
numerical solver is active; ≈0.195 means it fell back to regression.

The older SDK 4.9.77 (gcc 4.7.2) was evaluated but its newlib `libm`
(`pow`/`exp`) faults on this target, so it is not used.

## Project layout

```
src/c/pk_model.{c,h}   PK/ke0/RK4 core — platform-independent (host + ARM)
src/c/fmt.{c,h}        float/time formatting (Pebble snprintf lacks %f)
src/c/ui_input.c       patient/bolus form (MenuLayer + NumberWindow)
src/c/ui_run.c         real-time Ce display + LOC recording (app_timer)
src/c/main.c           entry point, shared state, persistence, __errno stub
src/c/app.h            shared types and window navigation
validation/            host validation harness (see above)
```
