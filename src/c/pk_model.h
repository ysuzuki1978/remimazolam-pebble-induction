/*
 * pk_model.h — Remimazolam induction PK/PD core (Masui 2022 model)
 *
 * Platform-independent C port of the original JavaScript engine:
 *   utils/masui-ke0-calculator.js   (Masui PK params + ke0)
 *   js/induction-engine.js          (RK4 effect-site integration)
 *
 * Depends only on <math.h> and <stdbool.h> so the SAME source compiles both
 * for the Pebble target (arm-none-eabi-gcc) and the host validation build
 * (clang). This is what guarantees the watch reproduces the original numbers.
 *
 * UNITS: age [years], weight [kg], height [cm], concentrations [µg/mL],
 *        amounts a1/a2/a3 [mg], time [minutes], rate constants [1/min],
 *        continuous_rate [mg/min], ke0 [1/min].
 */
#ifndef PK_MODEL_H
#define PK_MODEL_H

#include <stdbool.h>

/* Sex / ASA-PS encoding (identical to the JS SexType / AsapsType enums). */
#define PK_SEX_MALE    0
#define PK_SEX_FEMALE  1
#define PK_ASA_1_2     0
#define PK_ASA_3_4     1

/* Full patient-specific parameter set. */
typedef struct {
    double V1, V2, V3;      /* distribution volumes [L] */
    double CL, Q2, Q3;      /* clearances [L/min] */
    double k10, k12, k13, k21, k31; /* micro rate constants [1/min] */
    double ke0;             /* effect-site equilibration rate [1/min] */
} PKParams;

/* Four-compartment state: central/peripheral amounts + effect-site conc. */
typedef struct {
    double a1;  /* central compartment amount [mg] */
    double a2;  /* shallow peripheral amount [mg] */
    double a3;  /* deep peripheral amount [mg] */
    double ce;  /* effect-site concentration [µg/mL] */
} SimState;

/*
 * Compute the full PK parameter set + ke0 for a patient.
 * sex   : PK_SEX_MALE | PK_SEX_FEMALE
 * asaps : PK_ASA_1_2  | PK_ASA_3_4
 * Returns true on success (out populated), false if inputs are out of range.
 *
 * ke0 selection mirrors induction-engine.calculatePKParameters():
 *   prefer numerical solution, else regression, else default 0.15.
 */
bool pk_calculate(double age, double weight, double height,
                  int sex, int asaps, PKParams *out);

/*
 * Advance the state by one RK4 step of dt minutes.
 * continuous_rate is the infusion rate in mg/min (pass 0.0 for bolus-only).
 * Mirrors induction-engine.updateStateRK4() exactly, including the
 * non-negativity clamp applied after the update.
 */
void pk_rk4_step(SimState *s, const PKParams *p,
                 double continuous_rate, double dt);

/* Plasma (central) concentration = a1 / V1  [µg/mL]. */
double pk_plasma_conc(const SimState *s, const PKParams *p);

/* Input-range validation (matches ValidationLimits.Patient). */
bool pk_inputs_valid(double age, double weight, double height,
                     int sex, int asaps);

#endif /* PK_MODEL_H */
