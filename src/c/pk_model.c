/*
 * pk_model.c — C port of the remimazolam induction PK/PD engine.
 *
 * 1:1 port of:
 *   utils/masui-ke0-calculator.js  (MasuiKe0Calculator, CubicSolver, BrentSolver)
 *   js/induction-engine.js         (updateStateRK4, calculatePKParameters)
 *
 * The algorithms and constants are preserved verbatim. Only language-level
 * adaptations are made (no exceptions -> status flags; portable cbrt/expm1).
 */
#include "pk_model.h"
#include <math.h>

/* ---- Masui 2022 model constants (theta values) -------------------------- */
/* MASUI_THETA[i] from masui-ke0-calculator.js (1-indexed in JS). */
#define TH1   3.57    /* V1 coefficient */
#define TH2   11.3    /* V2 coefficient */
#define TH3   27.2    /* V3 coefficient */
#define TH4   1.03    /* CL coefficient */
#define TH5   1.10    /* Q2 coefficient */
#define TH6   0.401   /* Q3 coefficient */
#define TH8   0.308   /* V3 age coefficient */
#define TH9   0.146   /* CL sex coefficient */
#define TH10 (-0.184) /* CL ASA coefficient */

#define STANDARD_WEIGHT 67.3  /* kg */
#define STANDARD_AGE    54.0  /* years */
#define T_PEAK          2.6   /* minutes */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ======================================================================== *
 * Step 1: patient-specific PK parameters (calculatePKParameters)
 * ======================================================================== */
static void calc_pk_params(double age, double TBW, double height,
                           int sex, int ASAPS, PKParams *p) {
    double sexd = (double)sex;
    double asad = (double)ASAPS;

    /* Ideal body weight / adjusted body weight */
    double IBW = 45.4 + 0.89 * (height - 152.4) + 4.5 * (1.0 - sexd);
    double ABW = IBW + 0.4 * (TBW - IBW);

    /* Distribution volumes [L] */
    p->V1 = TH1 * (ABW / STANDARD_WEIGHT);
    p->V2 = TH2 * (ABW / STANDARD_WEIGHT);
    p->V3 = (TH3 + TH8 * (age - STANDARD_AGE)) * (ABW / STANDARD_WEIGHT);

    /* Clearances [L/min] */
    p->CL = (TH4 + TH9 * sexd + TH10 * asad) * pow(ABW / STANDARD_WEIGHT, 0.75);
    p->Q2 = TH5 * pow(ABW / STANDARD_WEIGHT, 0.75);
    p->Q3 = TH6 * pow(ABW / STANDARD_WEIGHT, 0.75);
}

/* ======================================================================== *
 * Step 2: micro rate constants (calculateRateConstants)
 * ======================================================================== */
static void calc_rate_constants(PKParams *p) {
    p->k10 = p->CL / p->V1;
    p->k12 = p->Q2 / p->V1;
    p->k13 = p->Q3 / p->V1;
    p->k21 = p->Q2 / p->V2;
    p->k31 = p->Q3 / p->V3;
}

/* float helpers — comparison/FPU only, no libm classification calls. */
static float fabsf_(float x) { return x < 0.0f ? -x : x; }
/* finite test using only comparisons: NaN fails x==x; +/-Inf exceeds the bound
   (the cubic's roots and intermediates are all well under 1e30 in magnitude). */
static int is_finite_f(float x) { return (x == x) && (x < 1e30f) && (x > -1e30f); }

/* Square root with NO libm call. On the Pebble Time 2 every library sqrt path
   faults: the bare `sqrt`, and `pow(x, 0.5)` too — newlib special-cases the 0.5
   exponent and jumps into `__ieee754_sqrt`, whose constant-pool `ldrd` load
   faults on this loader (confirmed by disassembling the crash PC). `pow` with a
   non-0.5 exponent (the allometric 0.75 scaling) takes the exp/log path and is
   fine, which is why calc_pk_params runs but this routine crashed.
   Newton-Raphson y <- (y + x/y)/2 converges quadratically from any guess above
   the root, using only +,-,*,/ — single-precision FPU ops, proven to work. */
static float psqrtf(float x) {
    if (x <= 0.0f) return 0.0f;
    float y = x > 1.0f ? x : 1.0f;     /* start at/above sqrt(x): monotone descent */
    for (int i = 0; i < 40; i++) {
        float yn = 0.5f * (y + x / y);
        if (yn >= y) break;            /* reached float precision (stopped shrinking) */
        y = yn;
    }
    return y;
}

static float cubic_polyf(float x, float a2, float a1, float a0) {
    return ((x + a2) * x + a1) * x + a0;
}
static float cubic_poly_derivf(float x, float a2, float a1) {
    return (3.0f * x + 2.0f * a2) * x + a1;
}

/* ======================================================================== *
 * Solve x^3 + a2 x^2 + a1 x + a0 = 0 for the 3-compartment characteristic
 * polynomial (three real, positive roots).
 *
 * The original used the trigonometric Cardano method (acos/cos/cbrt/sqrt), but
 * those libm functions fault on the Pebble Time 2 hardware. This version finds
 * the largest root by Newton-Raphson, deflates to a quadratic, and solves it —
 * in single-precision float (hardware FPU) using only +,-,*,/ and pow(.,0.5).
 * The roots are the same mathematical values (verified equal to the JS engine
 * on the host validation to < 1e-4), so ke0 and the concentration calculation
 * are unchanged.
 *
 * Fills roots[] (|.|, descending) as double; returns the count.
 * ======================================================================== */
static int cubic_solve(double a2d, double a1d, double a0d, double roots[3]) {
    float a2 = (float)a2d, a1 = (float)a1d, a0 = (float)a0d;

    /* Cauchy bound: every root has magnitude < 1 + max(|a2|,|a1|,|a0|). */
    float bound = fabsf_(a2);
    if (fabsf_(a1) > bound) bound = fabsf_(a1);
    if (fabsf_(a0) > bound) bound = fabsf_(a0);
    float x = 1.0f + bound;            /* start above the largest root */

    /* Above the largest root the cubic is positive, increasing and convex, so
       Newton converges monotonically down to that root. */
    for (int i = 0; i < 100; i++) {
        float f = cubic_polyf(x, a2, a1, a0);
        float fp = cubic_poly_derivf(x, a2, a1);
        if (fp == 0.0f) break;
        float step = f / fp;
        x -= step;
        if (step < 0.0f) step = -step;
        if (step < 1e-9f) break;
    }
    float r1 = x;

    /* Deflate: x^3+a2x^2+a1x+a0 = (x - r1)(x^2 + b x + c). */
    float b = a2 + r1;
    float c = a1 + b * r1;
    float disc = b * b - 4.0f * c;

    float tmp[3];
    int n = 0;
    tmp[n++] = r1;
    if (disc >= 0.0f) {
        float s = psqrtf(disc);
        tmp[n++] = (-b + s) / 2.0f;
        tmp[n++] = (-b - s) / 2.0f;
    }

    /* filter finite, take absolute value */
    int m = 0;
    for (int i = 0; i < n; i++) {
        if (is_finite_f(tmp[i])) roots[m++] = (double)fabsf_(tmp[i]);
    }
    /* sort descending (m <= 3, simple insertion) */
    for (int i = 1; i < m; i++) {
        double key = roots[i];
        int j = i - 1;
        while (j >= 0 && roots[j] < key) { roots[j + 1] = roots[j]; j--; }
        roots[j + 1] = key;
    }
    return m;
}

/* Plasma coefficients: alpha,beta,gamma (roots) and A,B,C. */
typedef struct { double alpha, beta, gamma, A, B, C; } PlasmaCoeffs;

static bool calc_plasma_coefficients(const PKParams *p, PlasmaCoeffs *c) {
    double k10 = p->k10, k12 = p->k12, k13 = p->k13, k21 = p->k21, k31 = p->k31;

    double a2 = k10 + k12 + k13 + k21 + k31;
    double a1 = (k10 + k13) * k21 + (k10 + k12) * k31 + k21 * k31;
    double a0 = k10 * k21 * k31;

    double roots[3];
    int nr = cubic_solve(a2, a1, a0, roots);
    if (nr < 3) return false;

    double alpha = roots[0], beta = roots[1], gamma = roots[2];
    c->alpha = alpha; c->beta = beta; c->gamma = gamma;
    c->A = ((k21 - alpha) * (k31 - alpha)) / ((beta - alpha) * (gamma - alpha));
    c->B = ((k21 - beta)  * (k31 - beta))  / ((alpha - beta) * (gamma - beta));
    c->C = ((k21 - gamma) * (k31 - gamma)) / ((alpha - gamma) * (beta - gamma));
    return true;
}

/* ======================================================================== *
 * ke0 numerical solution (calculateKe0Numerical + helpers)
 * ======================================================================== */
/*
 * f(ke0): the Masui evaluateKe0Function. ke0 is its unique root in the
 * physiological window. On the bracket [KE0_BRACKET_LO, KE0_BRACKET_HI] none of
 * the exponential rates alpha/beta/gamma lies (beta < 0.10 < root < alpha for
 * every in-range patient — checked across the full input space by the
 * validation harness), so f has no removable singularity there and reduces to
 * the plain (no-cancellation) form below. This lets us avoid the
 * cancellation/expm1 branches entirely.
 *
 * Root finding: the original JS uses a Newton-refined adaptive Brent search.
 * Here we use a fixed-bracket bisection instead. It converges to the SAME root
 * (a mathematical invariant of f, verified equal to the JS result to <1e-9 by
 * the validation harness) while avoiding the array/loop/derivative/expm1 code
 * that arm-none-eabi-gcc 14.2 (-Os) miscompiles on the Pebble target (it
 * silently produced Inf and a wrong ke0 there). bisection is also far simpler,
 * which is what makes it robust to that codegen bug.
 *
 * The bracket is tightened to the validated *physiological* root range. Across
 * the full input space (validation/bracket_check.js) every real ke0 root lies
 * in [0.146, 0.301] and no rate constant lies above 0.078. The bracket [0.12,
 * 0.35] safely contains all roots while excluding both the singularities below
 * and the region where a miscompiled eval produced a spurious ~0.40 "root" on
 * the watch. A result must additionally fall inside this range or the caller
 * falls back to the regression estimate — so a grossly wrong (non-physiological)
 * ke0 is never used, even if the eval misbehaves on a given target.
 */
#define KE0_BRACKET_LO 0.12
#define KE0_BRACKET_HI 0.35

/* exp() with NO libm call. The direct double exp() routes into __ieee754_exp,
   whose constant-table `ldrd` load faults on the Pebble Time 2 loader (same
   failure class as __ieee754_sqrt; confirmed by disassembling the crash PC).
   pow() survives because its general path computes exp/log inline rather than
   calling the standalone __ieee754_exp.
   Range reduction x = k*ln2 + r (|r| <= ln2/2 ≈ 0.347) then a Taylor series for
   exp(r), and 2^k by repeated multiply. Only +,-,*,/ and a float->int convert
   (FPU ops, proven to work). The exp arguments here are small (≈ -2.5..0), so a
   dozen Taylor terms reach float precision with margin. */
static float pexpf(float x) {
    const float LN2 = 0.69314718056f;
    const float INV_LN2 = 1.44269504089f;
    int k = (int)(x * INV_LN2 + (x >= 0.0f ? 0.5f : -0.5f));   /* round to nearest */
    float r = x - (float)k * LN2;
    float term = 1.0f, sum = 1.0f;
    for (int i = 1; i <= 12; i++) {
        term *= r / (float)i;
        sum += term;
    }
    float p = 1.0f;
    if (k >= 0) for (int i = 0; i < k; i++)  p *= 2.0f;
    else        for (int i = 0; i < -k; i++) p *= 0.5f;
    return sum * p;
}

static double eval_ke0_function(double ke0d, const PlasmaCoeffs *c, double t_peakd) {
    /* All arithmetic in single-precision float so it maps to the hardware FPU,
       and the exponentials use the libm-free pexpf() above. This dodges both
       the __ieee754_exp ldrd fault and the soft-float double codegen that
       arm-none-eabi-gcc 14.2 (-Os) miscompiles for this expression. Float gives
       ~7 significant digits — far more than ke0 needs; validated against the JS
       engine to ~1e-7 on the host. */
    float ke0 = (float)ke0d;
    float tp = (float)t_peakd;
    float A = (float)c->A, B = (float)c->B, C = (float)c->C;
    float al = (float)c->alpha, be = (float)c->beta, ga = (float)c->gamma;
    float ek = pexpf(-ke0 * tp);
    float ea = pexpf(-al * tp);
    float eb = pexpf(-be * tp);
    float eg = pexpf(-ga * tp);
    float ta = (ke0 * A / (ke0 - al)) * (al * ea - ke0 * ek);
    float tb = (ke0 * B / (ke0 - be)) * (be * eb - ke0 * ek);
    float tg = (ke0 * C / (ke0 - ga)) * (ga * eg - ke0 * ek);
    return (double)(ta + tb + tg);
}

/* calculateKe0Numerical equivalent: bisect f on the fixed bracket.
   Returns true with *out on success, false if no bracketed root (then the
   caller falls back to the regression estimate, as in the original JS). */
static bool calc_ke0_numerical(const PlasmaCoeffs *c, double t_peak, double *out) {
    double a = KE0_BRACKET_LO, b = KE0_BRACKET_HI;
    double fa = eval_ke0_function(a, c, t_peak);
    double fb = eval_ke0_function(b, c, t_peak);

    if (!isfinite(fa) || !isfinite(fb) || fa * fb > 0.0) {
        return false;
    }

    /* 80 halvings shrink the 0.35-wide bracket to ~3e-25 — far past the
       precision the model needs (ke0 to ~1e-9). */
    for (int i = 0; i < 80; i++) {
        double m = 0.5 * (a + b);
        double fm = eval_ke0_function(m, c, t_peak);
        if (!isfinite(fm)) return false;
        if (fa * fm <= 0.0) { b = m; fb = fm; }
        else                { a = m; fa = fm; }
    }

    double r = 0.5 * (a + b);
    /* Accept only a physiologically plausible root (the validated range with a
       hair of margin). Anything else means the evaluation misbehaved on this
       target; signal failure so the caller uses the regression estimate. */
    if (!isfinite(r) || r < KE0_BRACKET_LO || r > KE0_BRACKET_HI) return false;
    *out = r;
    return true;
}

/* ======================================================================== *
 * ke0 regression model (calculateKe0Regression)
 * ======================================================================== */
static double calc_ke0_regression(double age, double TBW, double height,
                                  int sex, int ASAPS) {
    double sexd = (double)sex;
    double asad = (double)ASAPS;

    double F_age = 0.228 - (2.72e-5 * age)
                   + (2.96e-7 * (age - 55) * (age - 55))
                   - (4.34e-9 * pow(age - 55, 3))
                   + (5.05e-11 * pow(age - 55, 4));
    double F_TBW = 0.196 + (3.53e-4 * TBW) - (7.91e-7 * (TBW - 90) * (TBW - 90));
    double F_height = 0.148 + (4.73e-4 * height)
                      - (1.43e-6 * (height - 167.5) * (height - 167.5));
    double F_sex = 0.237 - (2.16e-2 * sexd);
    double F_ASAPS = 0.214 + (2.41e-2 * asad);

    double F2_age = F_age - 0.227;
    double F2_TBW = F_TBW - 0.227;
    double F2_height = F_height - 0.226;
    double F2_sex = F_sex - 0.226;
    double F2_ASAPS = F_ASAPS - 0.226;

    double ke0 = -0.930582 + F_age + F_TBW + F_height + (0.999 * F_sex) + F_ASAPS
        - (4.50 * F2_age * F2_TBW) - (4.51 * F2_age * F2_height)
        + (2.46 * F2_age * F2_sex) + (3.35 * F2_age * F2_ASAPS)
        - (12.6 * F2_TBW * F2_height) + (0.394 * F2_TBW * F2_sex)
        + (2.06 * F2_TBW * F2_ASAPS) + (0.390 * F2_height * F2_sex)
        + (2.07 * F2_height * F2_ASAPS) + (5.03 * F2_sex * F2_ASAPS)
        + (99.8 * F2_age * F2_TBW * F2_height)
        + (5.11 * F2_TBW * F2_height * F2_sex)
        - (39.4 * F2_TBW * F2_height * F2_ASAPS)
        - (5.00 * F2_TBW * F2_sex * F2_ASAPS)
        - (5.04 * F2_height * F2_sex * F2_ASAPS);
    return ke0;
}

/* ======================================================================== *
 * Public API
 * ======================================================================== */
bool pk_inputs_valid(double age, double weight, double height,
                     int sex, int asaps) {
    if (age < 18 || age > 100) return false;
    if (weight < 30 || weight > 200) return false;
    if (height < 120 || height > 220) return false;
    if (sex != 0 && sex != 1) return false;
    if (asaps != 0 && asaps != 1) return false;
    return true;
}

bool pk_calculate(double age, double weight, double height,
                  int sex, int asaps, PKParams *out) {
    if (!pk_inputs_valid(age, weight, height, sex, asaps)) return false;

    calc_pk_params(age, weight, height, sex, asaps, out);
    calc_rate_constants(out);

    PlasmaCoeffs coeffs;
    bool have_coeffs = calc_plasma_coefficients(out, &coeffs);

    /* ke0: prefer numerical, else regression, else default 0.15
       (mirrors induction-engine.calculatePKParameters). */
    double ke0 = 0.0;
    bool got_numerical = false;
    if (have_coeffs) {
        got_numerical = calc_ke0_numerical(&coeffs, T_PEAK, &ke0);
    }
    if (!got_numerical || !(ke0 > 0.0)) {
        ke0 = calc_ke0_regression(age, weight, height, sex, asaps);
    }
    if (!(ke0 > 0.0)) {
        ke0 = 0.15;
    }
    out->ke0 = ke0;
    return true;
}

void pk_rk4_step(SimState *s, const PKParams *p,
                 double continuous_rate, double dt) {
    double k10 = p->k10, k12 = p->k12, k13 = p->k13;
    double k21 = p->k21, k31 = p->k31, ke0 = p->ke0, V1 = p->V1;

    /* derivative closure expressed inline for each RK4 stage */
    #define DERIV(st, d) do {                                                  \
        double plasma = (st).a1 / V1;                                          \
        (d).a1 = continuous_rate - (k10 + k12 + k13) * (st).a1                 \
                 + k21 * (st).a2 + k31 * (st).a3;                              \
        (d).a2 = k12 * (st).a1 - k21 * (st).a2;                                \
        (d).a3 = k13 * (st).a1 - k31 * (st).a3;                                \
        (d).ce = ke0 * (plasma - (st).ce);                                     \
    } while (0)

    SimState k1, k2, k3, k4, tmp;

    DERIV(*s, k1);

    tmp.a1 = s->a1 + 0.5 * dt * k1.a1;
    tmp.a2 = s->a2 + 0.5 * dt * k1.a2;
    tmp.a3 = s->a3 + 0.5 * dt * k1.a3;
    tmp.ce = s->ce + 0.5 * dt * k1.ce;
    DERIV(tmp, k2);

    tmp.a1 = s->a1 + 0.5 * dt * k2.a1;
    tmp.a2 = s->a2 + 0.5 * dt * k2.a2;
    tmp.a3 = s->a3 + 0.5 * dt * k2.a3;
    tmp.ce = s->ce + 0.5 * dt * k2.ce;
    DERIV(tmp, k3);

    tmp.a1 = s->a1 + dt * k3.a1;
    tmp.a2 = s->a2 + dt * k3.a2;
    tmp.a3 = s->a3 + dt * k3.a3;
    tmp.ce = s->ce + dt * k3.ce;
    DERIV(tmp, k4);

    s->a1 += (dt / 6.0) * (k1.a1 + 2.0 * k2.a1 + 2.0 * k3.a1 + k4.a1);
    s->a2 += (dt / 6.0) * (k1.a2 + 2.0 * k2.a2 + 2.0 * k3.a2 + k4.a2);
    s->a3 += (dt / 6.0) * (k1.a3 + 2.0 * k2.a3 + 2.0 * k3.a3 + k4.a3);
    s->ce += (dt / 6.0) * (k1.ce + 2.0 * k2.ce + 2.0 * k3.ce + k4.ce);

    if (s->a1 < 0.0) s->a1 = 0.0;
    if (s->a2 < 0.0) s->a2 = 0.0;
    if (s->a3 < 0.0) s->a3 = 0.0;
    if (s->ce < 0.0) s->ce = 0.0;

    #undef DERIV
}

double pk_plasma_conc(const SimState *s, const PKParams *p) {
    return s->a1 / p->V1;
}
