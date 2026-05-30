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

/* ---- Portable cube root / expm1 ----------------------------------------- *
 * Implemented locally so the host (clang) and Pebble (arm-none-eabi-gcc)
 * builds follow an identical code path regardless of libc coverage.
 * Resulting ke0 differs from JS Math.cbrt/Math.expm1 by < 1e-5, far below
 * the 0.001 µg/mL display resolution (verified by the validation harness). */
static double pk_cbrt(double x) {
    if (x == 0.0) return 0.0;
    return (x < 0.0) ? -pow(-x, 1.0 / 3.0) : pow(x, 1.0 / 3.0);
}

static double pk_expm1(double x) {
    /* For small |x|, exp(x)-1 loses precision; use a short Taylor series. */
    double ax = fabs(x);
    if (ax < 1e-5) {
        return x + 0.5 * x * x + (x * x * x) / 6.0;
    }
    return exp(x) - 1.0;
}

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

/* ======================================================================== *
 * CubicSolver.solve  ->  x^3 + a2 x^2 + a1 x + a0 = 0 (Cardano)
 * Fills roots[] with up to 3 real roots, |.|, sorted descending.
 * Returns the number of roots produced.
 * ======================================================================== */
static int cubic_solve(double a2, double a1, double a0, double roots[3]) {
    double p = a1 - (a2 * a2) / 3.0;
    double q = (2.0 * a2 * a2 * a2 - 9.0 * a2 * a1 + 27.0 * a0) / 27.0;

    double half_q = q / 2.0;
    double third_p = p / 3.0;
    double discriminant = half_q * half_q + third_p * third_p * third_p;

    double tmp[3];
    int n = 0;

    if (discriminant > 1e-10) {
        /* One real root */
        double sqrt_disc = sqrt(discriminant);
        double u = pk_cbrt(-half_q + sqrt_disc);
        double v = pk_cbrt(-half_q - sqrt_disc);
        double t = u + v;
        tmp[n++] = t - a2 / 3.0;
    } else if (fabs(discriminant) < 1e-10) {
        /* Repeated roots */
        if (fabs(p) < 1e-10) {
            double x = -a2 / 3.0;
            tmp[n++] = x; tmp[n++] = x; tmp[n++] = x;
        } else {
            double t1 = 3.0 * q / p;
            double t2 = -3.0 * q / (2.0 * p);
            double x1 = t1 - a2 / 3.0;
            double x2 = t2 - a2 / 3.0;
            tmp[n++] = x1; tmp[n++] = x2; tmp[n++] = x2;
        }
    } else {
        /* Three distinct real roots */
        double rho = sqrt(-(third_p * third_p * third_p));
        double theta = acos(-q / (2.0 * rho));
        for (int k = 0; k < 3; k++) {
            double t = 2.0 * pk_cbrt(rho) * cos((theta + 2.0 * M_PI * k) / 3.0);
            tmp[n++] = t - a2 / 3.0;
        }
    }

    /* filter finite, take absolute value */
    int m = 0;
    for (int i = 0; i < n; i++) {
        if (isfinite(tmp[i])) roots[m++] = fabs(tmp[i]);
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
static double eval_ke0_function(double ke0, const PlasmaCoeffs *c, double t_peak) {
    double lambdas[3] = { c->alpha, c->beta, c->gamma };
    double coeffs[3]  = { c->A, c->B, c->C };
    double result = 0.0;
    const double delta = 1e-8;

    for (int i = 0; i < 3; i++) {
        double lambda = lambdas[i];
        double coeff  = coeffs[i];

        if (fabs(ke0 - lambda) < delta) {
            double taylor = -ke0 * coeff * (1.0 - lambda * t_peak) * exp(-lambda * t_peak);
            result += taylor;
        } else {
            double exp_ke0 = exp(-ke0 * t_peak);
            double exp_lambda = exp(-lambda * t_peak);
            double h_ke0;
            if (fabs(lambda - ke0) < 0.01) {
                h_ke0 = (lambda - ke0) * exp_lambda
                        + ke0 * exp_ke0 * pk_expm1((ke0 - lambda) * t_peak);
            } else {
                h_ke0 = lambda * exp_lambda - ke0 * exp_ke0;
            }
            double g_ke0 = ke0 * coeff / (ke0 - lambda);
            result += g_ke0 * h_ke0;
        }
    }
    return result;
}

static double eval_ke0_function_deriv(double ke0, const PlasmaCoeffs *c, double t_peak) {
    double lambdas[3] = { c->alpha, c->beta, c->gamma };
    double coeffs[3]  = { c->A, c->B, c->C };
    double result = 0.0;
    const double delta = 1e-8;

    for (int i = 0; i < 3; i++) {
        double lambda = lambdas[i];
        double coeff  = coeffs[i];

        if (fabs(ke0 - lambda) < delta) {
            double exp_lambda = exp(-lambda * t_peak);
            double term = -coeff * (1.0 - lambda * t_peak) * exp_lambda
                          - ke0 * coeff * t_peak * exp_lambda;
            result += term;
        } else {
            double exp_ke0 = exp(-ke0 * t_peak);
            double exp_lambda = exp(-lambda * t_peak);
            double g_ke0 = ke0 * coeff / (ke0 - lambda);
            double g_prime = -coeff * lambda / ((ke0 - lambda) * (ke0 - lambda));
            double h_ke0 = lambda * exp_lambda - ke0 * exp_ke0;
            double h_prime = (ke0 * t_peak - 1.0) * exp_ke0;
            result += g_prime * h_ke0 + g_ke0 * h_prime;
        }
    }
    return result;
}

static double clamp_ke0_guess(double x) {
    if (x < 0.05) return 0.05;
    if (x > 0.5)  return 0.5;
    return x;
}

static double improved_initial_guess(const PlasmaCoeffs *c, double t_peak) {
    double weighted_avg = (c->A * c->alpha + c->B * c->beta + c->C * c->gamma)
                          / (c->A + c->B + c->C);
    double correction = log(t_peak) / t_peak;
    double est = weighted_avg * (1.0 + correction * 0.1);
    return clamp_ke0_guess(est);
}

static double refine_initial_guess(double guess, const PlasmaCoeffs *c, double t_peak) {
    double x = guess;
    for (int i = 0; i < 3; i++) {
        double fx = eval_ke0_function(x, c, t_peak);
        double fpx = eval_ke0_function_deriv(x, c, t_peak);
        if (fabs(fpx) < 1e-14) break;
        double d = fx / fpx;
        x = x - d;
        x = clamp_ke0_guess(x);
        if (fabs(d) < 1e-10) break;
    }
    return x;
}

static bool ke0_valid(double ke0) {
    return ke0 >= 0.05 && ke0 <= 0.5 && isfinite(ke0);
}

/* Brent root finder. Returns true and sets *out on success. */
static bool brent_find_root(const PlasmaCoeffs *c, double t_peak,
                            double a, double b, double tolerance,
                            int max_iter, double *out) {
    double fa = eval_ke0_function(a, c, t_peak);
    double fb = eval_ke0_function(b, c, t_peak);

    if (fa * fb > 0) return false; /* JS throws here */

    if (fabs(fa) < fabs(fb)) {
        double t;
        t = a; a = b; b = t;
        t = fa; fa = fb; fb = t;
    }

    double cc = a, fc = fa;
    bool mflag = true;
    double d = 0.0;

    for (int iter = 0; iter < max_iter; iter++) {
        double relative_error = fabs((b - a) / fmax(fabs(a), fabs(b)));
        double absolute_error = fabs(b - a);
        double function_error = fabs(fb);
        double tol_adaptive = tolerance * fmax(1.0, fabs(b)) + tolerance;

        if (relative_error < tolerance &&
            absolute_error < tol_adaptive &&
            function_error < tolerance * 0.1) {
            *out = b;
            return true;
        }

        double s;
        if (fa != fc && fb != fc) {
            s = a * fb * fc / ((fa - fb) * (fa - fc)) +
                b * fa * fc / ((fb - fa) * (fb - fc)) +
                cc * fa * fb / ((fc - fa) * (fc - fb));
        } else {
            s = b - fb * (b - a) / (fb - fa);
        }

        bool cond1 = s < (3.0 * a + b) / 4.0 || s > b;
        bool cond2 = mflag && fabs(s - b) >= fabs(b - cc) / 2.0;
        bool cond3 = !mflag && fabs(s - b) >= fabs(cc - d) / 2.0;
        bool cond4 = mflag && fabs(b - cc) < tol_adaptive;
        bool cond5 = !mflag && fabs(cc - d) < tol_adaptive;

        if (cond1 || cond2 || cond3 || cond4 || cond5) {
            s = (a + b) / 2.0;
            mflag = true;
        } else {
            mflag = false;
        }

        double fs = eval_ke0_function(s, c, t_peak);
        if (!isfinite(fs)) {
            s = (a + b) / 2.0;
            fs = eval_ke0_function(s, c, t_peak);
            mflag = true;
        }

        d = cc;
        cc = b;
        fc = fb;

        if (fa * fs < 0) {
            b = s; fb = fs;
        } else {
            a = s; fa = fs;
        }

        if (fabs(fa) < fabs(fb)) {
            double t;
            t = a; a = b; b = t;
            t = fa; fa = fb; fb = t;
        }
    }
    *out = b; /* did not fully converge but return best estimate */
    return true;
}

/* Bisection fallback. Returns true and sets *out on success. */
static bool bisection_method(const PlasmaCoeffs *c, double t_peak,
                             double a, double b, double tolerance,
                             int max_iter, double *out) {
    double fa = eval_ke0_function(a, c, t_peak);
    double fb = eval_ke0_function(b, c, t_peak);
    if (fa * fb > 0) return false;

    for (int iter = 0; iter < max_iter; iter++) {
        double mid = (a + b) / 2.0;
        double fmid = eval_ke0_function(mid, c, t_peak);
        if (fabs(fmid) < tolerance || fabs(b - a) < tolerance) {
            *out = mid;
            return true;
        }
        if (fa * fmid < 0) { b = mid; fb = fmid; }
        else               { a = mid; fa = fmid; }
    }
    *out = (a + b) / 2.0;
    return true;
}

/* fallbackKe0Calculation: bisection -> wide Brent -> regression(null). */
static bool fallback_ke0(const PlasmaCoeffs *c, double t_peak, double *out) {
    double v;
    if (bisection_method(c, t_peak, 0.15, 0.26, 1e-10, 100, &v) && ke0_valid(v)) {
        *out = v; return true;
    }
    if (brent_find_root(c, t_peak, 0.05, 0.5, 1e-10, 200, &v) && ke0_valid(v)) {
        *out = v; return true;
    }
    return false; /* signal regression fallback */
}

/* calculateKe0Numerical: returns true with *out on success. */
static bool calc_ke0_numerical(const PlasmaCoeffs *c, double t_peak, double *out) {
    double initial = improved_initial_guess(c, t_peak);
    double refined = refine_initial_guess(initial, c, t_peak);

    double search_width = 0.05;
    double sa = fmax(0.05, refined - search_width);
    double sb = fmin(0.5, refined + search_width);

    double v;
    if (brent_find_root(c, t_peak, sa, sb, 1e-15, 200, &v)) {
        if (ke0_valid(v)) { *out = v; return true; }
    }
    return fallback_ke0(c, t_peak, out);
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
