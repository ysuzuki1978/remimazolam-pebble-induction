/*
 * test_pk_model.c — host validation of the C port against JS golden values.
 *
 * Compiles src/c/pk_model.c with clang on the host and compares its output
 * to validation/reference_data.h (generated from the original JS engine).
 *
 * PASS criteria:
 *   - PK params (V1..k31)  : relative error < 1e-9   (pure arithmetic)
 *   - ke0                  : relative error < 1e-4   (uses cbrt/expm1)
 *   - Cp, Ce time series   : absolute error < 1e-3 µg/mL (display resolution)
 *
 * Build/run via validation/run_validation.sh
 */
#include "pk_model.h"
#include "reference_data.h"
#include <stdio.h>
#include <math.h>

#define TOL_PK_REL   1e-9
#define TOL_KE0_REL  1e-4
#define TOL_CONC_ABS 1e-3

static int g_failures = 0;

static int check_rel(const char *label, const char *field,
                     double got, double exp, double tol) {
    double denom = fabs(exp) > 1e-300 ? fabs(exp) : 1.0;
    double rel = fabs(got - exp) / denom;
    if (rel > tol) {
        printf("  FAIL [%s] %s: got %.17g exp %.17g (rel %.3e > %.1e)\n",
               label, field, got, exp, rel, tol);
        g_failures++;
        return 0;
    }
    return 1;
}

static int check_abs(const char *label, const char *field, int idx,
                     double got, double exp, double tol) {
    double err = fabs(got - exp);
    if (err > tol) {
        printf("  FAIL [%s] %s[%d]: got %.9f exp %.9f (abs %.3e > %.1e)\n",
               label, field, idx, got, exp, err, tol);
        g_failures++;
        return 0;
    }
    return 1;
}

int main(void) {
    int max_rel_pk_violations = 0;
    double worst_ke0_rel = 0.0, worst_conc_abs = 0.0;

    printf("=== C port validation vs JS golden values ===\n");
    printf("cases=%d  timepoints=%d  dt=%.4f min\n\n", REF_NCASES, REF_NPOINTS, REF_DT);

    for (int ci = 0; ci < REF_NCASES; ci++) {
        const RefCase *rc = &REF_CASES[ci];
        PKParams p;
        bool ok = pk_calculate(rc->age, rc->weight, rc->height, rc->sex, rc->asaps, &p);
        if (!ok) {
            printf("  FAIL [%s] pk_calculate returned false\n", rc->name);
            g_failures++;
            continue;
        }

        /* PK params (pure arithmetic) */
        check_rel(rc->name, "V1", p.V1, rc->V1, TOL_PK_REL);
        check_rel(rc->name, "V2", p.V2, rc->V2, TOL_PK_REL);
        check_rel(rc->name, "V3", p.V3, rc->V3, TOL_PK_REL);
        check_rel(rc->name, "CL", p.CL, rc->CL, TOL_PK_REL);
        check_rel(rc->name, "Q2", p.Q2, rc->Q2, TOL_PK_REL);
        check_rel(rc->name, "Q3", p.Q3, rc->Q3, TOL_PK_REL);
        check_rel(rc->name, "k10", p.k10, rc->k10, TOL_PK_REL);
        check_rel(rc->name, "k12", p.k12, rc->k12, TOL_PK_REL);
        check_rel(rc->name, "k13", p.k13, rc->k13, TOL_PK_REL);
        check_rel(rc->name, "k21", p.k21, rc->k21, TOL_PK_REL);
        check_rel(rc->name, "k31", p.k31, rc->k31, TOL_PK_REL);

        /* ke0 (numerical, uses portable cbrt/expm1) */
        check_rel(rc->name, "ke0", p.ke0, rc->ke0, TOL_KE0_REL);
        double ke0_rel = fabs(p.ke0 - rc->ke0) / fabs(rc->ke0);
        if (ke0_rel > worst_ke0_rel) worst_ke0_rel = ke0_rel;

        /* Time series: replicate reference sampling exactly */
        SimState s = { rc->bolus, 0.0, 0.0, 0.0 };
        int steps_done = 0;
        for (int i = 0; i < REF_NPOINTS; i++) {
            long target = lround(REF_T[i] / REF_DT);
            while (steps_done < target) {
                pk_rk4_step(&s, &p, 0.0, REF_DT);
                steps_done++;
            }
            double cp = pk_plasma_conc(&s, &p);
            check_abs(rc->name, "Cp", i, cp, rc->cp[i], TOL_CONC_ABS);
            check_abs(rc->name, "Ce", i, s.ce, rc->ce[i], TOL_CONC_ABS);
            double cp_err = fabs(cp - rc->cp[i]);
            double ce_err = fabs(s.ce - rc->ce[i]);
            if (cp_err > worst_conc_abs) worst_conc_abs = cp_err;
            if (ce_err > worst_conc_abs) worst_conc_abs = ce_err;
        }
        printf("  [%-24s] ke0 C=%.6f JS=%.6f  Ce@10min C=%.4f JS=%.4f\n",
               rc->name, p.ke0, rc->ke0, s.ce, rc->ce[REF_NPOINTS - 1]);
    }
    (void)max_rel_pk_violations;

    printf("\nworst ke0 rel err  = %.3e (tol %.1e)\n", worst_ke0_rel, TOL_KE0_REL);
    printf("worst conc abs err = %.3e µg/mL (tol %.1e)\n", worst_conc_abs, TOL_CONC_ABS);

    if (g_failures == 0) {
        printf("\nRESULT: PASS — C port matches JS engine within tolerance.\n");
        return 0;
    }
    printf("\nRESULT: FAIL — %d violation(s).\n", g_failures);
    return 1;
}
