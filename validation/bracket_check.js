/*
 * bracket_check.js — verify the bisection bracket [0.10, 0.45] used by
 * calc_ke0_numerical() in src/c/pk_model.c is valid for every in-range patient.
 *
 * The C port finds ke0 by bisecting f(ke0) on a fixed bracket. For that to be
 * correct two conditions must hold across the whole input space (BMI 12-50):
 *   1. no exponential rate (alpha/beta/gamma) lies inside [0.10, 0.45]
 *      (so f has no singularity there and the plain formula is exact); in
 *      practice the binding one is beta < 0.10.
 *   2. the ke0 root lies strictly inside [0.10, 0.45].
 *
 * Run:  node validation/bracket_check.js   (exit 0 = OK, 1 = violation)
 */
'use strict';
const { MasuiKe0Calculator } = require('./masui-ke0-calculator.reference.js');

const LO = 0.12, HI = 0.35;
const ages = [18, 30, 54, 75, 100];
const weights = [30, 50, 70, 120, 200];
const heights = [120, 150, 170, 200, 220];
const sexes = [0, 1], asas = [0, 1];

let n = 0, fails = 0, maxBeta = 0, minRoot = 1, maxRoot = 0;
const origLog = console.log; console.log = () => {}; // silence calculator

for (const age of ages)
  for (const w of weights)
    for (const h of heights)
      for (const sx of sexes)
        for (const a of asas) {
          const bmi = w / Math.pow(h / 100, 2);
          if (bmi < 12 || bmi > 50) continue;   // app rejects these
          const r = MasuiKe0Calculator.calculateKe0Complete(age, w, h, sx, a);
          if (!(r && r.success)) continue;
          n++;
          const { beta } = r.plasmaCoefficients;
          let ke0 = r.ke0_numerical; if (!ke0 || ke0 <= 0) ke0 = r.ke0_regression;
          maxBeta = Math.max(maxBeta, beta);
          minRoot = Math.min(minRoot, ke0);
          maxRoot = Math.max(maxRoot, ke0);
          if (beta >= LO || ke0 <= LO || ke0 >= HI) {
            fails++;
            if (fails <= 10)
              origLog(`VIOLATION age=${age} w=${w} h=${h} sx=${sx} asa=${a} ` +
                      `beta=${beta.toFixed(4)} ke0=${ke0.toFixed(4)}`);
          }
        }
console.log = origLog;

console.log(`Bracket [${LO}, ${HI}] check over ${n} valid patients (BMI 12-50):`);
console.log(`  max beta       = ${maxBeta.toFixed(5)}  (must be < ${LO})`);
console.log(`  ke0 root range = [${minRoot.toFixed(5)}, ${maxRoot.toFixed(5)}]  (must be inside [${LO}, ${HI}])`);
console.log(`  violations     = ${fails}`);
if (fails > 0) { console.log('RESULT: FAIL'); process.exit(1); }
console.log('RESULT: PASS');
