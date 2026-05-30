/*
 * fmt.h — float/time formatting helpers.
 *
 * Pebble's snprintf does NOT support %f, so concentrations are formatted via
 * integer math instead.
 */
#ifndef FMT_H
#define FMT_H

/* Format v (>= 0) to exactly 3 decimals, e.g. 0.30974 -> "0.310". */
void fmt_fixed3(char *buf, int size, double v);

/* Format v (>= 0) to exactly 1 decimal, e.g. 7.0 -> "7.0". */
void fmt_fixed1(char *buf, int size, double v);

/* Format total seconds as "M:SS" (or "MM:SS"). */
void fmt_mmss(char *buf, int size, int total_seconds);

#endif /* FMT_H */
