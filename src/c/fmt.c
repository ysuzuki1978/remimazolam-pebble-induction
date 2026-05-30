#include "fmt.h"
#include <stdio.h>

void fmt_fixed3(char *buf, int size, double v) {
    if (v < 0) v = 0;
    long scaled = (long)(v * 1000.0 + 0.5);   /* round to 3 decimals */
    long whole = scaled / 1000;
    long frac = scaled % 1000;
    snprintf(buf, size, "%ld.%03ld", whole, frac);
}

void fmt_fixed1(char *buf, int size, double v) {
    if (v < 0) v = 0;
    long scaled = (long)(v * 10.0 + 0.5);      /* round to 1 decimal */
    long whole = scaled / 10;
    long frac = scaled % 10;
    snprintf(buf, size, "%ld.%01ld", whole, frac);
}

void fmt_mmss(char *buf, int size, int total_seconds) {
    if (total_seconds < 0) total_seconds = 0;
    int m = total_seconds / 60;
    int s = total_seconds % 60;
    snprintf(buf, size, "%d:%02d", m, s);
}
