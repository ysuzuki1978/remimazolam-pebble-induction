/*
 * bigdigits.h — large seven-segment number drawing.
 *
 * System fonts top out at about 49 px, so the main concentration readout is
 * drawn from filled rectangles instead and scaled to whatever area it is given.
 */
#ifndef BIGDIGITS_H
#define BIGDIGITS_H

#include <pebble.h>

/* Draw text made of '0'-'9' and '.' so that it fills r (centred horizontally).
   Other characters are skipped. Uses the context's current fill colour. */
void bigdigits_draw(GContext *ctx, GRect r, const char *text);

#endif /* BIGDIGITS_H */
