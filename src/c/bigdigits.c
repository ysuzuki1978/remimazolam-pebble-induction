#include "bigdigits.h"

/* bit order: a b c d e f g (top, top-right, bottom-right, bottom, bottom-left,
   top-left, middle) */
static const uint8_t SEGMENTS[10] = {
    0x3F, 0x06, 0x5B, 0x4F, 0x66, 0x6D, 0x7D, 0x07, 0x7F, 0x6F,
};

#define DOT_SLOT_PCT 45   /* width of a decimal point slot, % of a digit */
#define THICK_PCT    30   /* stroke thickness, % of the digit width */
#define MAX_ASPECT_PCT 55 /* digit width is at most this % of its height */

/* Strokes overlap at the corners so each digit reads as one continuous shape. */
static void draw_digit(GContext *ctx, int digit, int x, int y, int w, int h, int t) {
    const uint8_t s = SEGMENTS[digit];
    const int half = (h - t) / 2;
    const int rad = t / 2;
    if (digit == 1) {
        /* a lone right-hand stroke leaves a hole next to the decimal point,
           so "1" is drawn in the middle of its cell */
        graphics_fill_rect(ctx, GRect(x + (w - t) / 2, y, t, h), rad, GCornersAll);
        return;
    }
    if (s & 0x01) graphics_fill_rect(ctx, GRect(x, y, w, t), rad, GCornersAll);
    if (s & 0x02) graphics_fill_rect(ctx, GRect(x + w - t, y, t, half + t), rad, GCornersAll);
    if (s & 0x04) graphics_fill_rect(ctx, GRect(x + w - t, y + half, t, h - half), rad, GCornersAll);
    if (s & 0x08) graphics_fill_rect(ctx, GRect(x, y + h - t, w, t), rad, GCornersAll);
    if (s & 0x10) graphics_fill_rect(ctx, GRect(x, y + half, t, h - half), rad, GCornersAll);
    if (s & 0x20) graphics_fill_rect(ctx, GRect(x, y, t, half + t), rad, GCornersAll);
    if (s & 0x40) graphics_fill_rect(ctx, GRect(x, y + half, w, t), rad, GCornersAll);
}

void bigdigits_draw(GContext *ctx, GRect r, const char *text) {
    int digits = 0, dots = 0;
    for (const char *p = text; *p; p++) {
        if (*p >= '0' && *p <= '9') digits++;
        else if (*p == '.') dots++;
    }
    if (digits == 0) return;

    const int gap = r.size.w / 40 + 1;
    const int gaps = gap * (digits + dots - 1);
    int dw = (r.size.w - gaps) * 100 / (100 * digits + DOT_SLOT_PCT * dots);
    if (dw > r.size.h * MAX_ASPECT_PCT / 100) dw = r.size.h * MAX_ASPECT_PCT / 100;
    if (dw < 4) return;
    const int dot_slot = dw * DOT_SLOT_PCT / 100;
    int thick = dw * THICK_PCT / 100;
    if (thick < 2) thick = 2;

    const int used = dw * digits + dot_slot * dots + gaps;
    int x = r.origin.x + (r.size.w - used) / 2;
    for (const char *p = text; *p; p++) {
        if (*p >= '0' && *p <= '9') {
            draw_digit(ctx, *p - '0', x, r.origin.y, dw, r.size.h, thick);
            x += dw + gap;
        } else if (*p == '.') {
            const int d = thick * 3 / 2 < dot_slot ? thick * 3 / 2 : dot_slot;
            graphics_fill_rect(ctx, GRect(x + (dot_slot - d) / 2,
                                          r.origin.y + r.size.h - d, d, d),
                               d / 2, GCornersAll);
            x += dot_slot + gap;
        }
    }
}
