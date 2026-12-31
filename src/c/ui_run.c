/*
 * ui_run.c — real-time induction window.
 *
 * On entry: a1 = bolus (mg), PK params computed from g_input; a 600 ms timer
 * advances one RK4 step (dt = 0.01 min) per tick, exactly as the original
 * induction-engine ran (1 tick == 0.6 s of simulated time, no real-time drift).
 *
 * Layout, top to bottom: patient and dose (two lines), the Ce label, Ce in
 * seven-segment digits filling all remaining space, elapsed time, the LOC
 * record (or the button hint until LOC is recorded), and Cp with ke0.
 *
 * SELECT = record LOC (effect-site Ce + elapsed time at loss of consciousness)
 * UP     = pause / resume
 * BACK   = stop and return to the input form
 */
#include <pebble.h>
#include "app.h"
#include "pk_model.h"
#include "fmt.h"
#include "bigdigits.h"

#define TICK_MS 600
#define DT_MIN  0.01            /* minutes advanced per tick (== 0.6 s) */

static Window *s_window;
static TextLayer *s_info1_layer;
static TextLayer *s_info2_layer;
static TextLayer *s_title_layer;
static Layer *s_ce_layer;
static TextLayer *s_time_layer;
static TextLayer *s_loc_layer;
static TextLayer *s_cp_layer;

static PKParams s_pk;
static SimState s_state;
static AppTimer *s_timer;
static int s_ticks;             /* elapsed ticks (each 0.6 s) */
static bool s_running;
static bool s_loc_recorded;
static double s_loc_ce;
static int s_loc_seconds;

/* persistent text buffers (TextLayer stores the pointer, not a copy) */
static char s_ce_buf[16];
static char s_time_buf[16];
static char s_cp_buf[40];
static char s_loc_buf[48];
static char s_ke0_buf[12];
static char s_info1_buf[24];
static char s_info2_buf[32];

static int elapsed_seconds(void) {
    /* 1 tick = 0.6 s; round to nearest second for display */
    return (int)(s_ticks * 0.6 + 0.5);
}

static void render(void) {
    char tmp[16];

    fmt_fixed3(s_ce_buf, sizeof(s_ce_buf), s_state.ce);
    layer_mark_dirty(s_ce_layer);

    fmt_mmss(s_time_buf, sizeof(s_time_buf), elapsed_seconds());
    text_layer_set_text(s_time_layer, s_time_buf);

    if (s_running) {
        fmt_fixed3(tmp, sizeof(tmp), pk_plasma_conc(&s_state, &s_pk));
        snprintf(s_cp_buf, sizeof(s_cp_buf), "Cp %s  ke0 %s", tmp, s_ke0_buf);
    } else {
        snprintf(s_cp_buf, sizeof(s_cp_buf), "PAUSED  UP=resume");
    }
    text_layer_set_text(s_cp_layer, s_cp_buf);

    if (s_loc_recorded) {
        char ce_s[16], t_s[16];
        fmt_fixed3(ce_s, sizeof(ce_s), s_loc_ce);
        fmt_mmss(t_s, sizeof(t_s), s_loc_seconds);
        snprintf(s_loc_buf, sizeof(s_loc_buf), "LOC %s @ %s", ce_s, t_s);
        text_layer_set_text(s_loc_layer, s_loc_buf);
    } else {
        text_layer_set_text(s_loc_layer, "SEL=LOC  UP=pause");
    }
}

static void ce_update_proc(Layer *layer, GContext *ctx) {
    graphics_context_set_fill_color(ctx, GColorBlack);
    bigdigits_draw(ctx, layer_get_bounds(layer), s_ce_buf);
}

static void timer_callback(void *data) {
    if (!s_running) return;
    pk_rk4_step(&s_state, &s_pk, 0.0 /* bolus-only */, DT_MIN);
    s_ticks++;
    render();
    s_timer = app_timer_register(TICK_MS, timer_callback, NULL);
}

static void start_timer(void) {
    if (s_timer == NULL) {
        s_timer = app_timer_register(TICK_MS, timer_callback, NULL);
    }
}

static void stop_timer(void) {
    if (s_timer != NULL) {
        app_timer_cancel(s_timer);
        s_timer = NULL;
    }
}

static void select_click(ClickRecognizerRef recognizer, void *context) {
    /* Record loss of consciousness at the current effect-site concentration. */
    s_loc_ce = s_state.ce;
    s_loc_seconds = elapsed_seconds();
    s_loc_recorded = true;
    vibes_short_pulse();
    render();
}

static void up_click(ClickRecognizerRef recognizer, void *context) {
    s_running = !s_running;
    if (s_running) {
        start_timer();
    } else {
        stop_timer();
    }
    render();
}

static void click_config(void *context) {
    window_single_click_subscribe(BUTTON_ID_SELECT, select_click);
    window_single_click_subscribe(BUTTON_ID_UP, up_click);
}

static TextLayer *make_label(Layer *root, GRect frame, const char *font_key,
                             GTextAlignment align) {
    TextLayer *t = text_layer_create(frame);
    text_layer_set_background_color(t, GColorClear);
    text_layer_set_text_color(t, GColorBlack);
    text_layer_set_font(t, fonts_get_system_font(font_key));
    text_layer_set_text_alignment(t, align);
    layer_add_child(root, text_layer_get_layer(t));
    return t;
}

static void window_load(Window *window) {
    Layer *root = window_get_root_layer(window);
    GRect b = layer_get_bounds(root);
    int w = b.size.w;
    int h = b.size.h;
    bool big = h >= 200;            /* emery (200x228) vs basalt (144x168) */

    /* top: patient and dose */
    int info_pitch = big ? 19 : 15;
    const char *info_font = big ? FONT_KEY_GOTHIC_18_BOLD : FONT_KEY_GOTHIC_14_BOLD;
    s_info1_layer = make_label(root, GRect(0, -2, w, info_pitch + 4),
                               info_font, GTextAlignmentCenter);
    s_info2_layer = make_label(root, GRect(0, info_pitch - 2, w, info_pitch + 4),
                               info_font, GTextAlignmentCenter);
    int title_y = 2 * info_pitch;
    s_title_layer = make_label(root, GRect(0, title_y, w, 18),
                               FONT_KEY_GOTHIC_14, GTextAlignmentCenter);
    text_layer_set_text(s_title_layer, "Ce (ug/mL)");

    /* bottom: Cp + ke0, LOC record, elapsed time */
    int cp_y = h - 19;
    int loc_y = cp_y - (big ? 21 : 18);
    int time_h = big ? 32 : 28;
    int time_y = loc_y - time_h + 4;
    s_time_layer = make_label(root, GRect(0, time_y, w, time_h),
                              big ? FONT_KEY_GOTHIC_28_BOLD : FONT_KEY_GOTHIC_24_BOLD,
                              GTextAlignmentCenter);
    s_loc_layer = make_label(root, GRect(0, loc_y, w, 22),
                             big ? FONT_KEY_GOTHIC_18_BOLD : FONT_KEY_GOTHIC_14_BOLD,
                             GTextAlignmentCenter);
    s_cp_layer = make_label(root, GRect(0, cp_y, w, 18),
                            FONT_KEY_GOTHIC_14, GTextAlignmentCenter);

    /* middle: Ce takes everything that is left */
    int ce_y = title_y + 20;
    int ce_bottom = time_y + 2;     /* keeps clear of the time below */
    s_ce_layer = layer_create(GRect(6, ce_y, w - 12, ce_bottom - ce_y));
    layer_set_update_proc(s_ce_layer, ce_update_proc);
    layer_add_child(root, s_ce_layer);

    /* Initialise simulation from the shared patient input. */
    pk_calculate((double)g_input.age, (double)g_input.weight,
                 (double)g_input.height, g_input.sex, g_input.asaps, &s_pk);
    s_state.a1 = g_input.bolus_x10 / 10.0;   /* bolus dose in mg */
    s_state.a2 = 0.0;
    s_state.a3 = 0.0;
    s_state.ce = 0.0;
    s_ticks = 0;
    s_running = true;
    s_loc_recorded = false;

    /* The ke0 actually used (numerical ~0.20-0.24, or regression fallback). */
    fmt_fixed3(s_ke0_buf, sizeof(s_ke0_buf), s_pk.ke0);

    /* Patient and dose, as entered on the form. */
    {
        char mg[12];
        fmt_fixed1(mg, sizeof(mg), g_input.bolus_x10 / 10.0);
        snprintf(s_info1_buf, sizeof(s_info1_buf), "%dy %dkg %dcm",
                 g_input.age, g_input.weight, g_input.height);
        snprintf(s_info2_buf, sizeof(s_info2_buf), "%s ASA %s %smg",
                 g_input.sex == PK_SEX_MALE ? "M" : "F",
                 g_input.asaps == PK_ASA_1_2 ? "I-II" : "III-IV", mg);
        text_layer_set_text(s_info1_layer, s_info1_buf);
        text_layer_set_text(s_info2_layer, s_info2_buf);
    }

    render();
    start_timer();
}

static void window_unload(Window *window) {
    stop_timer();
    text_layer_destroy(s_info1_layer);
    text_layer_destroy(s_info2_layer);
    text_layer_destroy(s_title_layer);
    layer_destroy(s_ce_layer);
    text_layer_destroy(s_time_layer);
    text_layer_destroy(s_loc_layer);
    text_layer_destroy(s_cp_layer);
    window_destroy(s_window);
    s_window = NULL;
}

void run_window_push(void) {
    s_window = window_create();
    window_set_click_config_provider(s_window, click_config);
    window_set_window_handlers(s_window, (WindowHandlers) {
        .load = window_load,
        .unload = window_unload,
    });
    window_stack_push(s_window, true);
}
