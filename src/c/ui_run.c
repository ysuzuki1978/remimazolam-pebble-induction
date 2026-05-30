/*
 * ui_run.c — real-time induction window.
 *
 * On entry: a1 = bolus (mg), PK params computed from g_input; a 600 ms timer
 * advances one RK4 step (dt = 0.01 min) per tick, exactly as the original
 * induction-engine ran (1 tick == 0.6 s of simulated time, no real-time drift).
 *
 * SELECT = record LOC (effect-site Ce + elapsed time at loss of consciousness)
 * UP     = pause / resume
 * BACK   = stop and return to the input form
 */
#include <pebble.h>
#include "app.h"
#include "pk_model.h"
#include "fmt.h"

#define TICK_MS 600
#define DT_MIN  0.01            /* minutes advanced per tick (== 0.6 s) */

static Window *s_window;
static TextLayer *s_title_layer;
static TextLayer *s_ce_layer;
static TextLayer *s_unit_layer;
static TextLayer *s_time_layer;
static TextLayer *s_cp_layer;
static TextLayer *s_loc_layer;
static TextLayer *s_hint_layer;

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
static char s_cp_buf[24];
static char s_loc_buf[48];
static char s_unit_buf[24];

static int elapsed_seconds(void) {
    /* 1 tick = 0.6 s; round to nearest second for display */
    return (int)(s_ticks * 0.6 + 0.5);
}

static void render(void) {
    char tmp[16];

    fmt_fixed3(s_ce_buf, sizeof(s_ce_buf), s_state.ce);
    text_layer_set_text(s_ce_layer, s_ce_buf);

    fmt_mmss(s_time_buf, sizeof(s_time_buf), elapsed_seconds());
    text_layer_set_text(s_time_layer, s_time_buf);

    fmt_fixed3(tmp, sizeof(tmp), pk_plasma_conc(&s_state, &s_pk));
    snprintf(s_cp_buf, sizeof(s_cp_buf), "Cp %s", tmp);
    text_layer_set_text(s_cp_layer, s_cp_buf);

    if (s_loc_recorded) {
        char ce_s[16], t_s[16];
        fmt_fixed3(ce_s, sizeof(ce_s), s_loc_ce);
        fmt_mmss(t_s, sizeof(t_s), s_loc_seconds);
        snprintf(s_loc_buf, sizeof(s_loc_buf), "LOC %s @ %s", ce_s, t_s);
        text_layer_set_text(s_loc_layer, s_loc_buf);
    } else {
        text_layer_set_text(s_loc_layer, s_running ? "" : "PAUSED");
    }

    text_layer_set_text(s_hint_layer, s_running ? "SEL=LOC  UP=pause"
                                                : "UP=resume");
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

    s_title_layer = make_label(root, GRect(0, 2, w, 22),
                               FONT_KEY_GOTHIC_18_BOLD, GTextAlignmentCenter);
    text_layer_set_text(s_title_layer, "Ce  (ug/mL)");

    s_ce_layer = make_label(root, GRect(0, 24, w, 50),
                            FONT_KEY_BITHAM_42_BOLD, GTextAlignmentCenter);

    s_unit_layer = make_label(root, GRect(0, 74, w, 18),
                              FONT_KEY_GOTHIC_14, GTextAlignmentCenter);

    s_time_layer = make_label(root, GRect(0, 94, w, 34),
                              FONT_KEY_GOTHIC_28_BOLD, GTextAlignmentCenter);

    s_cp_layer = make_label(root, GRect(0, 130, w, 22),
                            FONT_KEY_GOTHIC_18, GTextAlignmentCenter);

    s_loc_layer = make_label(root, GRect(0, 152, w, 22),
                             FONT_KEY_GOTHIC_18_BOLD, GTextAlignmentCenter);

    s_hint_layer = make_label(root, GRect(0, b.size.h - 20, w, 18),
                              FONT_KEY_GOTHIC_14, GTextAlignmentCenter);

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

    /* Show the ke0 actually used (numerical ~0.20-0.24, or regression fallback).
       Also logged so it can be read off real hardware via `pebble logs`. */
    {
        char ke0_s[12];
        fmt_fixed3(ke0_s, sizeof(ke0_s), s_pk.ke0);
        snprintf(s_unit_buf, sizeof(s_unit_buf), "ke0 %s /min", ke0_s);
        text_layer_set_text(s_unit_layer, s_unit_buf);
    }
    APP_LOG(APP_LOG_LEVEL_INFO, "ke0_x100000=%d V1_x1000=%d k10_x100000=%d",
            (int)(s_pk.ke0 * 100000), (int)(s_pk.V1 * 1000),
            (int)(s_pk.k10 * 100000));

    render();
    start_timer();
}

static void window_unload(Window *window) {
    stop_timer();
    text_layer_destroy(s_title_layer);
    text_layer_destroy(s_ce_layer);
    text_layer_destroy(s_unit_layer);
    text_layer_destroy(s_time_layer);
    text_layer_destroy(s_cp_layer);
    text_layer_destroy(s_loc_layer);
    text_layer_destroy(s_hint_layer);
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
