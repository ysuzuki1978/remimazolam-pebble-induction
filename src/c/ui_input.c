/*
 * ui_input.c — patient & bolus entry form.
 *
 * A MenuLayer lists the six inputs plus a Start row. Numeric fields
 * (age/weight/height/bolus) are edited with the built-in NumberWindow
 * (up/down + select); sex and ASA-PS toggle in place. Values persist across
 * launches (app_load_input/app_save_input). Selecting Start launches the
 * real-time run window.
 */
#include <pebble.h>
#include "app.h"
#include "fmt.h"

enum {
    ROW_AGE = 0,
    ROW_WEIGHT,
    ROW_HEIGHT,
    ROW_SEX,
    ROW_ASAPS,
    ROW_BOLUS,
    ROW_START,
    ROW_COUNT
};

static Window *s_window;
static MenuLayer *s_menu;
static NumberWindow *s_num_window;
static int s_editing_row;

/* ---- value formatting for each row ---- */
static void row_value(int row, char *buf, int size) {
    switch (row) {
        case ROW_AGE:    snprintf(buf, size, "%d yr", g_input.age); break;
        case ROW_WEIGHT: snprintf(buf, size, "%d kg", g_input.weight); break;
        case ROW_HEIGHT: snprintf(buf, size, "%d cm", g_input.height); break;
        case ROW_SEX:    snprintf(buf, size, "%s", g_input.sex == PK_SEX_MALE ? "Male" : "Female"); break;
        case ROW_ASAPS:  snprintf(buf, size, "%s", g_input.asaps == PK_ASA_1_2 ? "I-II" : "III-IV"); break;
        case ROW_BOLUS: {
            char mg[12];
            fmt_fixed1(mg, sizeof(mg), g_input.bolus_x10 / 10.0);
            snprintf(buf, size, "%s mg", mg);
            break;
        }
        default: buf[0] = '\0'; break;
    }
}

static const char *row_title(int row) {
    switch (row) {
        case ROW_AGE:    return "Age";
        case ROW_WEIGHT: return "Weight";
        case ROW_HEIGHT: return "Height";
        case ROW_SEX:    return "Sex";
        case ROW_ASAPS:  return "ASA-PS";
        case ROW_BOLUS:  return "Bolus";
        case ROW_START:  return "Start induction";
        default:         return "";
    }
}

/* ---- MenuLayer callbacks ---- */
static uint16_t get_num_rows(MenuLayer *m, uint16_t section, void *ctx) {
    return ROW_COUNT;
}

static void draw_row(GContext *gctx, const Layer *cell, MenuIndex *idx, void *ctx) {
    int row = idx->row;
    if (row == ROW_START) {
        menu_cell_basic_draw(gctx, cell, "▶ Start induction", NULL, NULL);
    } else {
        char val[16];
        row_value(row, val, sizeof(val));
        menu_cell_basic_draw(gctx, cell, row_title(row), val, NULL);
    }
}

/* ---- NumberWindow editing of a numeric field ---- */
static void num_selected(NumberWindow *nw, void *context) {
    int32_t v = number_window_get_value(nw);
    switch (s_editing_row) {
        case ROW_AGE:    g_input.age = v; break;
        case ROW_WEIGHT: g_input.weight = v; break;
        case ROW_HEIGHT: g_input.height = v; break;
        case ROW_BOLUS:  g_input.bolus_x10 = v * 10; break;   /* edited in whole mg */
        default: break;
    }
    app_save_input();
    window_stack_pop(true);                 /* back to the menu */
    if (s_menu) menu_layer_reload_data(s_menu);
}

static void edit_number(int row) {
    const char *label;
    int32_t min, max, step, value;
    switch (row) {
        case ROW_AGE:    label = "Age (yr)";       min = 18;  max = 100; step = 1; value = g_input.age; break;
        case ROW_WEIGHT: label = "Weight (kg)";    min = 30;  max = 200; step = 1; value = g_input.weight; break;
        case ROW_HEIGHT: label = "Height (cm)";    min = 120; max = 220; step = 1; value = g_input.height; break;
        case ROW_BOLUS:  label = "Bolus (mg)";     min = 1;   max = 15;  step = 1; value = g_input.bolus_x10 / 10; break;
        default: return;
    }
    s_editing_row = row;
    if (s_num_window) {
        number_window_destroy(s_num_window);
        s_num_window = NULL;
    }
    s_num_window = number_window_create(label,
        (NumberWindowCallbacks) { .selected = num_selected }, NULL);
    number_window_set_min(s_num_window, min);
    number_window_set_max(s_num_window, max);
    number_window_set_step_size(s_num_window, step);
    number_window_set_value(s_num_window, value);
    window_stack_push(number_window_get_window(s_num_window), true);
}

static void select_click(MenuLayer *m, MenuIndex *idx, void *ctx) {
    switch (idx->row) {
        case ROW_AGE:
        case ROW_WEIGHT:
        case ROW_HEIGHT:
        case ROW_BOLUS:
            edit_number(idx->row);
            break;
        case ROW_SEX:
            g_input.sex = (g_input.sex == PK_SEX_MALE) ? PK_SEX_FEMALE : PK_SEX_MALE;
            app_save_input();
            menu_layer_reload_data(m);
            break;
        case ROW_ASAPS:
            g_input.asaps = (g_input.asaps == PK_ASA_1_2) ? PK_ASA_3_4 : PK_ASA_1_2;
            app_save_input();
            menu_layer_reload_data(m);
            break;
        case ROW_START:
            app_save_input();
            run_window_push();
            break;
        default: break;
    }
}

static void window_load(Window *window) {
    Layer *root = window_get_root_layer(window);
    GRect b = layer_get_bounds(root);

    s_menu = menu_layer_create(b);
    menu_layer_set_callbacks(s_menu, NULL, (MenuLayerCallbacks) {
        .get_num_rows = get_num_rows,
        .draw_row = draw_row,
        .select_click = select_click,
    });
    menu_layer_set_click_config_onto_window(s_menu, window);
    layer_add_child(root, menu_layer_get_layer(s_menu));
}

static void window_unload(Window *window) {
    if (s_num_window) { number_window_destroy(s_num_window); s_num_window = NULL; }
    menu_layer_destroy(s_menu);
    s_menu = NULL;
    window_destroy(s_window);
    s_window = NULL;
}

void input_window_push(void) {
    s_window = window_create();
    window_set_window_handlers(s_window, (WindowHandlers) {
        .load = window_load,
        .unload = window_unload,
    });
    window_stack_push(s_window, true);
}
