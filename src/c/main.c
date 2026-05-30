/*
 * main.c — application entry point and shared patient state.
 *
 * Phase 3: launches straight into the run window with a default patient so the
 * real-time engine can be exercised. Phase 4 will launch the input form first.
 */
#include <pebble.h>
#include "app.h"
#include "pk_model.h"

/* The SDK 4.9.77 (gcc 4.7.2) newlib libm — exp/pow/acos — references __errno
   for domain-error reporting, but the Pebble runtime does not provide it.
   Supply a minimal reentrant errno so the math functions link. We never act on
   errno (inputs are pre-validated), so a single static int is sufficient. */
int *__errno(void) {
    static int s_errno = 0;
    return &s_errno;
}

/* Shared patient input (default: 50 y / 70 kg / 170 cm / male / ASA I-II,
   bolus 7.0 mg). */
PatientInput g_input = {
    .age = 50,
    .weight = 70,
    .height = 170,
    .sex = PK_SEX_MALE,
    .asaps = PK_ASA_1_2,
    .bolus_x10 = 70,
};

/* Persist storage keys for the patient input. */
enum {
    PK_KEY_AGE = 1,
    PK_KEY_WEIGHT,
    PK_KEY_HEIGHT,
    PK_KEY_SEX,
    PK_KEY_ASAPS,
    PK_KEY_BOLUS_X10,
};

void app_load_input(void) {
    if (persist_exists(PK_KEY_AGE))       g_input.age       = persist_read_int(PK_KEY_AGE);
    if (persist_exists(PK_KEY_WEIGHT))    g_input.weight    = persist_read_int(PK_KEY_WEIGHT);
    if (persist_exists(PK_KEY_HEIGHT))    g_input.height    = persist_read_int(PK_KEY_HEIGHT);
    if (persist_exists(PK_KEY_SEX))       g_input.sex       = persist_read_int(PK_KEY_SEX);
    if (persist_exists(PK_KEY_ASAPS))     g_input.asaps     = persist_read_int(PK_KEY_ASAPS);
    if (persist_exists(PK_KEY_BOLUS_X10)) g_input.bolus_x10 = persist_read_int(PK_KEY_BOLUS_X10);
}

void app_save_input(void) {
    persist_write_int(PK_KEY_AGE,       g_input.age);
    persist_write_int(PK_KEY_WEIGHT,    g_input.weight);
    persist_write_int(PK_KEY_HEIGHT,    g_input.height);
    persist_write_int(PK_KEY_SEX,       g_input.sex);
    persist_write_int(PK_KEY_ASAPS,     g_input.asaps);
    persist_write_int(PK_KEY_BOLUS_X10, g_input.bolus_x10);
}

static void init(void) {
    app_load_input();
    input_window_push();
}

static void deinit(void) {
}

int main(void) {
    init();
    app_event_loop();
    deinit();
}
