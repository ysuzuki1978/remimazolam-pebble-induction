/*
 * app.h — shared application state and window navigation.
 */
#ifndef APP_H
#define APP_H

#include "pk_model.h"

/*
 * Patient input shared across windows. Bolus is stored in tenths of a
 * milligram (bolus_x10) so the number picker can step in 0.5 mg without
 * floating point. mg = bolus_x10 / 10.0.
 */
typedef struct {
    int age;        /* years        [18..100] */
    int weight;     /* kg           [30..200] */
    int height;     /* cm           [120..220] */
    int sex;        /* PK_SEX_MALE | PK_SEX_FEMALE */
    int asaps;      /* PK_ASA_1_2  | PK_ASA_3_4 */
    int bolus_x10;  /* 0.1 mg units [10..150] -> 1.0..15.0 mg */
} PatientInput;

/* Single shared instance (defined in main.c). */
extern PatientInput g_input;

/* Persisted across app launches via persist storage. */
void app_load_input(void);
void app_save_input(void);

/* Window navigation. */
void input_window_push(void);   /* patient/bolus entry form */
void run_window_push(void);     /* real-time Ce display + LOC record */

#endif /* APP_H */
