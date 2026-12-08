/* libSoX transient-protected time stretching support.
 *
 * The analyzer detects frame-level onset strength, builds a protection
 * plan before rendering, and uses exact anchor copies for strong
 * transients plus weighted overlap-add for the remaining material.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; either version 2.1 of the License, or
 * (at your option) any later version.
 */

#ifndef TRANSIENT_PROTECT_H
#define TRANSIENT_PROTECT_H

#include "sox.h"
#include <stddef.h>

typedef enum {
  TP_METHOD_NORMAL = 0,   /* Ordinary frame: weighted OLA stretching. */
  TP_METHOD_SOFT,        /* Weak onset: lightly guided OLA. */
  TP_METHOD_GUARD,       /* Medium onset: shorter protected OLA window. */
  TP_METHOD_HARD,        /* Strong onset: exact attack anchor copy. */
  TP_METHOD_PASSTHROUGH  /* factor == 1: byte/sample-identical path. */
} tp_method_t;

typedef struct {
  double rate;            /* Input sample rate in Hz. */
  size_t channels;        /* Interleaved channels. */
  double factor;          /* tempo factor: output duration = input / factor. */
  double frame_ms;        /* Analysis frame length in milliseconds. */
  double protect_ms;      /* Base protection window in milliseconds. */
  double sensitivity;     /* 0..1; larger means more sensitive detection. */
  int all_frames_table;   /* Print every analysis frame, not only events. */
  int report;             /* Print the plan and retention report. */
} tp_config_t;

typedef struct {
  float *samples;         /* Interleaved float output, range about [-1, 1]. */
  size_t sample_count;    /* Number of interleaved output samples. */
  size_t frame_count;     /* Number of output wide frames. */
  double retention;       /* Weighted transient attack retention, 0..1. */
  double strong_retention;
  double elapsed_seconds;
  size_t analysis_frames;
  size_t transient_frames;
  size_t protected_windows;
  size_t merged_windows;
} tp_result_t;

typedef struct {
  tp_config_t config;
  sox_sample_t *input;
  size_t input_samples;
  size_t input_capacity;
  float *output;
  size_t output_samples;
  size_t output_cursor;
  tp_result_t result;
  int prepared;
} tp_sox_state_t;

const char *tp_method_name(tp_method_t method);
int tp_render_protected(const sox_sample_t *input, size_t input_samples,
    const tp_config_t *config, tp_result_t *result);
void tp_result_clear(tp_result_t *result);

void tp_sox_init(tp_sox_state_t *state, const tp_config_t *config);
int tp_sox_store(tp_sox_state_t *state, const sox_sample_t *samples,
    size_t sample_count);
int tp_sox_drain(tp_sox_state_t *state, sox_sample_t *output,
    size_t *output_samples, uint64_t *clips);
void tp_sox_free(tp_sox_state_t *state);

#endif
