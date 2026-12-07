#ifndef SOX_PHASEALIGN_H
#define SOX_PHASEALIGN_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum phasealign_status {
  PHASEALIGN_OK = 0,
  PHASEALIGN_E_INVALID = 1,
  PHASEALIGN_E_NOMEM = 2,
  PHASEALIGN_E_RANGE = 3,
  PHASEALIGN_E_FFT = 4,
  PHASEALIGN_E_IO = 5
} phasealign_status_t;

typedef enum phasealign_mode {
  PHASEALIGN_LOCK = 0,
  PHASEALIGN_CORRECT = 1,
  PHASEALIGN_NATURAL = 2
} phasealign_mode_t;

typedef struct phasealign_track {
  int track_id;
  int channels;
  const double *samples;
  size_t frames;
  const char *name;
} phasealign_track_t;

typedef struct phasealign_row {
  int track;
  int frame;
  int channel;
  double phase;
  double reference_phase;
  double correction;
  double magnitude;
  double aligned_phase;
} phasealign_row_t;

typedef struct phasealign_table {
  phasealign_row_t *rows;
  size_t row_count;
  size_t track_count;
  size_t frame_count;
  size_t channel_count;
  int reference_track;
} phasealign_table_t;

typedef struct phasealign_metrics {
  size_t active_rows;
  double before_mae;
  double before_rmse;
  double before_max;
  double before_bias;
  double after_mae;
  double after_rmse;
  double after_max;
  double waveform_correlation;
  double waveform_rms;
  double phase_improvement_db;
  double comb_phase_risk;
} phasealign_metrics_t;

typedef struct phasealign_options {
  double speed;
  double sample_rate;
  size_t frame_size;
  size_t hop_size;
  int reference_track;
  phasealign_mode_t mode;
  int bypass_unit;
} phasealign_options_t;

typedef struct phasealign_result {
  phasealign_table_t table;
  size_t *output_frames;
  double **outputs;
  double *mix;
  size_t mix_frames;
  unsigned int mix_channels;
  phasealign_metrics_t metrics;
  int unit_bypass;
  char error[256];
} phasealign_result_t;

void phasealign_options_init(phasealign_options_t *options);
const char *phasealign_strerror(int status);
double phasealign_wrap_pi(double angle);
int phasealign_process(const phasealign_track_t *tracks,
                       size_t track_count,
                       const phasealign_options_t *options,
                       phasealign_result_t *result);
void phasealign_result_clear(phasealign_result_t *result);
int phasealign_table_write_csv(const phasealign_table_t *table,
                              const char *path);
int phasealign_metrics_write_json(const phasealign_metrics_t *metrics,
                                  const char *path);
int phasealign_compare_buffers(const double *a, const double *b,
                               size_t count, double *correlation,
                               double *rms);

#ifdef __cplusplus
}
#endif

#endif
