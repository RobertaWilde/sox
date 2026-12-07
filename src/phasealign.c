#include "phasealign.h"
#include "fft4g.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define PA_PI 3.14159265358979323846
#define PA_TWO_PI 6.28318530717958647692
#define PA_DEFAULT_FRAME 1024
#define PA_MIN_FRAME 16
#define PA_MAX_FRAME 65536
#define PA_MAX_OUTPUT_FRAMES ((size_t)512 * 1024 * 1024)

typedef struct {
  int n;
  int *ip;
  double *work;
  double *data;
} pa_fft_t;

typedef struct {
  pa_fft_t fft;
  double *window;
  size_t *positions;
  int *anchor_bin;
  double *reference_aligned;
  int *row_map;
  float *spectrum_cache;
} pa_work_t;

static int pa_synthesize_all(const phasealign_track_t *tracks,
                            size_t track_count,
                            const phasealign_options_t *options,
                            const double *window, size_t global_frames,
                            size_t max_channels, const size_t *positions,
                            const int *anchor_bin, int *row_map,
                            double *reference_aligned,
                            const float *spectrum_cache,
                            phasealign_result_t *result);

void phasealign_options_init(phasealign_options_t *options)
{
  if (!options)
    return;
  memset(options, 0, sizeof(*options));
  options->speed = 1.0;
  options->sample_rate = 44100.0;
  options->frame_size = PA_DEFAULT_FRAME;
  options->hop_size = PA_DEFAULT_FRAME / 2;
  options->reference_track = -1;
  options->mode = PHASEALIGN_LOCK;
  options->bypass_unit = 1;
}

const char *phasealign_strerror(int status)
{
  switch (status) {
  case PHASEALIGN_OK: return "ok";
  case PHASEALIGN_E_INVALID: return "invalid phase-align argument";
  case PHASEALIGN_E_NOMEM: return "out of memory";
  case PHASEALIGN_E_RANGE: return "speed or buffer range is too large";
  case PHASEALIGN_E_FFT: return "FFT initialization failed";
  case PHASEALIGN_E_IO: return "cannot write phase table or report";
  default: return "unknown phase-align error";
  }
}

double phasealign_wrap_pi(double angle)
{
  double wrapped = fmod(angle + PA_PI, PA_TWO_PI);
  if (wrapped < 0.0)
    wrapped += PA_TWO_PI;
  return wrapped - PA_PI;
}

static size_t pa_frame_count(size_t frames, size_t hop)
{
  if (frames == 0)
    return 0;
  return (frames - 1) / hop + 1;
}

static int pa_is_power_of_two(size_t value)
{
  return value >= 2 && (value & (value - 1)) == 0;
}

static int pa_fft_init(pa_fft_t *fft, int n)
{
  int br_count;

  memset(fft, 0, sizeof(*fft));
  fft->n = n;
  br_count = dft_br_len(n) + 8;
  fft->ip = calloc((size_t)br_count, sizeof(*fft->ip));
  fft->work = malloc((size_t)(n / 2) * sizeof(*fft->work));
  fft->data = malloc((size_t)n * sizeof(*fft->data));
  if (!fft->ip || !fft->work || !fft->data)
    return PHASEALIGN_E_NOMEM;

  fft->ip[0] = 0;
  memset(fft->data, 0, (size_t)n * sizeof(*fft->data));
  lsx_rdft(n, 1, fft->data, fft->ip, fft->work);
  return PHASEALIGN_OK;
}

static void pa_fft_free(pa_fft_t *fft)
{
  if (!fft)
    return;
  free(fft->ip);
  free(fft->work);
  free(fft->data);
  memset(fft, 0, sizeof(*fft));
}

static void pa_fft_forward(pa_fft_t *fft, const double *input)
{
  memcpy(fft->data, input, (size_t)fft->n * sizeof(*fft->data));
  lsx_rdft(fft->n, 1, fft->data, fft->ip, fft->work);
}

static void pa_fft_inverse_scale(pa_fft_t *fft)
{
  int i;
  lsx_rdft(fft->n, -1, fft->data, fft->ip, fft->work);
  for (i = 0; i < fft->n; ++i)
    fft->data[i] *= 2.0 / (double)fft->n;
}

static void pa_spectrum_unpack(const pa_fft_t *fft, double *magnitude,
                              double *phase)
{
  int n = fft->n;
  int bins = n / 2;
  int k;

  magnitude[0] = fabs(fft->data[0]);
  phase[0] = fft->data[0] < 0.0 ? PA_PI : 0.0;
  magnitude[bins] = fabs(fft->data[1]);
  phase[bins] = fft->data[1] < 0.0 ? PA_PI : 0.0;

  for (k = 1; k < bins; ++k) {
    double real = fft->data[2 * k];
    double imag = fft->data[2 * k + 1];
    magnitude[k] = hypot(real, imag);
    phase[k] = atan2(imag, real);
  }
}

static void pa_spectrum_pack(pa_fft_t *fft, const double *magnitude,
                            const double *phase)
{
  int n = fft->n;
  int bins = n / 2;
  int k;

  fft->data[0] = magnitude[0] * cos(phase[0]);
  fft->data[1] = magnitude[bins] * cos(phase[bins]);
  for (k = 1; k < bins; ++k) {
    fft->data[2 * k] = magnitude[k] * cos(phase[k]);
    fft->data[2 * k + 1] = magnitude[k] * sin(phase[k]);
  }
  pa_fft_inverse_scale(fft);
}

static void pa_analyze_frame(const phasealign_track_t *track, int channel,
                            size_t frame,
                            const phasealign_options_t *options,
                            pa_fft_t *fft, const double *window,
                            double *frame_buffer, double *magnitude,
                            double *phase)
{
  size_t frame_size = options->frame_size;
  size_t start = frame * options->hop_size;
  size_t available = 0;
  size_t n;

  memset(frame_buffer, 0, frame_size * sizeof(*frame_buffer));
  if (start < track->frames)
    available = frame_size < track->frames - start
                    ? frame_size
                    : track->frames - start;
  for (n = 0; n < available; ++n) {
    frame_buffer[n] =
        track->samples[(start + n) * (size_t)track->channels +
                       (size_t)channel] *
        window[n];
  }
  pa_fft_forward(fft, frame_buffer);
  pa_spectrum_unpack(fft, magnitude, phase);
}

static int pa_choose_reference(const phasealign_track_t *tracks,
                              size_t track_count, int channel,
                              int requested)
{
  size_t best_frames = 0;
  int best = -1;
  size_t i;

  if (requested >= 0 && (size_t)requested < track_count &&
      tracks[requested].channels > channel)
    return requested;

  for (i = 0; i < track_count; ++i) {
    if (tracks[i].channels > channel && tracks[i].frames > best_frames) {
      best = (int)i;
      best_frames = tracks[i].frames;
    }
  }
  if (best >= 0)
    return best;
  for (i = 0; i < track_count; ++i) {
    if (tracks[i].channels > channel)
      return (int)i;
  }
  return -1;
}

static void pa_append_row(phasealign_table_t *table, int *row_map,
                         size_t global_frames, size_t channel_count,
                         int track, int frame, int channel,
                         double phase, double reference_phase,
                         double magnitude)
{
  phasealign_row_t *row;
  size_t map_index;

  row = &table->rows[table->row_count++];
  row->track = track;
  row->frame = frame;
  row->channel = channel;
  row->phase = phasealign_wrap_pi(phase);
  row->reference_phase = phasealign_wrap_pi(reference_phase);
  row->correction = phasealign_wrap_pi(row->reference_phase - row->phase);
  row->magnitude = magnitude;
  row->aligned_phase = 0.0;

  map_index = ((size_t)track * global_frames + (size_t)frame) *
                  channel_count + (size_t)channel;
  if (row_map)
    row_map[map_index] = (int)(table->row_count - 1);
}

static void pa_compute_before_metrics(const phasealign_table_t *table,
                                     phasealign_metrics_t *metrics)
{
  double sum_abs = 0.0;
  double sum_squared = 0.0;
  double max_error = 0.0;
  double sine_sum = 0.0;
  double cosine_sum = 0.0;
  double comb_sum = 0.0;
  size_t active = 0;
  size_t i;

  memset(metrics, 0, sizeof(*metrics));
  for (i = 0; i < table->row_count; ++i) {
    const phasealign_row_t *row = &table->rows[i];
    double error;

    if (row->magnitude < 1e-10)
      continue;
    error = row->correction;
    sum_abs += fabs(error);
    sum_squared += error * error;
    if (fabs(error) > max_error)
      max_error = fabs(error);
    sine_sum += sin(error);
    cosine_sum += cos(error);
    comb_sum += 1.0 - fabs(cos(error * 0.5));
    ++active;
  }

  metrics->active_rows = active;
  if (active) {
    metrics->before_mae = sum_abs / (double)active;
    metrics->before_rmse = sqrt(sum_squared / (double)active);
    metrics->before_max = max_error;
    metrics->before_bias = atan2(sine_sum, cosine_sum);
    metrics->comb_phase_risk = comb_sum / (double)active;
  }
}

static void pa_compute_after_metrics(const phasealign_table_t *table,
                                     const double *reference_aligned,
                                     size_t global_frames,
                                     phasealign_metrics_t *metrics)
{
  double sum_abs = 0.0;
  double sum_squared = 0.0;
  double max_error = 0.0;
  size_t active = 0;
  size_t i;

  for (i = 0; i < table->row_count; ++i) {
    const phasealign_row_t *row = &table->rows[i];
    size_t reference_index;
    double error;

    if (row->magnitude < 1e-10)
      continue;
    reference_index = ((size_t)row->channel * global_frames +
                        (size_t)row->frame);
    error = phasealign_wrap_pi(row->aligned_phase -
                             reference_aligned[reference_index]);
    sum_abs += fabs(error);
    sum_squared += error * error;
    if (fabs(error) > max_error)
      max_error = fabs(error);
    ++active;
  }

  if (active) {
    metrics->after_mae = sum_abs / (double)active;
    metrics->after_rmse = sqrt(sum_squared / (double)active);
    metrics->after_max = max_error;
  }
  if (metrics->before_rmse > 1e-12)
    metrics->phase_improvement_db =
        20.0 * log10(metrics->before_rmse /
                     (metrics->after_rmse > 1e-12 ? metrics->after_rmse
                                                  : 1e-12));
  else if (metrics->after_rmse < 1e-12)
    metrics->phase_improvement_db = 999.0;
}

static int pa_compare_strided(const double *a, size_t stride_a,
                             const double *b, size_t stride_b,
                             size_t count, double *correlation, double *rms);

int phasealign_compare_buffers(const double *a, const double *b, size_t count,
                              double *correlation, double *rms)
{
  return pa_compare_strided(a, 1, b, 1, count, correlation, rms);
}

static int pa_compare_strided(const double *a, size_t stride_a,
                             const double *b, size_t stride_b,
                             size_t count, double *correlation, double *rms)
{
  double mean_a = 0.0, mean_b = 0.0;
  double covariance = 0.0, variance_a = 0.0, variance_b = 0.0;
  double difference_square = 0.0;
  size_t i;

  if (!a || !b || count == 0) {
    if (correlation) *correlation = 1.0;
    if (rms) *rms = 0.0;
    return PHASEALIGN_OK;
  }

  for (i = 0; i < count; ++i) {
    mean_a += a[i * stride_a];
    mean_b += b[i * stride_b];
  }
  mean_a /= (double)count;
  mean_b /= (double)count;

  for (i = 0; i < count; ++i) {
    double da = a[i * stride_a] - mean_a;
    double db = b[i * stride_b] - mean_b;
    double difference = a[i * stride_a] - b[i * stride_b];
    covariance += da * db;
    variance_a += da * da;
    variance_b += db * db;
    difference_square += difference * difference;
  }

  if (correlation) {
    double denominator = sqrt(variance_a * variance_b);
    *correlation = denominator > 1e-18 ? covariance / denominator : 1.0;
    if (*correlation < -1.0) *correlation = -1.0;
    if (*correlation > 1.0) *correlation = 1.0;
  }
  if (rms)
    *rms = sqrt(difference_square / (double)count);
  return PHASEALIGN_OK;
}

static void pa_build_mix_and_waveform(const phasealign_track_t *tracks,
                                     size_t track_count,
                                     phasealign_result_t *result)
{
  unsigned channels = result->table.channel_count;
  size_t mix_frames = 0;
  size_t i;
  int reference = result->table.reference_track;
  double correlation_min = 1.0;
  double rms_square_sum = 0.0;
  size_t comparison_count = 0;

  for (i = 0; i < track_count; ++i) {
    if (result->output_frames[i] > mix_frames)
      mix_frames = result->output_frames[i];
  }
  result->mix_frames = mix_frames;
  result->mix_channels = channels;

  if (mix_frames > 0) {
    result->mix = calloc(mix_frames * channels, sizeof(*result->mix));
    if (result->mix) {
      for (i = 0; i < track_count; ++i) {
        unsigned channel;
        size_t frame;
        for (frame = 0; frame < result->output_frames[i]; ++frame) {
          for (channel = 0; channel < (unsigned)tracks[i].channels; ++channel) {
            result->mix[frame * channels + channel] +=
                result->outputs[i][frame * tracks[i].channels + channel];
          }
        }
      }
    }
  }

  if (reference < 0 || (size_t)reference >= track_count ||
      !result->outputs[reference]) {
    for (i = 0; i < track_count; ++i) {
      if (result->outputs[i]) {
        reference = (int)i;
        break;
      }
    }
  }

  for (i = 0; i < track_count; ++i) {
    unsigned channel;
    if ((int)i == reference || !result->outputs[i] ||
        !result->outputs[reference])
      continue;
    for (channel = 0;
         channel < (unsigned)tracks[i].channels &&
         channel < (unsigned)tracks[reference].channels;
         ++channel) {
      double correlation, rms;
      size_t count = result->output_frames[i] <
                             result->output_frames[reference]
                         ? result->output_frames[i]
                         : result->output_frames[reference];
      pa_compare_strided(result->outputs[i] + channel,
                         (size_t)tracks[i].channels,
                         result->outputs[reference] + channel,
                         (size_t)tracks[reference].channels, count,
                         &correlation, &rms);
      if (correlation < correlation_min)
        correlation_min = correlation;
      rms_square_sum += rms * rms;
      ++comparison_count;
    }
  }

  result->metrics.waveform_correlation =
      comparison_count ? correlation_min : 1.0;
  result->metrics.waveform_rms =
      comparison_count ? sqrt(rms_square_sum / (double)comparison_count)
                        : 0.0;
}

static void pa_work_free(pa_work_t *work)
{
  if (!work)
    return;
  pa_fft_free(&work->fft);
  free(work->window);
  free(work->positions);
  free(work->anchor_bin);
  free(work->reference_aligned);
  free(work->row_map);
  free(work->spectrum_cache);
  memset(work, 0, sizeof(*work));
}

typedef struct {
  pa_fft_t fft;
  double *magnitude;
  double *phase;
  double *frame;
} pa_cache_worker_t;

static void pa_cache_worker_free(pa_cache_worker_t *worker)
{
  if (!worker)
    return;
  pa_fft_free(&worker->fft);
  free(worker->magnitude);
  free(worker->phase);
  free(worker->frame);
}

static int pa_populate_spectrum_cache(
    const phasealign_track_t *tracks, size_t track_count,
    const phasealign_options_t *options, const double *window,
    size_t global_frames, size_t max_channels, float *cache)
{
  size_t bins = options->frame_size / 2 + 1;
  size_t job_count = track_count * max_channels * global_frames;
  size_t cache_stride = 2 * bins;
  int thread_count = 1;
  pa_cache_worker_t *workers;
  size_t job;
  int status = PHASEALIGN_OK;

#ifdef _OPENMP
  thread_count = omp_get_max_threads();
  if (thread_count < 1)
    thread_count = 1;
#endif
  workers = calloc((size_t)thread_count, sizeof(*workers));
  if (!workers)
    return PHASEALIGN_E_NOMEM;
  for (int thread = 0; thread < thread_count; ++thread) {
    if (pa_fft_init(&workers[thread].fft, (int)options->frame_size) !=
        PHASEALIGN_OK) {
      status = PHASEALIGN_E_NOMEM;
      break;
    }
    workers[thread].magnitude = malloc(bins * sizeof(double));
    workers[thread].phase = malloc(bins * sizeof(double));
    workers[thread].frame = malloc(options->frame_size * sizeof(double));
    if (!workers[thread].magnitude || !workers[thread].phase ||
        !workers[thread].frame) {
      status = PHASEALIGN_E_NOMEM;
      break;
    }
  }
  if (status != PHASEALIGN_OK) {
    for (int thread = 0; thread < thread_count; ++thread)
      pa_cache_worker_free(&workers[thread]);
    free(workers);
    return status;
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (job = 0; job < job_count; ++job) {
    size_t per_track = max_channels * global_frames;
    size_t track_index = job / per_track;
    size_t remainder = job % per_track;
    size_t channel = remainder / global_frames;
    size_t frame = remainder % global_frames;
    int thread = 0;
    float *slot;
    size_t k;

    if (channel >= (size_t)tracks[track_index].channels)
      continue;
#ifdef _OPENMP
    thread = omp_get_thread_num();
#endif
    slot = cache + job * cache_stride;
    pa_analyze_frame(tracks + track_index, (int)channel, frame, options,
                     &workers[thread].fft, window,
                     workers[thread].frame, workers[thread].magnitude,
                     workers[thread].phase);
    for (k = 0; k < bins; ++k) {
      slot[k] = (float)workers[thread].magnitude[k];
      slot[bins + k] = (float)workers[thread].phase[k];
    }
  }

  for (int thread = 0; thread < thread_count; ++thread)
    pa_cache_worker_free(&workers[thread]);
  free(workers);
  return status;
}

static void pa_cache_load(const float *cache, size_t max_channels,
                          size_t global_frames, size_t bins,
                          size_t track_index, size_t channel, size_t frame,
                          double *magnitude, double *phase)
{
  size_t cache_index =
      ((track_index * max_channels + channel) * global_frames + frame) *
      (2 * bins);
  const float *slot = cache + cache_index;
  size_t k;

  for (k = 0; k < bins; ++k) {
    magnitude[k] = slot[k];
    phase[k] = slot[bins + k];
  }
}

int phasealign_process(const phasealign_track_t *tracks, size_t track_count,
                       const phasealign_options_t *options_value,
                       phasealign_result_t *result)
{
  phasealign_options_t options_storage;
  const phasealign_options_t *options = options_value;
  pa_work_t work;
  double *magnitude = NULL;
  double *phase = NULL;
  double *reference_magnitude = NULL;
  double *reference_phase = NULL;
  double *frame_buffer = NULL;
  size_t global_frames;
  size_t total_rows = 0;
  size_t max_channels = 0;
  size_t i;
  size_t channel;
  size_t frame;
  int status = PHASEALIGN_OK;
  int unit_bypass;
  double synthesis_hop;

  memset(&work, 0, sizeof(work));

  if (!result)
    return PHASEALIGN_E_INVALID;
  memset(result, 0, sizeof(*result));
  if (!options) {
    phasealign_options_init(&options_storage);
    options = &options_storage;
  }
  if (!tracks || track_count == 0) {
    snprintf(result->error, sizeof(result->error),
             "at least one track and a result object are required");
    return PHASEALIGN_E_INVALID;
  }
  if (!isfinite(options->speed) || options->speed <= 0.0) {
    snprintf(result->error, sizeof(result->error),
             "speed must be a finite positive ratio");
    return PHASEALIGN_E_INVALID;
  }
  if (!pa_is_power_of_two(options->frame_size) ||
      options->frame_size < PA_MIN_FRAME ||
      options->frame_size > PA_MAX_FRAME) {
    snprintf(result->error, sizeof(result->error),
             "frame_size must be a power of two in [%d,%d]",
             PA_MIN_FRAME, PA_MAX_FRAME);
    return PHASEALIGN_E_INVALID;
  }
  if (options->hop_size == 0 || options->hop_size > options->frame_size) {
    snprintf(result->error, sizeof(result->error),
             "hop_size must be in [1, frame_size]");
    return PHASEALIGN_E_INVALID;
  }
  if (options->reference_track >= 0 &&
      (size_t)options->reference_track >= track_count) {
    snprintf(result->error, sizeof(result->error),
             "reference_track is out of range");
    return PHASEALIGN_E_INVALID;
  }
  if (options->mode != PHASEALIGN_LOCK &&
      options->mode != PHASEALIGN_CORRECT &&
      options->mode != PHASEALIGN_NATURAL) {
    snprintf(result->error, sizeof(result->error), "unknown alignment mode");
    return PHASEALIGN_E_INVALID;
  }

  for (i = 0; i < track_count; ++i) {
    if (tracks[i].channels <= 0 ||
        (tracks[i].frames > 0 && !tracks[i].samples)) {
      snprintf(result->error, sizeof(result->error),
               "track %zu has invalid channel or sample data", i);
      return PHASEALIGN_E_INVALID;
    }
    if ((size_t)tracks[i].channels > max_channels)
      max_channels = (size_t)tracks[i].channels;
    total_rows += (size_t)tracks[i].channels *
                  (pa_frame_count(tracks[i].frames, options->hop_size)
                       ? pa_frame_count(tracks[i].frames, options->hop_size)
                       : 1);
  }

  global_frames = 1;
  for (i = 0; i < track_count; ++i) {
    size_t frames_here = pa_frame_count(tracks[i].frames, options->hop_size);
    if (frames_here > global_frames)
      global_frames = frames_here;
  }
  total_rows = 0;
  for (i = 0; i < track_count; ++i)
    total_rows += (size_t)tracks[i].channels * global_frames;

  result->table.track_count = track_count;
  result->table.frame_count = global_frames;
  result->table.channel_count = max_channels;
  result->table.reference_track =
      pa_choose_reference(tracks, track_count, 0, options->reference_track);
  result->table.rows = calloc(total_rows, sizeof(*result->table.rows));
  result->output_frames = calloc(track_count, sizeof(*result->output_frames));
  result->outputs = calloc(track_count, sizeof(*result->outputs));
  work.row_map = calloc(track_count * global_frames * max_channels,
                        sizeof(*work.row_map));
  if (!result->table.rows || !result->output_frames || !result->outputs ||
      !work.row_map) {
    status = PHASEALIGN_E_NOMEM;
    goto failure;
  }
  for (i = 0; i < track_count * global_frames * max_channels; ++i)
    work.row_map[i] = -1;

  unit_bypass = options->bypass_unit && options->speed == 1.0;
  synthesis_hop = (double)options->hop_size / options->speed;

  for (i = 0; i < track_count; ++i) {
    size_t frame_count_here =
        pa_frame_count(tracks[i].frames, options->hop_size);
    size_t output_frames_here;

    if (unit_bypass) {
      output_frames_here = tracks[i].frames;
    } else if (frame_count_here == 0) {
      output_frames_here = 0;
    } else {
      double last_position =
          (double)(frame_count_here - 1) * synthesis_hop;
      long long rounded;
      if (last_position > (double)LLONG_MAX) {
        status = PHASEALIGN_E_RANGE;
        snprintf(result->error, sizeof(result->error),
                 "speed ratio produces an unrealistically long track");
        goto failure;
      }
      rounded = llround(last_position);
      if (rounded < 0 ||
          (unsigned long long)rounded > PA_MAX_OUTPUT_FRAMES -
                                     options->frame_size) {
        status = PHASEALIGN_E_RANGE;
        snprintf(result->error, sizeof(result->error),
                 "speed ratio exceeds the supported output range");
        goto failure;
      }
      output_frames_here = (size_t)rounded + options->frame_size;
      if (output_frames_here > PA_MAX_OUTPUT_FRAMES) {
        status = PHASEALIGN_E_RANGE;
        goto failure;
      }
    }
    result->output_frames[i] = output_frames_here;
    if (output_frames_here > 0) {
      result->outputs[i] =
          calloc(output_frames_here * (size_t)tracks[i].channels,
                sizeof(*result->outputs[i]));
      if (!result->outputs[i]) {
        status = PHASEALIGN_E_NOMEM;
        goto failure;
      }
    }
  }

  if (!unit_bypass) {
    work.positions = malloc(global_frames * sizeof(*work.positions));
    if (!work.positions) {
      status = PHASEALIGN_E_NOMEM;
      goto failure;
    }
    for (frame = 0; frame < global_frames; ++frame) {
      double position_value = (double)frame * synthesis_hop;
      long long rounded;
      size_t position;
      if (position_value > (double)LLONG_MAX) {
        status = PHASEALIGN_E_RANGE;
        goto failure;
      }
      rounded = llround(position_value);
      if (rounded < 0) {
        status = PHASEALIGN_E_RANGE;
        goto failure;
      }
      position = (size_t)rounded;
      if (frame > 0 && position < work.positions[frame - 1])
        position = work.positions[frame - 1];
      if (position > PA_MAX_OUTPUT_FRAMES - options->frame_size) {
        status = PHASEALIGN_E_RANGE;
        goto failure;
      }
      work.positions[frame] = position;
    }
  }

  status = pa_fft_init(&work.fft, (int)options->frame_size);
  if (status != PHASEALIGN_OK)
    goto failure;
  work.window = malloc(options->frame_size * sizeof(*work.window));
  work.anchor_bin = calloc(max_channels * global_frames,
                           sizeof(*work.anchor_bin));
  work.reference_aligned = calloc(max_channels * global_frames,
                                 sizeof(*work.reference_aligned));
  magnitude = malloc((options->frame_size / 2 + 1) * sizeof(*magnitude));
  phase = malloc((options->frame_size / 2 + 1) * sizeof(*phase));
  reference_magnitude =
      malloc((options->frame_size / 2 + 1) * sizeof(*reference_magnitude));
  reference_phase =
      malloc((options->frame_size / 2 + 1) * sizeof(*reference_phase));
  frame_buffer = malloc(options->frame_size * sizeof(*frame_buffer));
  if (!work.window || !work.anchor_bin || !work.reference_aligned ||
      !magnitude || !phase || !reference_magnitude || !reference_phase ||
      !frame_buffer) {
    status = PHASEALIGN_E_NOMEM;
    goto failure;
  }

  for (i = 0; i < options->frame_size; ++i)
    work.window[i] =
        0.5 * (1.0 - cos(PA_TWO_PI * (double)i /
                         (double)options->frame_size));

  {
    size_t spectrum_bins = options->frame_size / 2 + 1;
    size_t cache_count = track_count * max_channels * global_frames *
                         2 * spectrum_bins;
    work.spectrum_cache = calloc(cache_count, sizeof(*work.spectrum_cache));
    if (work.spectrum_cache != NULL &&
        pa_populate_spectrum_cache(tracks, track_count, options, work.window,
                                   global_frames, max_channels,
                                   work.spectrum_cache) != PHASEALIGN_OK) {
      free(work.spectrum_cache);
      work.spectrum_cache = NULL;
    }
  }

  for (channel = 0; channel < max_channels; ++channel) {
    int configured_reference =
        pa_choose_reference(tracks, track_count, (int)channel,
                            options->reference_track);

    for (frame = 0; frame < global_frames; ++frame) {
      int frame_reference = configured_reference;
      int reference_active;
      size_t start = frame * options->hop_size;

      reference_active =
          frame_reference >= 0 &&
          start < tracks[frame_reference].frames;
      if (!reference_active) {
        frame_reference = -1;
        for (i = 0; i < track_count; ++i) {
          if (tracks[i].channels > (int)channel &&
              start < tracks[i].frames) {
            frame_reference = (int)i;
            break;
          }
        }
      }

      if (frame_reference < 0) {
        for (i = 0; i < track_count; ++i) {
          if (tracks[i].channels <= (int)channel)
            continue;
          pa_append_row(&result->table, work.row_map, global_frames,
                        max_channels, (int)i, (int)frame, (int)channel,
                        0.0, 0.0, 0.0);
        }
        continue;
      }

      if (work.spectrum_cache != NULL) {
        pa_cache_load(work.spectrum_cache, max_channels, global_frames,
                      options->frame_size / 2 + 1,
                      (size_t)frame_reference, channel, frame,
                      reference_magnitude, reference_phase);
      } else {
        pa_analyze_frame(tracks + frame_reference, (int)channel, frame,
                         options, &work.fft, work.window, frame_buffer,
                         reference_magnitude, reference_phase);
      }
      {
        int bins = (int)options->frame_size / 2;
        int anchor = 1;
        int k;
        double best = -1.0;
        for (k = 0; k <= bins; ++k) {
          if (reference_magnitude[k] > best) {
            best = reference_magnitude[k];
            anchor = k;
          }
        }
        work.anchor_bin[channel * global_frames + frame] = anchor;
        pa_append_row(&result->table, work.row_map, global_frames,
                      max_channels, frame_reference, (int)frame,
                      (int)channel, reference_phase[anchor],
                      reference_phase[anchor], reference_magnitude[anchor]);
      }

      for (i = 0; i < track_count; ++i) {
        int anchor;
        if ((int)i == frame_reference ||
            tracks[i].channels <= (int)channel)
          continue;
        if (work.spectrum_cache != NULL) {
          pa_cache_load(work.spectrum_cache, max_channels, global_frames,
                        options->frame_size / 2 + 1, (size_t)i, channel,
                        frame, magnitude, phase);
        } else {
          pa_analyze_frame(tracks + i, (int)channel, frame, options,
                           &work.fft, work.window, frame_buffer, magnitude,
                           phase);
        }
        anchor = work.anchor_bin[channel * global_frames + frame];
        pa_append_row(&result->table, work.row_map, global_frames,
                      max_channels, (int)i, (int)frame, (int)channel,
                      phase[anchor], reference_phase[anchor],
                      magnitude[anchor]);
      }
    }
  }

  pa_compute_before_metrics(&result->table, &result->metrics);

  if (unit_bypass) {
    result->unit_bypass = 1;
    for (i = 0; i < track_count; ++i) {
      size_t sample_count = tracks[i].frames *
                            (size_t)tracks[i].channels;
      if (sample_count && result->outputs[i])
        memcpy(result->outputs[i], tracks[i].samples,
               sample_count * sizeof(*result->outputs[i]));
    }
    for (i = 0; i < result->table.row_count; ++i)
      result->table.rows[i].aligned_phase = result->table.rows[i].phase;
    result->metrics.after_mae = result->metrics.before_mae;
    result->metrics.after_rmse = result->metrics.before_rmse;
    result->metrics.after_max = result->metrics.before_max;
    result->metrics.phase_improvement_db = 0.0;
    pa_build_mix_and_waveform(tracks, track_count, result);
    free(magnitude);
    free(phase);
    free(reference_magnitude);
    free(reference_phase);
    free(frame_buffer);
    pa_work_free(&work);
    return PHASEALIGN_OK;
  }

  status = pa_synthesize_all(tracks, track_count, options, work.window,
                             global_frames, max_channels, work.positions,
                             work.anchor_bin, work.row_map,
                             work.reference_aligned,
                             work.spectrum_cache, result);
  if (status != PHASEALIGN_OK)
    goto failure;
  goto after_synthesis;

  for (channel = 0; channel < max_channels; ++channel) {
    int configured_reference =
        pa_choose_reference(tracks, track_count, (int)channel,
                            options->reference_track);
    double *common_phase = calloc(options->frame_size / 2 + 1,
                                  sizeof(*common_phase));
    double *reference_previous = calloc(options->frame_size / 2 + 1,
                                        sizeof(*reference_previous));
    double **ola = calloc(track_count, sizeof(*ola));
    double **weight = calloc(track_count, sizeof(*weight));
    double **previous_phase = calloc(track_count, sizeof(*previous_phase));
    double **synthesis_phase = calloc(track_count, sizeof(*synthesis_phase));
    double **alignment_offset = calloc(track_count, sizeof(*alignment_offset));
    double **last_correction = calloc(track_count, sizeof(*last_correction));
    int *active = calloc(track_count, sizeof(*active));
    size_t active_count = 0;
    int common_valid = 0;

    if (!common_phase || !reference_previous || !ola || !weight ||
        !previous_phase || !synthesis_phase || !alignment_offset ||
        !last_correction || !active) {
      status = PHASEALIGN_E_NOMEM;
      goto synthesis_failure;
    }

    for (i = 0; i < track_count; ++i) {
      size_t bins = options->frame_size / 2 + 1;
      if (tracks[i].channels <= (int)channel ||
          pa_frame_count(tracks[i].frames, options->hop_size) == 0)
        continue;
      active[active_count++] = (int)i;
      ola[i] = calloc(result->output_frames[i], sizeof(*ola[i]));
      weight[i] = calloc(result->output_frames[i], sizeof(*weight[i]));
      previous_phase[i] = calloc(bins, sizeof(*previous_phase[i]));
      synthesis_phase[i] = calloc(bins, sizeof(*synthesis_phase[i]));
      alignment_offset[i] = calloc(bins, sizeof(*alignment_offset[i]));
      last_correction[i] = calloc(bins, sizeof(*last_correction[i]));
      if (!ola[i] || !weight[i] || !previous_phase[i] ||
          !synthesis_phase[i] || !alignment_offset[i] ||
          !last_correction[i]) {
        status = PHASEALIGN_E_NOMEM;
        goto synthesis_failure;
      }
    }

    for (frame = 0; frame < global_frames; ++frame) {
      size_t start = frame * options->hop_size;
      int frame_reference = configured_reference;
      int reference_active =
          frame_reference >= 0 && start < tracks[frame_reference].frames;

      if (!reference_active) {
        frame_reference = -1;
        for (i = 0; i < track_count; ++i) {
          if (tracks[i].channels > (int)channel &&
              start < tracks[i].frames) {
            frame_reference = (int)i;
            break;
          }
        }
      }

      if (frame_reference >= 0 && reference_active) {
        int bins = (int)options->frame_size / 2;
        int k;
        int anchor = work.anchor_bin[channel * global_frames + frame];
        pa_analyze_frame(tracks + frame_reference, (int)channel, frame,
                         options, &work.fft, work.window, frame_buffer,
                         magnitude, phase);
        if (frame == 0) {
          for (k = 0; k <= bins; ++k) {
            common_phase[k] = phase[k];
            reference_previous[k] = phase[k];
          }
        } else {
          for (k = 0; k <= bins; ++k) {
            double omega = PA_TWO_PI * (double)k /
                           (double)options->frame_size;
            double expected = omega * (double)options->hop_size;
            double delta = phasealign_wrap_pi(
                phase[k] - reference_previous[k] - expected);
            double instantaneous =
                omega + delta / (double)options->hop_size;
            common_phase[k] += instantaneous * synthesis_hop;
            reference_previous[k] = phase[k];
          }
        }
        common_valid = 1;
        work.reference_aligned[channel * global_frames + frame] =
            phasealign_wrap_pi(common_phase[anchor]);
      }

      for (size_t active_index = 0; active_index < active_count;
           ++active_index) {
        int track_index = active[active_index];
        size_t frame_count_here =
            pa_frame_count(tracks[track_index].frames, options->hop_size);
        int bins = (int)options->frame_size / 2;
        int k;
        int anchor;
        const phasealign_row_t *row;
        size_t row_index;
        double *output_phase;

        if (frame >= frame_count_here)
          continue;

        pa_analyze_frame(tracks + track_index, (int)channel, frame, options,
                         &work.fft, work.window, frame_buffer, magnitude,
                         phase);
        anchor = work.anchor_bin[channel * global_frames + frame];

        if (frame == 0) {
          for (k = 0; k <= bins; ++k) {
            synthesis_phase[track_index][k] = phase[k];
            previous_phase[track_index][k] = phase[k];
          }
        } else {
          for (k = 0; k <= bins; ++k) {
            double omega = PA_TWO_PI * (double)k /
                           (double)options->frame_size;
            double expected = omega * (double)options->hop_size;
            double delta = phasealign_wrap_pi(
                phase[k] - previous_phase[track_index][k] - expected);
            double instantaneous =
                omega + delta / (double)options->hop_size;
            synthesis_phase[track_index][k] +=
                instantaneous * synthesis_hop;
            previous_phase[track_index][k] = phase[k];
          }
        }

        row_index = work.row_map[
            ((size_t)track_index * global_frames + frame) * max_channels +
            channel];
        row = row_index < result->table.row_count
                  ? &result->table.rows[row_index]
                  : NULL;

        if (options->mode == PHASEALIGN_NATURAL || !common_valid)
          output_phase = synthesis_phase[track_index];
        else if (options->mode == PHASEALIGN_CORRECT && row) {
          double target = row->correction;
          if (frame == 0)
            alignment_offset[track_index][0] = target;
          else {
            double previous_target = last_correction[track_index][0];
            alignment_offset[track_index][0] +=
                phasealign_wrap_pi(target - previous_target);
          }
          last_correction[track_index][0] = target;
          for (k = 0; k <= bins; ++k)
            synthesis_phase[track_index][k] +=
                alignment_offset[track_index][0] -
                (frame == 0 ? 0.0 : 0.0);
          output_phase = synthesis_phase[track_index];
        } else
          output_phase = common_phase;

        pa_spectrum_pack(&work.fft, magnitude, output_phase);
        {
          size_t position = work.positions[frame];
          size_t n;
          for (n = 0; n < options->frame_size; ++n) {
            size_t output_index = position + n;
            double window_value = work.window[n];
            ola[track_index][output_index] +=
                work.fft.data[n] * window_value;
            weight[track_index][output_index] +=
                window_value * window_value;
          }
        }
        if (row)
          result->table.rows[row_index].aligned_phase =
              phasealign_wrap_pi(output_phase[anchor]);
      }
    }

    for (i = 0; i < track_count; ++i) {
      size_t output_count = result->output_frames[i];
      size_t n;
      if (!ola[i])
        continue;
      for (n = 0; n < output_count; ++n) {
        double normalization = weight[i][n];
        double value = normalization > 1e-12
                           ? ola[i][n] / normalization
                           : 0.0;
        result->outputs[i][n * tracks[i].channels + channel] = value;
      }
    }

synthesis_failure:
    for (i = 0; i < track_count; ++i) {
      free(ola[i]);
      free(weight[i]);
      free(previous_phase[i]);
      free(synthesis_phase[i]);
      free(alignment_offset[i]);
      free(last_correction[i]);
    }
    free(ola);
    free(weight);
    free(previous_phase);
    free(synthesis_phase);
    free(alignment_offset);
    free(last_correction);
    free(active);
    free(common_phase);
    free(reference_previous);
    if (status != PHASEALIGN_OK)
      goto failure;
  }

  pa_compute_after_metrics(&result->table, work.reference_aligned,
                           global_frames, &result->metrics);
after_synthesis:
  pa_compute_after_metrics(&result->table, work.reference_aligned,
                           global_frames, &result->metrics);
  pa_build_mix_and_waveform(tracks, track_count, result);

  free(magnitude);
  free(phase);
  free(reference_magnitude);
  free(reference_phase);
  free(frame_buffer);
  pa_work_free(&work);
  return PHASEALIGN_OK;

failure:
  free(magnitude);
  free(phase);
  free(reference_magnitude);
  free(reference_phase);
  free(frame_buffer);
  pa_work_free(&work);
  phasealign_result_clear(result);
  if (status == PHASEALIGN_OK)
    status = PHASEALIGN_E_NOMEM;
  return status;
}

void phasealign_result_clear(phasealign_result_t *result)
{
  char error[sizeof(result->error)];
  size_t i;

  if (!result)
    return;
  memcpy(error, result->error, sizeof(error));
  free(result->table.rows);
  if (result->outputs) {
    for (i = 0; i < result->table.track_count; ++i)
      free(result->outputs[i]);
    free(result->outputs);
  }
  free(result->output_frames);
  free(result->mix);
  memset(result, 0, sizeof(*result));
  memcpy(result->error, error, sizeof(error));
}

int phasealign_table_write_csv(const phasealign_table_t *table,
                               const char *path)
{
  FILE *file;
  size_t i;

  if (!table || !path)
    return PHASEALIGN_E_INVALID;
  file = fopen(path, "w");
  if (!file)
    return PHASEALIGN_E_IO;
  if (fprintf(file,
              "track,frame,phase,reference_phase,channel,correction,"
              "magnitude,aligned_phase\n") < 0) {
    fclose(file);
    return PHASEALIGN_E_IO;
  }
  for (i = 0; i < table->row_count; ++i) {
    const phasealign_row_t *row = &table->rows[i];
    if (fprintf(file,
                "%d,%d,%.12f,%.12f,%d,%.12f,%.12f,%.12f\n",
                row->track, row->frame, row->phase,
                row->reference_phase, row->channel, row->correction,
                row->magnitude, row->aligned_phase) < 0) {
      fclose(file);
      return PHASEALIGN_E_IO;
    }
  }
  if (fclose(file) != 0)
    return PHASEALIGN_E_IO;
  return PHASEALIGN_OK;
}

typedef struct {
  pa_fft_t fft;
  double *magnitude;
  double *phase;
  double *frame;
  double *weight;
  double *previous;
  double *synthesis;
  double *offset;
  double *last_correction;
  double *common;
} pa_synth_context_t;

static int pa_synth_context_init(pa_synth_context_t *context, int frame_size,
                                 size_t bins, size_t output_frames)
{
  int status = pa_fft_init(&context->fft, frame_size);
  if (status != PHASEALIGN_OK)
    return status;
  context->magnitude = malloc(bins * sizeof(*context->magnitude));
  context->phase = malloc(bins * sizeof(*context->phase));
  context->frame = malloc((size_t)frame_size * sizeof(*context->frame));
  context->weight = calloc(output_frames ? output_frames : 1,
                           sizeof(*context->weight));
  context->previous = calloc(bins, sizeof(*context->previous));
  context->synthesis = calloc(bins, sizeof(*context->synthesis));
  context->offset = calloc(bins, sizeof(*context->offset));
  context->last_correction = calloc(bins, sizeof(*context->last_correction));
  context->common = calloc(bins, sizeof(*context->common));
  if (!context->magnitude || !context->phase || !context->frame ||
      !context->weight || !context->previous || !context->synthesis ||
      !context->offset || !context->last_correction || !context->common)
    return PHASEALIGN_E_NOMEM;
  return PHASEALIGN_OK;
}

static void pa_synth_context_free(pa_synth_context_t *context)
{
  pa_fft_free(&context->fft);
  free(context->magnitude);
  free(context->phase);
  free(context->frame);
  free(context->weight);
  free(context->previous);
  free(context->synthesis);
  free(context->offset);
  free(context->last_correction);
  free(context->common);
  memset(context, 0, sizeof(*context));
}

static void pa_update_phase_vocoder(pa_synth_context_t *context,
                                   const phasealign_options_t *options,
                                   size_t bins, size_t frame)
{
  int k;
  double hop = (double)options->hop_size;
  double synthesis_hop = hop / options->speed;

  if (frame == 0) {
    memcpy(context->synthesis, context->phase,
           bins * sizeof(*context->synthesis));
    memcpy(context->previous, context->phase,
           bins * sizeof(*context->previous));
    return;
  }
  for (k = 0; k < (int)bins; ++k) {
    double omega = PA_TWO_PI * (double)k /
                   (double)options->frame_size;
    double expected = omega * hop;
    double delta = phasealign_wrap_pi(
        context->phase[k] - context->previous[k] - expected);
    double instantaneous = omega + delta / hop;
    context->synthesis[k] += instantaneous * synthesis_hop;
    context->previous[k] = context->phase[k];
  }
}

static int pa_synth_one_track(
    const phasealign_track_t *track, int channel,
    const phasealign_options_t *options, const double *window,
    size_t global_frames, const size_t *positions, const int *anchor_bin,
    int track_index, int common_reference, int use_common,
    const double *common_phases, double *common_output, int *row_map,
    phasealign_table_t *table, phasealign_result_t *result,
    double *reference_aligned, const float *spectrum_cache)
{
  pa_synth_context_t context;
  size_t bins = (size_t)options->frame_size / 2 + 1;
  size_t frame_count_here =
      pa_frame_count(track->frames, options->hop_size);
  size_t output_frames = result->output_frames[track_index];
  size_t stride = (size_t)track->channels;
  double *destination;
  size_t frame;
  size_t n;
  int status;

  if (output_frames == 0 || !result->outputs[track_index])
    return PHASEALIGN_OK;
  destination = result->outputs[track_index] + (size_t)channel;
  memset(&context, 0, sizeof(context));
  status = pa_synth_context_init(&context, (int)options->frame_size, bins,
                                 output_frames);
  if (status != PHASEALIGN_OK) {
    pa_synth_context_free(&context);
    return status;
  }

  for (frame = 0; frame < global_frames && frame < frame_count_here;
       ++frame) {
    int anchor = anchor_bin[(size_t)channel * global_frames + frame];
    const double *output_phase;
    size_t map_index =
        ((size_t)track_index * global_frames + frame) *
            table->channel_count + (size_t)channel;
    int row_index = row_map ? row_map[map_index] : -1;
    phasealign_row_t *row =
        row_index >= 0 && (size_t)row_index < table->row_count
            ? &table->rows[row_index]
            : NULL;

    if (spectrum_cache != NULL) {
      pa_cache_load(spectrum_cache, table->channel_count, global_frames,
                    bins, (size_t)track_index, (size_t)channel, frame,
                    context.magnitude, context.phase);
    } else {
      pa_analyze_frame(track, channel, frame, options, &context.fft, window,
                       context.frame, context.magnitude, context.phase);
    }

    if (options->mode == PHASEALIGN_LOCK) {
      if (common_reference) {
        pa_update_phase_vocoder(&context, options, bins, frame);
        output_phase = context.synthesis;
        if (common_output) {
          size_t k;
          for (k = 0; k < bins; ++k)
            common_output[frame * bins + k] =
                context.synthesis[k];
        }
        if (reference_aligned)
          reference_aligned[(size_t)channel * global_frames + frame] =
              phasealign_wrap_pi(context.synthesis[anchor]);
      } else if (use_common && common_phases) {
        output_phase = common_phases + frame * bins;
      } else {
        pa_update_phase_vocoder(&context, options, bins, frame);
        output_phase = context.synthesis;
      }
    } else {
      pa_update_phase_vocoder(&context, options, bins, frame);
      output_phase = context.synthesis;
      if (options->mode == PHASEALIGN_CORRECT && row) {
        if (frame == 0)
          context.offset[0] = row->correction;
        else
          context.offset[0] += phasealign_wrap_pi(
              row->correction - context.last_correction[0]);
        context.last_correction[0] = row->correction;
        {
          size_t k;
          for (k = 0; k < bins; ++k)
            context.synthesis[k] += context.offset[0];
        }
        output_phase = context.synthesis;
      }
    }

    pa_spectrum_pack(&context.fft, context.magnitude, output_phase);
    {
      size_t position = positions[frame];
      for (n = 0; n < options->frame_size; ++n) {
        size_t output_index = (position + n) * stride;
        double window_value = window[n];
        destination[output_index] +=
            context.fft.data[n] * window_value;
        context.weight[position + n] +=
            window_value * window_value;
      }
    }
    if (row)
      row->aligned_phase =
          phasealign_wrap_pi(output_phase[anchor]);
  }

  for (n = 0; n < output_frames; ++n) {
    double normalization = context.weight[n];
    destination[n * stride] =
        normalization > 1e-12
            ? destination[n * stride] / normalization
            : 0.0;
  }
  pa_synth_context_free(&context);
  return PHASEALIGN_OK;
}

static int pa_synthesize_all(
    const phasealign_track_t *tracks, size_t track_count,
    const phasealign_options_t *options, const double *window,
    size_t global_frames, size_t max_channels, const size_t *positions,
    const int *anchor_bin, int *row_map, double *reference_aligned,
    const float *spectrum_cache, phasealign_result_t *result)
{
  size_t channel;
  size_t bins = (size_t)options->frame_size / 2 + 1;

  for (channel = 0; channel < max_channels; ++channel) {
    int *active = malloc(track_count * sizeof(*active));
    int configured_reference =
        pa_choose_reference(tracks, track_count, (int)channel,
                            options->reference_track);
    int reference = configured_reference;
    int active_count = 0;
    int channel_status = PHASEALIGN_OK;
    int ai;
    double *common_phases = NULL;

    if (!active)
      return PHASEALIGN_E_NOMEM;
    for (size_t i = 0; i < track_count; ++i) {
      if (tracks[i].channels > (int)channel &&
          pa_frame_count(tracks[i].frames, options->hop_size) > 0)
        active[active_count++] = (int)i;
    }
    if (active_count == 0) {
      free(active);
      continue;
    }
    if (reference < 0 || tracks[reference].channels <= (int)channel ||
        pa_frame_count(tracks[reference].frames, options->hop_size) == 0)
      reference = active[0];

    if (options->mode == PHASEALIGN_LOCK) {
      common_phases = calloc(global_frames * bins,
                             sizeof(*common_phases));
      if (!common_phases) {
        free(active);
        return PHASEALIGN_E_NOMEM;
      }
      channel_status = pa_synth_one_track(
          tracks + reference, (int)channel, options, window, global_frames,
          positions, anchor_bin, reference, 1, 0, NULL, common_phases,
          row_map, &result->table, result, reference_aligned,
          spectrum_cache);
      if (channel_status != PHASEALIGN_OK) {
        free(common_phases);
        free(active);
        return channel_status;
      }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
      for (ai = 0; ai < active_count; ++ai) {
        int track_index = active[ai];
        int local_status;
        if (track_index == reference)
          continue;
        local_status = pa_synth_one_track(
            tracks + track_index, (int)channel, options, window,
            global_frames, positions, anchor_bin, track_index, 0, 1,
            common_phases, NULL, row_map, &result->table, result,
            reference_aligned, spectrum_cache);
        if (local_status != PHASEALIGN_OK) {
#ifdef _OPENMP
#pragma omp critical
#endif
          channel_status = local_status;
        }
      }
      free(common_phases);
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
      for (ai = 0; ai < active_count; ++ai) {
        int track_index = active[ai];
        int local_status = pa_synth_one_track(
            tracks + track_index, (int)channel, options, window,
            global_frames, positions, anchor_bin, track_index, 0, 0,
            NULL, NULL, row_map, &result->table, result,
            reference_aligned, spectrum_cache);
        if (local_status != PHASEALIGN_OK) {
#ifdef _OPENMP
#pragma omp critical
#endif
          channel_status = local_status;
        }
      }
    }
    free(active);
    if (channel_status != PHASEALIGN_OK)
      return channel_status;
  }
  return PHASEALIGN_OK;
}

int phasealign_metrics_write_json(const phasealign_metrics_t *metrics,
                                  const char *path)
{
  FILE *file;

  if (!metrics || !path)
    return PHASEALIGN_E_INVALID;
  file = fopen(path, "w");
  if (!file)
    return PHASEALIGN_E_IO;
  fprintf(file,
          "{\n"
          "  \"active_rows\": %zu,\n"
          "  \"before\": {\"mae_rad\": %.12f, \"rmse_rad\": %.12f, "
          "\"max_rad\": %.12f, \"bias_rad\": %.12f},\n"
          "  \"after\": {\"mae_rad\": %.12f, \"rmse_rad\": %.12f, "
          "\"max_rad\": %.12f},\n"
          "  \"phase_improvement_db\": %.6f,\n"
          "  \"comb_phase_risk\": %.12f,\n"
          "  \"waveform_correlation\": %.12f,\n"
          "  \"waveform_rms\": %.12f\n"
          "}\n",
          metrics->active_rows, metrics->before_mae, metrics->before_rmse,
          metrics->before_max, metrics->before_bias, metrics->after_mae,
          metrics->after_rmse, metrics->after_max,
          metrics->phase_improvement_db, metrics->comb_phase_risk,
          metrics->waveform_correlation, metrics->waveform_rms);
  if (fclose(file) != 0)
    return PHASEALIGN_E_IO;
  return PHASEALIGN_OK;
}
