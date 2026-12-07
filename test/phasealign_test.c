#define _GNU_SOURCE

#include "phasealign.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static size_t check_count;
static size_t failure_count;

#define CHECK(condition, ...) do { \
  ++check_count; \
  if (!(condition)) { \
    ++failure_count; \
    printf("FAIL %s:%d: ", __FILE__, __LINE__); \
    printf(__VA_ARGS__); \
    printf("\n"); \
  } \
} while (0)

static double monotonic_seconds(void)
{
  struct timespec now;
  clock_gettime(CLOCK_MONOTONIC, &now);
  return (double)now.tv_sec + (double)now.tv_nsec / 1.0e9;
}

static double *make_sine_track(size_t frames, double rate, double frequency,
                              double phase, double gain)
{
  double *samples = malloc(frames * sizeof(*samples));
  size_t i;

  if (!samples)
    return NULL;
  for (i = 0; i < frames; ++i) {
    double time = (double)i / rate;
    samples[i] = gain * sin(2.0 * M_PI * frequency * time + phase);
  }
  return samples;
}

static void set_track(phasealign_track_t *track, int id, double *samples,
                     size_t frames)
{
  memset(track, 0, sizeof(*track));
  track->track_id = id;
  track->channels = 1;
  track->samples = samples;
  track->frames = frames;
  track->name = NULL;
}

static int run_process(phasealign_track_t *tracks, size_t count,
                       phasealign_options_t *options,
                       phasealign_result_t *result)
{
  memset(result, 0, sizeof(*result));
  return phasealign_process(tracks, count, options, result);
}

static void test_option_validation(void)
{
  phasealign_options_t options;
  phasealign_result_t result;
  phasealign_track_t track;
  double *samples = make_sine_track(1024, 44100.0, 440.0, 0.0, 0.5);

  phasealign_options_init(&options);
  CHECK(options.speed == 1.0, "default speed is one");
  CHECK(options.frame_size == 1024, "default frame size");
  CHECK(options.hop_size == 512, "default hop");
  CHECK(options.mode == PHASEALIGN_LOCK, "default lock mode");
  CHECK(options.bypass_unit == 1, "unit bypass enabled");

  CHECK(phasealign_process(NULL, 0, &options, &result) ==
        PHASEALIGN_E_INVALID, "empty track list rejected");
  CHECK(phasealign_process(NULL, 0, &options, NULL) ==
        PHASEALIGN_E_INVALID, "null result rejected without dereference");

  set_track(&track, 0, samples, 1024);
  options.speed = 0.0;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "zero speed rejected");
  options.speed = -1.0;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "negative speed rejected");
  options.speed = NAN;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "NaN speed rejected");

  phasealign_options_init(&options);
  options.frame_size = 1000;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "non-power-of-two frame rejected");
  phasealign_options_init(&options);
  options.frame_size = 8;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "too-small frame rejected");
  phasealign_options_init(&options);
  options.hop_size = 2048;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "hop larger than frame rejected");
  phasealign_options_init(&options);
  options.reference_track = 3;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "reference out of range rejected");
  phasealign_options_init(&options);
  options.mode = (phasealign_mode_t)99;
  CHECK(run_process(&track, 1, &options, &result) ==
        PHASEALIGN_E_INVALID, "unknown mode rejected");

  free(samples);
}

static void test_unit_ratio_bypass(void)
{
  enum { track_count = 2, frames = 8192 };
  phasealign_track_t tracks[track_count];
  phasealign_options_t options;
  phasealign_result_t result;
  double *first = make_sine_track(frames, 44100.0, 440.0, 0.0, 0.8);
  double *second = make_sine_track(frames, 44100.0, 440.0, 0.35, 0.8);
  size_t sample_count = frames;
  size_t i;
  char path[256];
  FILE *file;

  CHECK(first && second, "unit fixture allocation");
  set_track(&tracks[0], 0, first, frames);
  set_track(&tracks[1], 1, second, frames);
  phasealign_options_init(&options);
  options.sample_rate = 44100.0;
  options.speed = 1.0;

  CHECK(run_process(tracks, track_count, &options, &result) ==
        PHASEALIGN_OK, "ratio one processes");
  CHECK(result.unit_bypass == 1, "ratio one uses exact bypass");
  CHECK(result.table.row_count == (size_t)track_count *
        ((frames - 1) / options.hop_size + 1),
        "ratio one table has track-frame rows");
  CHECK(result.output_frames[0] == frames &&
        result.output_frames[1] == frames,
        "ratio one preserves frame counts");
  CHECK(result.outputs[0] != NULL && result.outputs[1] != NULL,
        "ratio one allocates outputs");
  if (result.outputs[0] && result.outputs[1]) {
    int exact_first = 1;
    int exact_second = 1;
    for (i = 0; i < sample_count; ++i) {
      if (result.outputs[0][i] != first[i])
        exact_first = 0;
      if (result.outputs[1][i] != second[i])
        exact_second = 0;
    }
    CHECK(exact_first, "ratio one returns first track bit-for-bit");
    CHECK(exact_second, "ratio one returns second track bit-for-bit");
  }
  CHECK(result.metrics.phase_improvement_db == 0.0,
        "ratio one reports zero alignment improvement");
  CHECK(result.table.rows[0].track == 0 &&
        result.table.rows[0].frame == 0 &&
        isfinite(result.table.rows[0].phase) &&
        isfinite(result.table.rows[0].reference_phase),
        "table row contains track-frame-phase-reference fields");

  snprintf(path, sizeof(path), "/tmp/phasealign-test-%d.csv", getpid());
  CHECK(phasealign_table_write_csv(&result.table, path) ==
        PHASEALIGN_OK, "CSV table write");
  file = fopen(path, "rb");
  CHECK(file != NULL, "CSV table exists");
  if (file) {
    char line[256];
    CHECK(fgets(line, sizeof(line), file) != NULL, "CSV header readable");
    CHECK(strstr(line, "track,frame,phase,reference_phase") != NULL,
          "CSV header names required columns");
    fclose(file);
    unlink(path);
  }

  phasealign_result_clear(&result);
  free(first);
  free(second);
}

static void test_locked_nonunit_alignment(void)
{
  enum { track_count = 3, frames = 8192 };
  phasealign_track_t tracks[track_count];
  phasealign_options_t options;
  phasealign_result_t result;
  double *samples[track_count];
  const double phases[track_count] = {0.0, 0.35, -0.1};
  size_t track;

  for (track = 0; track < track_count; ++track) {
    samples[track] = make_sine_track(frames, 44100.0, 440.0,
                                     phases[track], 0.8);
    CHECK(samples[track] != NULL, "locked fixture allocation");
    set_track(&tracks[track], (int)track, samples[track], frames);
  }

  phasealign_options_init(&options);
  options.sample_rate = 44100.0;
  options.speed = 1.25;
  options.frame_size = 1024;
  options.hop_size = 512;
  options.mode = PHASEALIGN_LOCK;

  CHECK(run_process(tracks, track_count, &options, &result) ==
        PHASEALIGN_OK, "locked 1.25 process");
  CHECK(result.table.row_count ==
        (size_t)track_count * ((frames - 1) / options.hop_size + 1),
        "locked table row count");
  CHECK(result.metrics.before_rmse > 0.1,
        "pre-alignment phase difference is measured");
  CHECK(result.metrics.after_rmse < 1.0e-8,
        "post-alignment RMSE is at numerical zero: %.3e",
        result.metrics.after_rmse);
  CHECK(result.metrics.after_max < 1.0e-7,
        "post-alignment max phase error is tiny: %.3e",
        result.metrics.after_max);
  CHECK(result.metrics.phase_improvement_db > 100.0,
        "phase improvement is large: %.1f dB",
        result.metrics.phase_improvement_db);
  CHECK(result.metrics.comb_phase_risk >= 0.0 &&
        result.metrics.comb_phase_risk <= 1.0,
        "comb risk is bounded");
  CHECK(result.metrics.waveform_correlation > 0.9,
        "aligned waveforms remain correlated: %.6f",
        result.metrics.waveform_correlation);

  for (track = 0; track < track_count; ++track) {
    int finite = 1;
    size_t frame;
    CHECK(result.output_frames[track] > 0, "locked output exists");
    for (frame = 0; frame < result.output_frames[track]; ++frame) {
      double value = result.outputs[track][frame];
      if (!isfinite(value))
        finite = 0;
    }
    CHECK(finite, "locked output samples are finite");
  }

  phasealign_result_clear(&result);

  phasealign_options_init(&options);
  options.speed = 1.25;
  options.mode = PHASEALIGN_CORRECT;
  for (track = 0; track < track_count; ++track)
    set_track(&tracks[track], (int)track, samples[track], frames);
  CHECK(run_process(tracks, track_count, &options, &result) ==
        PHASEALIGN_OK, "correct mode runs");
  phasealign_result_clear(&result);

  phasealign_options_init(&options);
  options.speed = 1.25;
  options.mode = PHASEALIGN_NATURAL;
  for (track = 0; track < track_count; ++track)
    set_track(&tracks[track], (int)track, samples[track], frames);
  CHECK(run_process(tracks, track_count, &options, &result) ==
        PHASEALIGN_OK, "natural mode runs");
  phasealign_result_clear(&result);
  for (track = 0; track < track_count; ++track)
    free(samples[track]);
}

static void test_empty_tracks(void)
{
  phasealign_track_t tracks[2];
  phasealign_options_t options;
  phasealign_result_t result;
  double *full = make_sine_track(4096, 44100.0, 330.0, 0.2, 0.7);
  size_t row;

  CHECK(full != NULL, "empty-track full fixture");
  set_track(&tracks[0], 0, full, 4096);
  set_track(&tracks[1], 1, NULL, 0);
  phasealign_options_init(&options);
  options.speed = 1.25;

  CHECK(run_process(tracks, 2, &options, &result) == PHASEALIGN_OK,
        "full plus empty track succeeds");
  CHECK(result.table.track_count == 2, "table knows both tracks");
  CHECK(result.table.row_count == 2 *
        ((4096 - 1) / options.hop_size + 1),
        "empty track still receives shared-grid rows");
  CHECK(result.output_frames[1] == 0 && result.outputs[1] == NULL,
        "empty track has no synthesized samples");
  CHECK(result.metrics.active_rows > 0, "only active rows measured");
  for (row = 0; row < result.table.row_count; ++row) {
    CHECK(isfinite(result.table.rows[row].phase) &&
          isfinite(result.table.rows[row].reference_phase),
          "empty-track table phases are finite");
  }
  phasealign_result_clear(&result);
  free(full);

  set_track(&tracks[0], 0, NULL, 0);
  CHECK(run_process(tracks, 1, &options, &result) == PHASEALIGN_OK,
        "only-empty track succeeds");
  CHECK(result.table.row_count == 1, "only-empty table has one audit row");
  CHECK(result.output_frames[0] == 0 && result.outputs[0] == NULL,
        "only-empty output is empty");
  CHECK(result.metrics.active_rows == 0, "only-empty has no active rows");
  phasealign_result_clear(&result);
}

static void test_different_lengths(void)
{
  enum { track_count = 3 };
  const size_t lengths[track_count] = {11025, 22050, 44100};
  const double phases[track_count] = {0.05, 0.2, 0.4};
  phasealign_track_t tracks[track_count];
  phasealign_options_t options;
  phasealign_result_t result;
  double *samples[track_count];
  size_t track;

  for (track = 0; track < track_count; ++track) {
    samples[track] = make_sine_track(lengths[track], 44100.0, 392.0,
                                     phases[track], 0.75);
    CHECK(samples[track] != NULL, "length fixture allocation");
    set_track(&tracks[track], (int)track, samples[track], lengths[track]);
  }

  phasealign_options_init(&options);
  options.sample_rate = 44100.0;
  options.speed = 1.25;
  options.frame_size = 1024;
  options.hop_size = 512;

  CHECK(run_process(tracks, track_count, &options, &result) ==
        PHASEALIGN_OK, "different lengths process");
  CHECK(result.table.frame_count == 87, "shared frame grid has 87 frames");
  CHECK(result.table.row_count == 261, "three tracks x 87 frames = 261 rows");
  CHECK(result.output_frames[0] == 9626,
        "short track output frames: %zu", result.output_frames[0]);
  CHECK(result.output_frames[1] == 18637,
        "medium track output frames: %zu", result.output_frames[1]);
  CHECK(result.output_frames[2] == 36250,
        "long track output frames: %zu", result.output_frames[2]);
  CHECK(result.mix_frames == 36250, "mix padded to longest output");
  for (track = 0; track < track_count; ++track) {
    int finite = 1;
    size_t frame;
    for (frame = 0; frame < result.output_frames[track]; ++frame)
      if (!isfinite(result.outputs[track][frame]))
        finite = 0;
    CHECK(finite, "different-length output samples are finite");
  }

  phasealign_result_clear(&result);
  for (track = 0; track < track_count; ++track)
    free(samples[track]);
}

static void test_extreme_speeds(void)
{
  enum { frames = 4096 };
  phasealign_track_t track;
  phasealign_options_t options;
  phasealign_result_t result;
  double *samples = make_sine_track(frames, 44100.0, 440.0, 0.1, 0.8);
  const double speeds[] = {100.0, 0.01, 100000.0};
  const size_t expected_frames[] = {296, 403456, 256};
  size_t index;

  CHECK(samples != NULL, "extreme fixture allocation");
  set_track(&track, 0, samples, frames);
  phasealign_options_init(&options);
  options.frame_size = 256;
  options.hop_size = 64;

  for (index = 0; index < 3; ++index) {
    options.speed = speeds[index];
    CHECK(run_process(&track, 1, &options, &result) == PHASEALIGN_OK,
          "extreme speed %g succeeds", speeds[index]);
    CHECK(result.output_frames[0] == expected_frames[index],
          "speed %g gives %zu frames, got %zu",
          speeds[index], expected_frames[index], result.output_frames[0]);
    CHECK(result.outputs[0] != NULL, "extreme speed output allocated");
    if (result.outputs[0]) {
      size_t frame;
      int finite = 1;
      for (frame = 0; frame < result.output_frames[0]; ++frame) {
        if (!isfinite(result.outputs[0][frame])) {
          finite = 0;
          break;
        }
      }
      CHECK(finite, "extreme speed output is finite");
    }
    phasealign_result_clear(&result);
  }

  free(samples);
}

static void test_performance_ten_minutes_four_tracks(void)
{
  enum { track_count = 4, rate = 44100, minutes = 10 };
  const size_t frames = (size_t)rate * 60 * minutes;
  phasealign_track_t tracks[track_count];
  phasealign_options_t options;
  phasealign_result_t result;
  double *samples = make_sine_track(frames, (double)rate, 440.0, 0.0, 0.7);
  double started, elapsed;
  int status;
  size_t track;

  CHECK(samples != NULL, "performance fixture allocation");
  for (track = 0; track < track_count; ++track)
    set_track(&tracks[track], (int)track, samples, frames);

  phasealign_options_init(&options);
  options.sample_rate = (double)rate;
  options.speed = 1.2;
  options.frame_size = 1024;
  options.hop_size = 512;

#ifdef _OPENMP
  omp_set_num_threads(4);
#endif
  started = monotonic_seconds();
  status = phasealign_process(tracks, track_count, &options, &result);
  elapsed = monotonic_seconds() - started;

  printf("[perf] 10 minutes x %d tracks at %d Hz\n", track_count, rate);
  printf("  params: frame=%zu hop=%zu speed=%g\n",
         options.frame_size, options.hop_size, options.speed);
  printf("  elapsed=%.3f s table_rows=%zu after_rmse=%.3e\n",
         elapsed, result.table.row_count, result.metrics.after_rmse);

  CHECK(status == PHASEALIGN_OK, "performance workload succeeds");
  CHECK(result.table.row_count == 206720,
        "performance table has 206720 rows");
  CHECK(result.metrics.after_rmse < 1.0e-8,
        "performance alignment residual is zero: %.3e",
        result.metrics.after_rmse);
  CHECK(elapsed < 5.0, "10-minute multi-track processing under 5 s: %.3f s",
        elapsed);

  phasealign_result_clear(&result);
  free(samples);
}

int main(int argc, char **argv)
{
  int run_perf = argc > 1 && strcmp(argv[1], "--perf") == 0;

  test_option_validation();
  test_unit_ratio_bypass();
  test_locked_nonunit_alignment();
  test_empty_tracks();
  test_different_lengths();
  test_extreme_speeds();
  if (run_perf)
    test_performance_ten_minutes_four_tracks();

  printf("phasealign tests: %zu checks, %zu failures\n",
         check_count, failure_count);
  return failure_count ? 1 : 0;
}
