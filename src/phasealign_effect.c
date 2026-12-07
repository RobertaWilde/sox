#include "sox_i.h"
#include "phasealign.h"

#include <sys/time.h>
#include <limits.h>

typedef struct {
  phasealign_options_t options;
  char table_path[PATH_MAX];
  char report_path[PATH_MAX];
  int write_table;
  int write_report;
  sox_sample_t *input;
  size_t input_samples;
  size_t input_capacity;
  phasealign_result_t result;
  int prepared;
  size_t output_frame;
} phasealign_priv_t;

static int phasealign_parse_double(char const *text, double *value,
                                 double minimum, double maximum)
{
  char *end;
  double parsed;

  if (!text || !*text)
    return SOX_EOF;
  parsed = strtod(text, &end);
  if (*end != '\0' || !isfinite(parsed) || parsed < minimum ||
      parsed > maximum)
    return SOX_EOF;
  *value = parsed;
  return SOX_SUCCESS;
}

static int phasealign_parse_size(char const *text, size_t *value,
                                size_t minimum, size_t maximum)
{
  char *end;
  long long parsed;
  errno = 0;
  parsed = strtoll(text, &end, 10);
  if (errno || *end != '\0' || parsed < (long long)minimum ||
      parsed > (long long)maximum)
    return SOX_EOF;
  *value = (size_t)parsed;
  return SOX_SUCCESS;
}

static int phasealign_getopts(sox_effect_t *effp, int argc, char **argv)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;
  static lsx_option_t const long_options[] = {
    {"speed", lsx_option_arg_required, NULL, 'r'},
    {"frame-size", lsx_option_arg_required, NULL, 'f'},
    {"hop-size", lsx_option_arg_required, NULL, 'H'},
    {"reference", lsx_option_arg_required, NULL, 'R'},
    {"align", lsx_option_arg_required, NULL, 'a'},
    {"table", lsx_option_arg_required, NULL, 't'},
    {"report", lsx_option_arg_required, NULL, 'd'},
    {"help", lsx_option_arg_none, NULL, 'h'},
    {NULL, lsx_option_arg_none, NULL, 0}
  };
  lsx_getopt_t state;
  int option;

  phasealign_options_init(&p->options);
  p->table_path[0] = '\0';
  p->report_path[0] = '\0';
  p->write_table = 0;
  p->write_report = 0;

  lsx_getopt_init(argc, argv, "+r:f:H:R:a:t:d:h", long_options,
                  lsx_getopt_flag_none, 1, &state);
  while ((option = lsx_getopt(&state)) != -1) {
    switch (option) {
    case 'r':
      if (phasealign_parse_double(state.arg, &p->options.speed,
                                  1e-6, 1.0e6) != SOX_SUCCESS)
        return lsx_usage(effp);
      break;
    case 'f':
      if (phasealign_parse_size(state.arg, &p->options.frame_size,
                                16, 65536) != SOX_SUCCESS ||
          !lsx_is_power_of_2(p->options.frame_size))
        return lsx_usage(effp);
      break;
    case 'H':
      if (phasealign_parse_size(state.arg, &p->options.hop_size,
                                1, 65536) != SOX_SUCCESS ||
          p->options.hop_size > p->options.frame_size)
        return lsx_usage(effp);
      break;
    case 'R':
      if (strcmp(state.arg, "auto") == 0) {
        p->options.reference_track = -1;
        break;
      }
      {
        char *end;
        long reference = strtol(state.arg, &end, 10);
        if (*end != '\0' || reference < -1 || reference > INT_MAX)
          return lsx_usage(effp);
        p->options.reference_track = (int)reference;
      }
      break;
    case 'a':
      if (strcmp(state.arg, "lock") == 0)
        p->options.mode = PHASEALIGN_LOCK;
      else if (strcmp(state.arg, "correct") == 0)
        p->options.mode = PHASEALIGN_CORRECT;
      else if (strcmp(state.arg, "natural") == 0)
        p->options.mode = PHASEALIGN_NATURAL;
      else
        return lsx_usage(effp);
      break;
    case 't':
      snprintf(p->table_path, sizeof(p->table_path), "%s", state.arg);
      p->write_table = 1;
      break;
    case 'd':
      snprintf(p->report_path, sizeof(p->report_path), "%s", state.arg);
      p->write_report = 1;
      break;
    case 'h':
    default:
      return lsx_usage(effp);
    }
  }

  argc -= state.ind;
  argv += state.ind;
  if (p->options.hop_size > p->options.frame_size)
    p->options.hop_size = p->options.frame_size / 2;
  if (argc > 0) {
    if (phasealign_parse_double(argv[0], &p->options.speed,
                                1e-6, 1.0e6) != SOX_SUCCESS)
      return lsx_usage(effp);
    --argc;
    ++argv;
  }
  if (argc != 0)
    return lsx_usage(effp);

  lsx_report("phasealign speed=%g frame=%zu hop=%zu reference=%d mode=%d table=%d report=%d",
            p->options.speed, p->options.frame_size, p->options.hop_size,
            p->options.reference_track, (int)p->options.mode,
            p->write_table, p->write_report);
  return SOX_SUCCESS;
}

static int phasealign_start(sox_effect_t *effp)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;
  uint64_t input_wide;

  p->options.sample_rate = effp->in_signal.rate;
  if (p->options.reference_track >= (int)effp->in_signal.channels) {
    lsx_fail("phasealign reference track %d is outside %zu channels",
             p->options.reference_track,
             (size_t)effp->in_signal.channels);
    return SOX_EOF;
  }

  effp->out_signal.length = SOX_UNKNOWN_LEN;
  if (effp->in_signal.length != SOX_UNKNOWN_LEN &&
      effp->in_signal.channels != 0) {
    input_wide = effp->in_signal.length / effp->in_signal.channels;
    if (input_wide == 0)
      effp->out_signal.length = 0;
    else if (p->options.speed == 1.0) {
      effp->out_signal.length =
          input_wide * effp->out_signal.channels;
    } else {
      uint64_t frame_count =
          (input_wide - 1) / p->options.hop_size + 1;
      double position = (double)(frame_count - 1) *
          (double)p->options.hop_size / p->options.speed;
      if (position > 9.0e18)
        return SOX_SUCCESS;
      uint64_t output_wide =
          (uint64_t)(position + 0.5) + p->options.frame_size;
      effp->out_signal.length = output_wide * effp->out_signal.channels;
    }
  }
  return SOX_SUCCESS;
}

static int phasealign_flow(sox_effect_t *effp,
                          const sox_sample_t *ibuf,
                          sox_sample_t *obuf UNUSED,
                          size_t *isamp, size_t *osamp)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;
  size_t available = *isamp;

  if (available != 0) {
    if (p->input_samples + available > p->input_capacity) {
      size_t capacity = max((size_t)1024, p->input_capacity);
      while (capacity < p->input_samples + available)
        capacity *= 2;
      p->input = lsx_realloc(p->input,
                             capacity * sizeof(*p->input));
      p->input_capacity = capacity;
    }
    memcpy(p->input + p->input_samples, ibuf,
           available * sizeof(*p->input));
    p->input_samples += available;
  }

  *isamp = available;
  *osamp = 0;
  return SOX_SUCCESS;
}

static double phasealign_elapsed(const struct timeval *start,
                                const struct timeval *end)
{
  return (double)(end->tv_sec - start->tv_sec) +
         (double)(end->tv_usec - start->tv_usec) / 1000000.0;
}

static int phasealign_prepare(sox_effect_t *effp)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;
  size_t channels = effp->in_signal.channels;
  size_t frames = p->input_samples / channels;
  double **track_samples;
  phasealign_track_t *tracks;
  struct timeval started, finished;
  double elapsed;
  int status;
  size_t channel;

  if (p->prepared)
    return SOX_SUCCESS;
  p->prepared = 1;

  if (p->input_samples % channels != 0) {
    lsx_fail("phasealign received a partial multi-channel frame");
    return SOX_EOF;
  }

  track_samples = lsx_calloc(channels, sizeof(*track_samples));
  tracks = lsx_calloc(channels, sizeof(*tracks));
  for (channel = 0; channel < channels; ++channel) {
    size_t frame;
    track_samples[channel] = lsx_malloc(
        frames * sizeof(*track_samples[channel]));
    for (frame = 0; frame < frames; ++frame) {
      sox_sample_t sample =
          p->input[frame * channels + channel];
      track_samples[channel][frame] =
          SOX_SAMPLE_TO_FLOAT_32BIT(sample, effp->clips);
    }
    tracks[channel].track_id = (int)channel;
    tracks[channel].channels = 1;
    tracks[channel].samples = track_samples[channel];
    tracks[channel].frames = frames;
    tracks[channel].name = NULL;
  }

  free(p->input);
  p->input = NULL;
  p->input_capacity = 0;

  gettimeofday(&started, NULL);
  status = phasealign_process(tracks, channels, &p->options, &p->result);
  gettimeofday(&finished, NULL);
  elapsed = phasealign_elapsed(&started, &finished);

  if (status != PHASEALIGN_OK) {
    lsx_fail("phasealign: %s",
             p->result.error[0] ? p->result.error :
             phasealign_strerror(status));
    free(tracks);
    for (channel = 0; channel < channels; ++channel)
      free(track_samples[channel]);
    free(track_samples);
    return SOX_EOF;
  }

  if (p->write_table &&
      phasealign_table_write_csv(&p->result.table, p->table_path) !=
      PHASEALIGN_OK) {
    lsx_fail("phasealign: cannot write table `%s'", p->table_path);
    free(tracks);
    for (channel = 0; channel < channels; ++channel)
      free(track_samples[channel]);
    free(track_samples);
    return SOX_EOF;
  }
  if (p->write_report &&
      phasealign_metrics_write_json(&p->result.metrics,
                                    p->report_path) != PHASEALIGN_OK) {
    lsx_fail("phasealign: cannot write report `%s'", p->report_path);
    free(tracks);
    for (channel = 0; channel < channels; ++channel)
      free(track_samples[channel]);
    free(track_samples);
    return SOX_EOF;
  }

  lsx_report("phasealign: %zu tracks, %zu table rows, %.3f s; "
             "phase RMSE before %.6f rad -> after %.3e rad "
             "(%.1f dB improvement), comb risk %.3f",
             channels, p->result.table.row_count, elapsed,
             p->result.metrics.before_rmse,
             p->result.metrics.after_rmse,
             p->result.metrics.phase_improvement_db,
             p->result.metrics.comb_phase_risk);

  free(tracks);
  for (channel = 0; channel < channels; ++channel)
    free(track_samples[channel]);
  free(track_samples);
  free(p->input);
  p->input = NULL;
  p->input_capacity = 0;
  return SOX_SUCCESS;
}

static int phasealign_drain(sox_effect_t *effp,
                            sox_sample_t *obuf, size_t *osamp)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;
  size_t channels = effp->in_signal.channels;
  size_t total_frames = 0;
  size_t capacity_frames;
  size_t emit_frames;
  size_t frame;
  size_t channel;
  SOX_SAMPLE_LOCALS;

  if (phasealign_prepare(effp) != SOX_SUCCESS)
    return SOX_EOF;

  for (channel = 0; channel < channels; ++channel)
    total_frames = max(total_frames, p->result.output_frames[channel]);

  if (p->output_frame >= total_frames) {
    *osamp = 0;
    return SOX_EOF;
  }

  capacity_frames = *osamp / channels;
  emit_frames = min(capacity_frames, total_frames - p->output_frame);
  for (frame = 0; frame < emit_frames; ++frame) {
    size_t source_frame = p->output_frame + frame;
    for (channel = 0; channel < channels; ++channel) {
      double sample = 0.0;
      if (source_frame < p->result.output_frames[channel] &&
          p->result.outputs[channel] != NULL)
        sample = p->result.outputs[channel][source_frame];
      *obuf++ = SOX_FLOAT_32BIT_TO_SAMPLE(sample, effp->clips);
    }
  }

  p->output_frame += emit_frames;
  *osamp = emit_frames * channels;
  return SOX_SUCCESS;
}

static int phasealign_stop(sox_effect_t *effp)
{
  phasealign_priv_t *p = (phasealign_priv_t *)effp->priv;

  phasealign_result_clear(&p->result);
  free(p->input);
  p->input = NULL;
  return SOX_SUCCESS;
}

sox_effect_handler_t const *lsx_phasealign_effect_fn(void)
{
  static sox_effect_handler_t handler = {
    "phasealign",
    "[-r speed] [-f frame-size] [-H hop-size] [-R reference] "
    "[-a lock|correct|natural] [-t table.csv] [-d report.json] [speed]",
    SOX_EFF_MCHAN | SOX_EFF_LENGTH,
    phasealign_getopts, phasealign_start, phasealign_flow,
    phasealign_drain, phasealign_stop, NULL,
    sizeof(phasealign_priv_t)
  };
  return &handler;
}
