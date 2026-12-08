/* libSoX transient-protected time stretching.
 *
 * Frame-wise onset energy is used to assign a normalized transient
 * strength and a protection window.  Strong events are copied as exact
 * attack anchors; medium and weak events are rendered with progressively
 * shorter/guarded weighted overlap-add; ordinary gaps use WOLA.  The plan
 * table is printed before any stretched samples are produced.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; either version 2.1 of the License, or
 * (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this library; if not, write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include "sox_i.h"
#include "transient_protect.h"

#include <math.h>
#include <string.h>
#include <sys/time.h>

#define TP_TWO_PI 6.28318530717958647692
#define TP_DEFAULT_RATE 48000.0

typedef struct {
  size_t frame;
  double score;
  double strength;
  double rms;
  size_t onset;
  size_t window_start;
  size_t window_end;
  size_t window_frames;
  tp_method_t method;
  size_t segment;
} tp_event_t;

typedef struct {
  size_t src_start;
  size_t src_end;
  size_t src_len;
  size_t out_start;
  size_t out_len;
  tp_method_t method;
  double strength;
} tp_segment_t;

static double tp_clamp(double value, double low, double high)
{
  return value < low ? low : value > high ? high : value;
}

static double tp_sample_to_float(sox_sample_t sample)
{
  return (double)sample * (1.0 / ((double)SOX_SAMPLE_MAX + 1.0));
}

/* Adapt protection windows to local onset density.  Wide strength-based
 * windows are retained for sparse hits; in dense passages each window is
 * capped around a minimum attack core so that individual anchors remain
 * separate and the intervals between hits can still be time-stretched. */
static void tp_resolve_event_windows(tp_event_t *events, size_t event_count,
    size_t frame_count, double rate)
{
  size_t min_pre = max(1, (size_t)(rate * 0.002 + 0.5));
  size_t min_post = max(1, (size_t)(rate * 0.012 + 0.5));
  size_t min_core = min_pre + min_post;
  size_t i;

  for (i = 0; i < event_count; ++i) {
    if (event_count == 1)
      continue;
    size_t previous_spacing = i > 0 ?
        events[i].onset - events[i - 1].onset : 0;
    size_t next_spacing = i + 1 < event_count ?
        events[i + 1].onset - events[i].onset : 0;
    size_t spacing;
    size_t density_cap;
    size_t target_length;
    size_t pre;

    if (event_count == 1)
      spacing = frame_count;
    else if (i == 0)
      spacing = next_spacing;
    else if (i + 1 == event_count)
      spacing = previous_spacing;
    else
      spacing = min(previous_spacing, next_spacing);
    if (spacing < 1)
      spacing = 1;

    density_cap = spacing * 7 / 10;
    target_length = min(events[i].window_frames,
        max(min_core, density_cap));
    pre = min(min_pre, target_length / 4);
    if (pre == 0)
      pre = 1;

    events[i].window_frames = target_length;
    events[i].window_start = events[i].onset > pre ?
        events[i].onset - pre : 0;
    events[i].window_end = min(frame_count,
        events[i].window_start + target_length);
  }

  for (i = 0; i + 1 < event_count; ++i) {
    tp_event_t *earlier = &events[i];
    tp_event_t *later = &events[i + 1];

    while (earlier->window_end > later->window_start) {
      size_t overlap = earlier->window_end - later->window_start;
      size_t earlier_floor = min(frame_count, earlier->onset + min_post);
      size_t shrink_earlier = earlier->window_end > earlier_floor ?
          min(overlap, earlier->window_end - earlier_floor) : 0;
      earlier->window_end -= shrink_earlier;
      overlap -= shrink_earlier;

      if (overlap > 0) {
        size_t later_max_start = later->onset > min_pre ?
            later->onset - min_pre : 0;
        size_t shift_later = later->window_start < later_max_start ?
            min(overlap, later_max_start - later->window_start) : 0;
        later->window_start += shift_later;
        overlap -= shift_later;
      }

      if (overlap > 0)
        break;
    }

  }

  for (i = 0; i < event_count; ++i) {
    tp_event_t *event = &events[i];
    if (event->window_start >= frame_count)
      event->window_start = frame_count ? frame_count - 1 : 0;
    if (event->window_end > frame_count)
      event->window_end = frame_count;
    if (event->window_end <= event->window_start)
      event->window_end = min(frame_count, event->window_start + 1);
    event->window_frames = event->window_end - event->window_start;
  }
}

static double tp_now_seconds(void)
{
  struct timeval tv;
  gettimeofday(&tv, NULL);
  return (double)tv.tv_sec + (double)tv.tv_usec * 1.0e-6;
}

const char *tp_method_name(tp_method_t method)
{
  switch (method) {
    case TP_METHOD_HARD:
      return "hard-copy / 强瞬态原样锚定复制";
    case TP_METHOD_GUARD:
      return "guard-wola / 中强度保护窗WOLA";
    case TP_METHOD_SOFT:
      return "guided-wola / 弱瞬态引导拉伸";
    case TP_METHOD_PASSTHROUGH:
      return "passthrough / 速度比1原样直通";
    default:
      return "normal-wola / 普通帧WOLA拉伸";
  }
}

void tp_result_clear(tp_result_t *result)
{
  if (!result)
    return;
  free(result->samples);
  memset(result, 0, sizeof(*result));
}

void tp_sox_init(tp_sox_state_t *state, const tp_config_t *config)
{
  memset(state, 0, sizeof(*state));
  state->config = *config;
}

int tp_sox_store(tp_sox_state_t *state, const sox_sample_t *samples,
    size_t sample_count)
{
  if (sample_count == 0)
    return SOX_SUCCESS;
  size_t needed = state->input_samples + sample_count;

  if (needed > state->input_capacity) {
    size_t capacity = state->input_capacity ? state->input_capacity : 4096;
    while (capacity < needed)
      capacity *= 2;
    state->input = lsx_realloc_array(state->input, capacity, sizeof(*state->input));
    state->input_capacity = capacity;
  }
  memcpy(state->input + state->input_samples, samples,
      sample_count * sizeof(*state->input));
  state->input_samples = needed;
  return SOX_SUCCESS;
}

void tp_sox_free(tp_sox_state_t *state)
{
  if (!state)
    return;
  free(state->input);
  tp_result_clear(&state->result);
  memset(state, 0, sizeof(*state));
}

/* Detect one normalized onset score and build one plan event per active
 * analysis frame.  The first frame uses an intra-frame attack measurement
 * so a hit exactly at sample zero is not confused with the absent previous
 * frame. */
static int tp_analyze(const sox_sample_t *input, size_t frame_count,
    size_t channels, double rate, const tp_config_t *config,
    double **frame_strength_out, tp_event_t **events_out,
    size_t *event_count_out, size_t *analysis_frame_count_out)
{
  size_t frame_size = (size_t)(rate * config->frame_ms / 1000.0 + 0.5);
  size_t attack_samples = (size_t)(rate * 0.002 + 0.5);
  size_t analysis_frames;
  size_t f, c;
  double *rms;
  double *hp_rms;
  double *frame_strength;
  tp_event_t *events = NULL;
  size_t event_count = 0, event_capacity = 0;
  double threshold;
  double *last_sample;
  double first_attack_ratio = 0.0;

  if (frame_size == 0)
    frame_size = 1;
  if (attack_samples == 0)
    attack_samples = 1;
  analysis_frames = (frame_count + frame_size - 1) / frame_size;
  rms = lsx_calloc(analysis_frames, sizeof(*rms));
  hp_rms = lsx_calloc(analysis_frames, sizeof(*hp_rms));
  frame_strength = lsx_calloc(analysis_frames, sizeof(*frame_strength));
  last_sample = lsx_calloc(channels, sizeof(*last_sample));

  for (f = 0; f < analysis_frames; ++f) {
    size_t start = f * frame_size;
    size_t end = min(frame_count, start + frame_size);
    size_t count = end - start;
    size_t attack_end = min(count, attack_samples);
    double power = 0.0, attack_power = 0.0, hp_power = 0.0;

    for (size_t n = 0; n < count; ++n) {
      for (c = 0; c < channels; ++c) {
        size_t sample_index = (start + n) * channels + c;
        double x = tp_sample_to_float(input[sample_index]);
        double previous;
        power += x * x;
        if (n < attack_end)
          attack_power += x * x;
        if (n == 0)
          previous = f == 0 ? 0.0 : last_sample[c];
        else
          previous = tp_sample_to_float(input[sample_index - channels]);
        {
          double highpass = x - previous;
          hp_power += highpass * highpass;
        }
        last_sample[c] = x;
      }
    }
    rms[f] = sqrt(power / ((double)count * channels));
    hp_rms[f] = sqrt(hp_power / ((double)count * channels));
    if (f == 0) {
      double first_rms = sqrt(attack_power / ((double)attack_end * channels));
      first_attack_ratio = first_rms / (rms[f] + 1.0e-7);
    }
  }
  free(last_sample);

  for (f = 0; f < analysis_frames; ++f) {
    if (f == 0) {
      double intra_attack = tp_clamp((first_attack_ratio - 1.15) / 1.2,
          0.0, 1.0);
      double forward_energy = analysis_frames > 1 ?
          max(0.0, rms[0] - rms[1]) / (rms[0] + rms[1] + 1.0e-6) : 1.0;
      double forward_hf = analysis_frames > 1 ?
          max(0.0, hp_rms[0] - hp_rms[1]) / (hp_rms[0] + hp_rms[1] + 1.0e-6) :
          tp_clamp((hp_rms[0] - rms[0] * 0.02) / (rms[0] * 0.10 + 1.0e-9), 0.0, 1.0);
      frame_strength[f] = tp_clamp(max(max(intra_attack,
          forward_energy * 1.15), forward_hf * 1.25), 0.0, 1.0);
    } else {
      double rise = rms[f] - rms[f - 1];
      double energy_flux = max(0.0, rise) /
          (rms[f] + rms[f - 1] + 1.0e-6);
      double hf_rise = hp_rms[f] - hp_rms[f - 1];
      double hf_flux = max(0.0, hf_rise) /
          (hp_rms[f] + hp_rms[f - 1] + 1.0e-6);
      frame_strength[f] = tp_clamp(max(energy_flux * 1.15,
          hf_flux * 1.25), 0.0, 1.0);
    }
  }

  threshold = tp_clamp(0.52 - 0.30 * config->sensitivity, 0.12, 0.80);

  for (f = 0; f < analysis_frames; ++f) {
    double score = frame_strength[f];
    double win_ms, strength;
    size_t window_samples, pre_samples, onset;
    tp_method_t method;
    tp_event_t *event;

    if (score < threshold || rms[f] < 1.0e-5)
      continue;

    strength = tp_clamp(score, 0.0, 1.0);
    win_ms = config->protect_ms + strength * 50.0;
    window_samples = (size_t)(rate * win_ms / 1000.0 + 0.5);
    if (window_samples < frame_size)
      window_samples = frame_size;
    pre_samples = (size_t)(rate * min(0.008, win_ms / 1000.0 * 0.12) + 0.5);
    if (pre_samples > window_samples / 4)
      pre_samples = window_samples / 4;

    onset = f * frame_size;
    {
      size_t frame_start = f * frame_size;
      size_t frame_end = min(frame_count, frame_start + frame_size);
      double frame_peak = 0.0;
      for (size_t n = frame_start; n < frame_end; ++n)
        for (c = 0; c < channels; ++c) {
          double x = fabs(tp_sample_to_float(input[n * channels + c]));
          if (x > frame_peak)
            frame_peak = x;
        }
      {
        double trigger = max(0.03, 0.30 * frame_peak);
        for (size_t n = frame_start; n < frame_end; ++n) {
          int hit = 0;
          for (c = 0; c < channels; ++c)
            if (fabs(tp_sample_to_float(input[n * channels + c])) > trigger) {
              hit = 1;
              break;
            }
          if (hit) {
            onset = n;
            break;
          }
        }
      }
    }

    if (strength >= 0.72)
      method = TP_METHOD_HARD;
    else if (strength >= 0.45)
      method = TP_METHOD_GUARD;
    else
      method = TP_METHOD_SOFT;

    if (event_count == event_capacity) {
      event_capacity = event_capacity ? event_capacity * 2 : 64;
      events = lsx_realloc_array(events, event_capacity, sizeof(*events));
    }
    event = &events[event_count++];
    memset(event, 0, sizeof(*event));
    event->frame = f;
    event->score = score;
    event->strength = strength;
    event->rms = rms[f];
    event->onset = onset;
    event->window_frames = window_samples;
    event->window_start = onset > pre_samples ? onset - pre_samples : 0;
    event->window_end = min(frame_count,
        event->window_start + window_samples);
    event->window_frames = event->window_end - event->window_start;
    event->method = method;
    event->segment = (size_t)-1;
  }

  free(hp_rms);
  free(rms);
  tp_resolve_event_windows(events, event_count, frame_count, rate);
  *frame_strength_out = frame_strength;
  *events_out = events;
  *event_count_out = event_count;
  *analysis_frame_count_out = analysis_frames;
  return SOX_SUCCESS;
}

static double tp_segment_ratio(const tp_segment_t *segment, double factor)
{
  double global_ratio = 1.0 / factor;
  switch (segment->method) {
    case TP_METHOD_HARD:
      return 1.0;
    case TP_METHOD_GUARD:
      return global_ratio + (1.0 - global_ratio) * tp_clamp(segment->strength, 0, 1);
    case TP_METHOD_SOFT:
      return global_ratio + (1.0 - global_ratio) * 0.25;
    case TP_METHOD_PASSTHROUGH:
      return 1.0;
    default:
      return global_ratio;
  }
}

/* Build the alternating protected/ordinary partition and assign exact
 * output lengths whose sum is the requested stretched duration. */
static int tp_build_schedule(tp_event_t *events, size_t event_count,
    size_t frame_count, double factor, tp_segment_t **segments_out,
    size_t *segment_count_out, size_t *merged_count_out,
    size_t *output_frames_out)
{
  tp_segment_t *segments;
  size_t segment_capacity = event_count * 2 + 1;
  size_t segment_count = 0;
  size_t cursor = 0;
  size_t merged_count = 0;
  size_t output_frames;
  size_t i, j;

  segments = lsx_calloc(segment_capacity, sizeof(*segments));

  for (i = 0; i < event_count; ++i) {
    tp_event_t *event = &events[i];
    size_t start = event->window_start;
    size_t end = event->window_end;

    /* Merge overlapping protection windows into one protected segment. */
    if (segment_count > 0 && segments[segment_count - 1].method != TP_METHOD_NORMAL &&
        start < segments[segment_count - 1].src_end) {
      tp_segment_t *last = &segments[segment_count - 1];
      last->src_end = max(last->src_end, end);
      last->src_len = last->src_end - last->src_start;
      if (event->strength > last->strength) {
        last->strength = event->strength;
        last->method = event->method;
      }
      cursor = last->src_end;
      ++merged_count;
      continue;
    }

    if (start > cursor) {
      tp_segment_t *gap = &segments[segment_count++];
      gap->src_start = cursor;
      gap->src_end = start;
      gap->src_len = start - cursor;
      gap->method = TP_METHOD_NORMAL;
      gap->strength = 0.0;
    }
    {
      tp_segment_t *protected_segment = &segments[segment_count++];
      protected_segment->src_start = start;
      protected_segment->src_end = end;
      protected_segment->src_len = end - start;
      protected_segment->method = event->method;
      protected_segment->strength = event->strength;
    }
    cursor = end;
  }
  if (cursor < frame_count) {
    tp_segment_t *tail = &segments[segment_count++];
    tail->src_start = cursor;
    tail->src_end = frame_count;
    tail->src_len = frame_count - cursor;
    tail->method = TP_METHOD_NORMAL;
    tail->strength = 0.0;
  }

  output_frames = (size_t)llround((double)frame_count / factor);
  if (output_frames == 0 && frame_count > 0)
    output_frames = 1;

  if (factor == 1.0) {
    for (i = 0; i < segment_count; ++i)
      segments[i].out_len = segments[i].src_len;
  } else {
    size_t hard_total = 0;
    size_t flex_count = 0;
    double *weights = lsx_calloc(segment_count, sizeof(*weights));
    unsigned char *awarded = lsx_calloc(segment_count, sizeof(*awarded));
    double weight_sum = 0.0;
    size_t assigned = 0;
    size_t budget;
    size_t remaining;

    for (i = 0; i < segment_count; ++i) {
      segments[i].out_len = 0;
      if (segments[i].method == TP_METHOD_HARD)
        hard_total += segments[i].src_len;
      else {
        double ratio = tp_segment_ratio(&segments[i], factor);
        weights[i] = max(1.0, (double)segments[i].src_len * ratio);
        weight_sum += weights[i];
        ++flex_count;
      }
    }

    if (hard_total <= output_frames && flex_count > 0) {
      budget = output_frames - hard_total;
      for (i = 0; i < segment_count; ++i)
        if (segments[i].method == TP_METHOD_HARD) {
          segments[i].out_len = segments[i].src_len;
          assigned += segments[i].out_len;
        }
      for (i = 0; i < segment_count; ++i)
        if (segments[i].method != TP_METHOD_HARD) {
          segments[i].out_len = (size_t)floor((double)budget * weights[i] / weight_sum);
          assigned += segments[i].out_len;
        }
      remaining = output_frames - assigned;
      while (remaining > 0) {
        size_t best = (size_t)-1;
        double best_fraction = -1.0;
        for (j = 0; j < segment_count; ++j) {
          double exact;
          double fraction;
          if (segments[j].method == TP_METHOD_HARD)
            continue;
          if (awarded[j])
            continue;
          exact = (double)budget * weights[j] / weight_sum;
          fraction = exact - floor(exact);
          if (fraction > best_fraction) {
            best_fraction = fraction;
            best = j;
          }
        }
        if (best == (size_t)-1)
          break;
        ++segments[best].out_len;
        ++assigned;
        --remaining;
        awarded[best] = 1;
      }
    } else {
      /* Dense protection or an extreme ratio makes frozen copies infeasible:
       * adapt strong windows to guarded WOLA and scale all segments. */
      double raw_sum = 0.0;
      size_t total_assigned = 0;
      for (i = 0; i < segment_count; ++i) {
        if (segments[i].method == TP_METHOD_HARD)
          segments[i].method = TP_METHOD_GUARD;
        weights[i] = max(1.0, (double)segments[i].src_len *
            tp_segment_ratio(&segments[i], factor));
        raw_sum += weights[i];
      }
      for (i = 0; i < segment_count; ++i) {
        segments[i].out_len = (size_t)floor((double)output_frames * weights[i] / raw_sum);
        total_assigned += segments[i].out_len;
      }
      remaining = output_frames - total_assigned;
      while (remaining > 0) {
        size_t best = 0;
        double best_fraction = -1.0;
        for (j = 0; j < segment_count; ++j) {
          double exact = (double)output_frames * weights[j] / raw_sum;
          double fraction = exact - floor(exact);
          if (awarded[j])
            continue;
          if (fraction > best_fraction) {
            best_fraction = fraction;
            best = j;
          }
        }
        ++segments[best].out_len;
        ++total_assigned;
        --remaining;
        awarded[best] = 1;
      }
    }
    free(weights);
    free(awarded);
  }

  /* Map events to the partition segment containing their attack. */
  for (i = 0; i < event_count; ++i) {
    events[i].segment = segment_count;
    for (j = 0; j < segment_count; ++j)
      if (events[i].onset >= segments[j].src_start &&
          events[i].onset < segments[j].src_end) {
        events[i].segment = j;
        events[i].method = factor == 1.0 ?
            TP_METHOD_PASSTHROUGH : segments[j].method;
        break;
      }
  }

  *segments_out = segments;
  *segment_count_out = segment_count;
  *merged_count_out = merged_count;
  *output_frames_out = output_frames;
  return SOX_SUCCESS;
}

static void tp_print_plan(const tp_config_t *config, double rate,
    size_t analysis_frames, const double *frame_strength,
    const int *event_by_frame, const tp_event_t *events, size_t event_count,
    const tp_segment_t *segments, size_t segment_count)
{
  size_t i;
  size_t protected_segments = 0;

  if (!config->report)
    return;

  for (i = 0; i < segment_count; ++i)
    if (segments[i].method != TP_METHOD_NORMAL)
      ++protected_segments;

  fprintf(stderr, "\n[SoX] Transient protection plan (before stretching)\n");
  fprintf(stderr, "帧 Frame | 瞬态强度 Strength | 保护窗 Protect(ms) | 处理方式 Method\n");

  if (config->all_frames_table) {
    for (i = 0; i < analysis_frames; ++i) {
      int event_index = event_by_frame ? event_by_frame[i] : -1;
      double strength = frame_strength ? frame_strength[i] : 0.0;
      double window_ms = 0.0;
      tp_method_t method = config->factor == 1.0 ? TP_METHOD_PASSTHROUGH : TP_METHOD_NORMAL;
      if (event_index >= 0 && (size_t)event_index < event_count) {
        const tp_event_t *event = &events[event_index];
        strength = event->strength;
        window_ms = (double)event->window_frames * 1000.0 / rate;
        method = event->method;
      }
      fprintf(stderr, "%8zu  %16.3f  %16.1f   %s\n",
          i + 1, strength, window_ms, tp_method_name(method));
    }
  } else {
    if (event_count == 0) {
      fprintf(stderr, "       -  %16.3f  %16.1f   %s\n",
          0.0, 0.0, tp_method_name(config->factor == 1.0 ?
              TP_METHOD_PASSTHROUGH : TP_METHOD_NORMAL));
      fprintf(stderr, "  (no transient frames detected; all frames use the normal strategy)\n");
    }
    for (i = 0; i < event_count; ++i) {
      const tp_event_t *event = &events[i];
      double window_ms = (double)event->window_frames * 1000.0 / rate;
      fprintf(stderr, "%8zu  %16.3f  %16.1f   %s\n",
          event->frame + 1, event->strength, window_ms,
          tp_method_name(event->method));
    }
  }

  fprintf(stderr, "Plan rows: %zu transient frame(s), %zu protected segment(s)\n",
      event_count, protected_segments);
}

static int tp_copy_segment(const sox_sample_t *input,
    const tp_segment_t *segment, size_t channels, float *output)
{
  size_t count = segment->src_len * channels;
  size_t i;
  const sox_sample_t *source = input + segment->src_start * channels;
  for (i = 0; i < count; ++i)
    output[i] = (float)tp_sample_to_float(source[i]);
  return SOX_SUCCESS;
}

/* Weighted overlap-add stretch for one contiguous source segment.  Grain
 * waveforms are not resampled, so pitch is retained.  Weight normalization
 * keeps the output level stable across overlapping Hann grains. */
static int tp_ola_segment(const tp_config_t *config,
    const sox_sample_t *input, const tp_segment_t *segment, float *output)
{
  size_t channels = config->channels;
  double rate = config->rate > 0 ? config->rate : TP_DEFAULT_RATE;
  size_t src_len = segment->src_len;
  size_t out_len = segment->out_len;
  size_t window_length = (size_t)(rate * 0.020 + 0.5);
  size_t hop_a;
  size_t grain_count;
  float *accumulator;
  double *window_sum;
  double *window;
  size_t k, n, c, j;

  if (out_len == 0)
    return SOX_SUCCESS;
  if (window_length < 16)
    window_length = 16;
  if (window_length > src_len)
    window_length = src_len;
  hop_a = max(1, window_length / 4);
  grain_count = src_len >= window_length ?
      (src_len - window_length) / hop_a + 1 : 1;

  if (grain_count == 1) {
    for (j = 0; j < out_len; ++j) {
      double position = out_len == 1 ? 0.0 :
          (double)j * (double)(src_len - 1) / (double)(out_len - 1);
      size_t index0 = (size_t)floor(position);
      size_t index1 = min(src_len - 1, index0 + 1);
      double fraction = position - (double)index0;
      for (c = 0; c < channels; ++c) {
        double a = tp_sample_to_float(
            input[(segment->src_start + index0) * channels + c]);
        double b = tp_sample_to_float(
            input[(segment->src_start + index1) * channels + c]);
        output[j * channels + c] = (float)(a + (b - a) * fraction);
      }
    }
    return SOX_SUCCESS;
  }

  accumulator = lsx_calloc((out_len + window_length + 1) * channels,
      sizeof(*accumulator));
  window_sum = lsx_calloc(out_len + window_length + 1, sizeof(*window_sum));
  window = lsx_malloc(window_length * sizeof(*window));

  for (n = 0; n < window_length; ++n)
    window[n] = window_length == 1 ? 1.0 :
        0.5 * (1.0 - cos(TP_TWO_PI * (double)n / (double)(window_length - 1)));

  for (k = 0; k < grain_count; ++k) {
    size_t source_offset = k * hop_a;
    size_t output_offset;
    if (grain_count == 1)
      output_offset = 0;
    else
      output_offset = (size_t)llround((double)k * (double)(out_len - 1) /
          (double)(grain_count - 1));

    for (n = 0; n < window_length; ++n) {
      size_t source_frame = segment->src_start + source_offset + n;
      size_t output_frame = output_offset + n;
      double weight = window[n];
      if (source_frame >= segment->src_end ||
          output_frame >= out_len + window_length + 1)
        break;
      for (c = 0; c < channels; ++c) {
        double sample = tp_sample_to_float(input[source_frame * channels + c]);
        accumulator[output_frame * channels + c] += (float)(sample * weight);
      }
      window_sum[output_frame] += weight;
    }
  }

  for (j = 0; j < out_len; ++j) {
    if (window_sum[j] > 1.0e-8)
      for (c = 0; c < channels; ++c)
        output[j * channels + c] =
            accumulator[j * channels + c] / (float)window_sum[j];
  }

  free(window);
  free(window_sum);
  free(accumulator);
  return SOX_SUCCESS;
}

static double tp_event_retention(const tp_config_t *config,
    const sox_sample_t *input, size_t frame_count, const float *output,
    size_t output_frames, const tp_event_t *event,
    const tp_segment_t *segment)
{
  double rate = config->rate > 0 ? config->rate : TP_DEFAULT_RATE;
  double mapping_ratio = segment->src_len ?
      (double)segment->out_len / (double)segment->src_len : 1.0;
  size_t onset_offset = event->onset >= segment->src_start ?
      event->onset - segment->src_start : 0;
  size_t output_onset = segment->out_start +
      (size_t)llround((double)onset_offset * mapping_ratio);
  size_t attack_source = (size_t)(rate * 0.012 + 0.5);
  size_t attack_output;
  double source_power = 0.0, output_power = 0.0;
  size_t source_values = 0, output_values = 0;
  size_t end_source, end_output, j, c;

  if (attack_source < 1)
    attack_source = 1;
  attack_source = min(attack_source, frame_count - event->onset);
  attack_output = max(1, (size_t)llround((double)attack_source * mapping_ratio));
  if (output_onset >= output_frames)
    return 0.0;
  attack_output = min(attack_output, output_frames - output_onset);
  end_source = event->onset + attack_source;
  end_output = output_onset + attack_output;

  for (j = event->onset; j < end_source; ++j)
    for (c = 0; c < config->channels; ++c) {
      double x = tp_sample_to_float(input[j * config->channels + c]);
      source_power += x * x;
      ++source_values;
    }
  for (j = output_onset; j < end_output; ++j)
    for (c = 0; c < config->channels; ++c) {
      double x = output[j * config->channels + c];
      output_power += x * x;
      ++output_values;
    }
  if (source_values == 0 || output_values == 0 || source_power <= 1.0e-12)
    return 1.0;
  return tp_clamp(sqrt((output_power / output_values) /
      (source_power / source_values)), 0.0, 1.0);
}

int tp_render_protected(const sox_sample_t *input, size_t input_samples,
    const tp_config_t *config, tp_result_t *result)
{
  double started = tp_now_seconds();
  size_t channels = config->channels ? config->channels : 1;
  size_t frame_count = input_samples / channels;
  double rate = config->rate > 0 ? config->rate : TP_DEFAULT_RATE;
  double *frame_strength = NULL;
  int *event_by_frame = NULL;
  tp_event_t *events = NULL;
  tp_segment_t *segments = NULL;
  size_t event_count = 0, analysis_frames = 0, segment_count = 0;
  size_t merged_count = 0, output_frames = 0;
  size_t output_position = 0;
  double retention_sum = 0.0, strength_sum = 0.0;
  double strong_retention_sum = 0.0, strong_strength_sum = 0.0;
  size_t i;

  memset(result, 0, sizeof(*result));
  result->retention = 1.0;
  result->strong_retention = 1.0;

  if (!input || input_samples == 0 || config->factor <= 0.0) {
    result->elapsed_seconds = tp_now_seconds() - started;
    if (config->report)
      fprintf(stderr, "[SoX] transientstretch: empty input or invalid factor; nothing to stretch\n");
    return SOX_SUCCESS;
  }

  tp_analyze(input, frame_count, channels, rate, config,
      &frame_strength, &events, &event_count, &analysis_frames);

  event_by_frame = lsx_calloc(analysis_frames, sizeof(*event_by_frame));
  for (i = 0; i < analysis_frames; ++i)
    event_by_frame[i] = -1;
  for (i = 0; i < event_count; ++i)
    event_by_frame[events[i].frame] = (int)i;

  tp_build_schedule(events, event_count, frame_count, config->factor,
      &segments, &segment_count, &merged_count, &output_frames);

  tp_print_plan(config, rate, analysis_frames, frame_strength,
      event_by_frame, events, event_count, segments, segment_count);

  result->samples = lsx_calloc(output_frames * channels, sizeof(*result->samples));
  result->sample_count = output_frames * channels;
  result->frame_count = output_frames;
  result->analysis_frames = analysis_frames;
  result->transient_frames = event_count;
  result->protected_windows = event_count;
  result->merged_windows = merged_count;

  for (i = 0; i < segment_count; ++i) {
    tp_segment_t *segment = &segments[i];
    float *destination = result->samples + output_position * channels;
    segment->out_start = output_position;
    if (segment->out_len == 0) {
      /* No output to render. */
    } else if (config->factor == 1.0 ||
        (segment->method == TP_METHOD_HARD && segment->out_len == segment->src_len)) {
      tp_copy_segment(input, segment, channels, destination);
    } else {
      tp_ola_segment(config, input, segment, destination);
    }
    output_position += segment->out_len;
  }

  for (i = 0; i < event_count; ++i) {
    tp_event_t *event = &events[i];
    tp_segment_t *segment = event->segment < segment_count ?
        &segments[event->segment] : NULL;
    double score;
    if (!segment)
      continue;
    score = tp_event_retention(config, input, frame_count, result->samples,
        output_frames, event, segment);
    retention_sum += score * event->strength;
    strength_sum += event->strength;
    if (event->strength >= 0.72) {
      strong_retention_sum += score * event->strength;
      strong_strength_sum += event->strength;
    }
  }

  if (strength_sum > 0.0)
    result->retention = tp_clamp(retention_sum / strength_sum, 0.0, 1.0);
  if (strong_strength_sum > 0.0)
    result->strong_retention =
        tp_clamp(strong_retention_sum / strong_strength_sum, 0.0, 1.0);

  result->elapsed_seconds = tp_now_seconds() - started;

  if (config->report) {
    double protected_source = 0.0;
    for (i = 0; i < segment_count; ++i)
      if (segments[i].method != TP_METHOD_NORMAL)
        protected_source += segments[i].src_len;
    fprintf(stderr, "\n[SoX] Transient retention evaluation\n");
    fprintf(stderr, "Analysis frames             %14zu\n", analysis_frames);
    fprintf(stderr, "Detected transient frames    %14zu\n", event_count);
    fprintf(stderr, "Protection windows planned   %14zu\n", event_count);
    fprintf(stderr, "Merged protected segments    %14zu\n", merged_count);
    fprintf(stderr, "Input frames                 %14zu\n", frame_count);
    fprintf(stderr, "Output frames                %14zu\n", output_frames);
    fprintf(stderr, "Protected source coverage    %13.2f%%\n",
        100.0 * protected_source / (double)frame_count);
    fprintf(stderr, "Transient retention          %13.2f%%\n",
        100.0 * result->retention);
    fprintf(stderr, "Strong-transient retention   %13.2f%%\n",
        100.0 * result->strong_retention);
    fprintf(stderr, "Plan+render elapsed          %13.3f s\n",
        result->elapsed_seconds);
  }

  free(event_by_frame);
  free(frame_strength);
  free(events);
  free(segments);
  return SOX_SUCCESS;
}

int tp_sox_drain(tp_sox_state_t *state, sox_sample_t *output,
    size_t *output_samples, uint64_t *clips)
{
  SOX_SAMPLE_LOCALS;
  size_t capacity = *output_samples;
  size_t remaining;
  size_t count, i;

  if (!state->prepared) {
    int status = tp_render_protected(state->input, state->input_samples,
        &state->config, &state->result);
    state->prepared = 1;
    if (status != SOX_SUCCESS) {
      *output_samples = 0;
      return SOX_EOF;
    }
    state->output = state->result.samples;
    state->output_samples = state->result.sample_count;
    state->output_cursor = 0;
  }

  if (state->config.factor == 1.0) {
    remaining = state->input_samples - state->output_cursor;
    count = min(capacity, remaining);
    if (count > 0)
      memcpy(output, state->input + state->output_cursor,
          count * sizeof(*output));
    state->output_cursor += count;
    *output_samples = count;
    return state->output_cursor >= state->input_samples ? SOX_EOF : SOX_SUCCESS;
  }

  remaining = state->output_samples - state->output_cursor;
  count = min(capacity, remaining);
  for (i = 0; i < count; ++i) {
    float sample = state->output[state->output_cursor++];
    *output++ = SOX_FLOAT_32BIT_TO_SAMPLE(sample, *clips);
  }
  *output_samples = count;
  return state->output_cursor >= state->output_samples ? SOX_EOF : SOX_SUCCESS;
}
