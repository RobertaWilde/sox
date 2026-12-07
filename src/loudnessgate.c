/* libSoX effect: loudnessgate   (c) 2026 robs@users.sourceforge.net
 *
 * Measures block-wise loudness and excludes blocks judged silent (below
 * an absolute threshold and/or a threshold relative to the loudest block)
 * from the overall loudness.  Audio is passed unmodified.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; either version 2.1 of the License, or (at
 * your option) any later version.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser
 * General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this library; if not, write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include "sox_i.h"
#include <string.h>

/* Threshold type recorded for each measured block. */
enum {
  LG_NONE = 0,      /* block is counted in the overall loudness */
  LG_ABSOLUTE,      /* block is at or below the absolute threshold */
  LG_RELATIVE,      /* block is at or below the relative threshold */
  LG_BOTH           /* block hits both thresholds */
};

typedef struct {
  double    sigma_x2;       /* sum of squared samples, all channels */
  uint64_t  num_samples;    /* wide (per-channel) samples in block */
  unsigned  type;           /* LG_* threshold classification */
  int       counted;        /* non-zero if included in overall loudness */
  int       partial;        /* non-zero for a final, short block */
} block_t;

typedef struct {
  /* Configuration parameters: */
  double    block_time;     /* block duration, seconds */
  double    abs_threshold;  /* absolute silence threshold, dBFS */
  double    rel_threshold;  /* relative silence threshold, dB below peak */
  int       show_table;     /* print the per-block table */

  /* Working variables: */
  unsigned  channels;       /* interleaved channels in the single flow */
  size_t    block_size;     /* wide samples per block */
  size_t    block_pos;      /* wide samples accumulated in current block */
  double    sigma_x2;       /* accumulator for the current block */
  double    max_mean_x2;    /* loudest block mean power so far */

  block_t * blocks;
  size_t    num_blocks, blocks_cap;

  /* Overall statistics: */
  uint64_t  total_samples;
  double    total_sigma_x2;
  double    counted_sigma_x2;
  uint64_t  counted_samples;
  uint64_t  abs_hits, rel_hits, silent_blocks, counted_blocks;
} priv_t;

static int getopts(sox_effect_t * effp, int argc, char **argv)
{
  priv_t * p = (priv_t *)effp->priv;
  int c;
  lsx_getopt_t optstate;
  lsx_getopt_init(argc, argv, "+b:a:r:t", NULL, lsx_getopt_flag_none, 1, &optstate);

  p->block_time = .1;
  p->abs_threshold = -70;
  p->rel_threshold = -20;
  p->show_table = 0;

  while ((c = lsx_getopt(&optstate)) != -1) switch (c) {
    GETOPT_NUMERIC(optstate, 'b', block_time   , .001, 3600)
    GETOPT_NUMERIC(optstate, 'a', abs_threshold, -200, 0)
    GETOPT_NUMERIC(optstate, 'r', rel_threshold, -200, 0)
    case 't': p->show_table = 1; break;
    default: lsx_fail("invalid option `-%c'", optstate.opt); return lsx_usage(effp);
  }
  return optstate.ind != argc ? lsx_usage(effp) : SOX_SUCCESS;
}

static int start(sox_effect_t * effp)
{
  priv_t * p = (priv_t *)effp->priv;
  double rate = effp->in_signal.rate;

  p->channels = effp->in_signal.channels;
  p->block_pos = 0;
  p->sigma_x2 = 0;
  p->max_mean_x2 = 0;
  p->num_blocks = p->blocks_cap = 0;
  p->blocks = NULL;
  p->total_samples = 0;
  p->total_sigma_x2 = 0;
  p->counted_sigma_x2 = 0;
  p->counted_samples = 0;
  p->abs_hits = p->rel_hits = p->silent_blocks = p->counted_blocks = 0;

  /* A zero (or otherwise non-positive) sample rate makes any time-based
   * block size meaningless; keep the effect usable by treating the whole
   * stream as one block instead of dividing by zero. */
  p->block_size = rate > 0 ? (size_t)(rate * p->block_time + .5) : 0;
  if (p->block_size == 0)
    p->block_size = (size_t)-1;
  return SOX_SUCCESS;
}

static block_t * add_block(priv_t * p)
{
  if (p->num_blocks == p->blocks_cap) {
    p->blocks_cap = p->blocks_cap ? p->blocks_cap * 2 : 256;
    lsx_revalloc(p->blocks, p->blocks_cap);
  }
  return &p->blocks[p->num_blocks++];
}

/* Second pass: classify every block against the absolute threshold and a
 * threshold relative to the loudest block.  Equality counts as a hit. */
static void classify_blocks(priv_t * p)
{
  size_t i;
  double mean_x2;

  p->max_mean_x2 = 0;
  for (i = 0; i < p->num_blocks; ++i) {
    mean_x2 = p->blocks[i].sigma_x2 / p->blocks[i].num_samples;
    if (mean_x2 > p->max_mean_x2)
      p->max_mean_x2 = mean_x2;
  }

  p->abs_hits = p->rel_hits = p->silent_blocks = p->counted_blocks = 0;
  p->counted_sigma_x2 = 0;
  p->counted_samples = 0;

  for (i = 0; i < p->num_blocks; ++i) {
    block_t * b = &p->blocks[i];
    double level = linear_to_dB(sqrt(b->sigma_x2 / b->num_samples));
    double rel_limit = p->max_mean_x2 > 0
        ? linear_to_dB(sqrt(p->max_mean_x2)) + p->rel_threshold
        : p->abs_threshold;
    int abs_hit = level <= p->abs_threshold;
    int rel_hit = p->max_mean_x2 > 0 && level <= rel_limit;

    b->counted = 1;
    if (abs_hit && rel_hit)
      b->type = LG_BOTH;
    else if (abs_hit)
      b->type = LG_ABSOLUTE;
    else if (rel_hit)
      b->type = LG_RELATIVE;
    else
      b->type = LG_NONE;

    if (b->type != LG_NONE) {
      b->counted = 0;
      ++p->silent_blocks;
      p->abs_hits += abs_hit;
      p->rel_hits += rel_hit;
    }
    else {
      ++p->counted_blocks;
      p->counted_samples += b->num_samples;
      p->counted_sigma_x2 += b->sigma_x2;
    }
  }
}

static int drain(sox_effect_t * effp, sox_sample_t * obuf, size_t * olen)
{
  (void)effp, (void)obuf, *olen = 0;
  return SOX_EOF;
}

static void close_block(priv_t * p, int partial)
{
  block_t * b;

  if (p->block_pos == 0)
    return;
  b = add_block(p);
  b->sigma_x2 = p->sigma_x2;
  b->num_samples = p->block_pos;
  b->type = LG_NONE;
  b->counted = 1;
  b->partial = partial;

  p->total_samples += p->block_pos;
  p->total_sigma_x2 += p->sigma_x2;
  p->block_pos = 0;
  p->sigma_x2 = 0;
}

static int flow(sox_effect_t * effp, const sox_sample_t * ibuf,
    sox_sample_t * obuf, size_t * ilen, size_t * olen)
{
  priv_t * p = (priv_t *)effp->priv;
  size_t len = *ilen = *olen = min(*ilen, *olen);
  size_t frames = len / p->channels;
  size_t f, c;
  memcpy(obuf, ibuf, len * sizeof(*obuf));

  /* One MCHAN flow: ibuf holds frames of `channels` interleaved samples.
   * Block size and the RMS denominator are both counted in wide frames. */
  for (f = 0; f < frames; ++f) {
    for (c = 0; c < p->channels; ++c) {
      double d = SOX_SAMPLE_TO_FLOAT_64BIT(*ibuf++,);
      p->sigma_x2 += sqr(d);
    }
    if (++p->block_pos == p->block_size)
      close_block(p, 0);
  }
  return SOX_SUCCESS;
}

static char const * type_name(unsigned type)
{
  switch (type) {
    case LG_ABSOLUTE: return "absolute";
    case LG_RELATIVE: return "relative";
    case LG_BOTH:     return "both";
    default:          return "none";
  }
}

static int stop(sox_effect_t * effp)
{
  priv_t * p = (priv_t *)effp->priv;
  size_t i;

  close_block(p, 1);   /* flush a short trailing block */

  if (p->num_blocks == 0 || p->total_samples == 0) {
    lsx_warn("no audio");
    return SOX_SUCCESS;
  }

  classify_blocks(p);

  if (p->show_table) {
    fprintf(stderr,
        "Block   Loudness dB   Counted   Threshold type\n");
    for (i = 0; i < p->num_blocks; ++i) {
      block_t * b = &p->blocks[i];
      double level = b->num_samples
          ? linear_to_dB(sqrt(b->sigma_x2 / b->num_samples)) : -HUGE_VAL;
      fprintf(stderr, "%5zu   %10.2f   %7s   %s%s\n", i + 1, level,
          b->counted ? "yes" : "no", type_name(b->type),
          b->partial ? " (partial)" : "");
    }
  }

  fprintf(stderr, "Blocks measured    %14zu\n", p->num_blocks);
  fprintf(stderr, "Blocks counted     %14" PRIu64 "\n", p->counted_blocks);
  fprintf(stderr, "Blocks silent      %14" PRIu64 "\n", p->silent_blocks);
  fprintf(stderr, "Absolute hits      %14" PRIu64 "\n", p->abs_hits);
  fprintf(stderr, "Relative hits      %14" PRIu64 "\n", p->rel_hits);
  fprintf(stderr, "Overall RMS dB     %14.2f\n",
      linear_to_dB(sqrt(p->total_sigma_x2 / p->total_samples)));
  if (p->counted_samples)
    fprintf(stderr, "Gated RMS dB       %14.2f\n",
        linear_to_dB(sqrt(p->counted_sigma_x2 / p->counted_samples)));
  else
    fprintf(stderr, "Gated RMS dB       %14s\n", "-inf");

  free(p->blocks);
  p->blocks = NULL;
  return SOX_SUCCESS;
}

sox_effect_handler_t const * lsx_loudnessgate_effect_fn(void)
{
  static sox_effect_handler_t handler = {
    "loudnessgate",
    "[-b block-time] [-a abs-threshold-dB] [-r rel-threshold-dB] [-t]",
    SOX_EFF_MCHAN | SOX_EFF_MODIFY,
    getopts, start, flow, drain, stop, NULL, sizeof(priv_t)};
  return &handler;
}
