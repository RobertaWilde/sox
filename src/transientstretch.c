/* libSoX effect: transient-protected time stretching.
 *
 * Unlike a plain WSOLA or overlap-add tempo change, this effect detects
 * frame-level drum/attack transients, prints the frame/strength/window/
 * strategy plan before stretching, protects strong attacks with exact
 * anchor copies, and reports weighted transient retention.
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

#include <stdlib.h>

typedef struct {
  tp_sox_state_t tp;
  double factor;
  double frame_ms;
  double protect_ms;
  double sensitivity;
  int all_frames_table;
  int report;
} priv_t;

static int getopts(sox_effect_t *effp, int argc, char **argv)
{
  priv_t *p = (priv_t *)effp->priv;
  lsx_getopt_t optstate;
  int c;

  p->factor = 1.0;
  p->frame_ms = 10.0;
  p->protect_ms = 40.0;
  p->sensitivity = 0.55;
  p->all_frames_table = 0;
  p->report = 1;

  lsx_getopt_init(argc, argv, "+F:W:S:Aq", NULL, lsx_getopt_flag_none, 1,
      &optstate);
  while ((c = lsx_getopt(&optstate)) != -1)
    switch (c) {
      GETOPT_NUMERIC(optstate, 'F', frame_ms, 1.0, 1000.0)
      GETOPT_NUMERIC(optstate, 'W', protect_ms, 1.0, 1000.0)
      GETOPT_NUMERIC(optstate, 'S', sensitivity, 0.0, 1.0)
      case 'A':
        p->all_frames_table = 1;
        break;
      case 'q':
        p->report = 0;
        break;
      default:
        lsx_fail("invalid option `-%c'", optstate.opt);
        return lsx_usage(effp);
    }

  argc -= optstate.ind;
  argv += optstate.ind;
  if (argc != 1)
    return lsx_usage(effp);

  {
    char *end = NULL;
    double value = strtod(argv[0], &end);
    if (end == argv[0] || *end != '\0' || value < 0.1 || value > 100.0) {
      lsx_fail("factor must be between 0.1 and 100");
      return lsx_usage(effp);
    }
    p->factor = value;
  }
  return SOX_SUCCESS;
}

static int start(sox_effect_t *effp)
{
  priv_t *p = (priv_t *)effp->priv;
  tp_config_t config;

  memset(&config, 0, sizeof(config));
  config.rate = effp->in_signal.rate;
  config.channels = effp->in_signal.channels ? effp->in_signal.channels : 1;
  config.factor = p->factor;
  config.frame_ms = p->frame_ms;
  config.protect_ms = p->protect_ms;
  config.sensitivity = p->sensitivity;
  config.all_frames_table = p->all_frames_table;
  config.report = p->report;
  tp_sox_init(&p->tp, &config);

  effp->out_signal.length = SOX_UNKNOWN_LEN;
  if (effp->in_signal.length != SOX_UNKNOWN_LEN) {
    uint64_t input_frames =
        effp->in_signal.length / effp->in_signal.channels;
    uint64_t output_frames = (uint64_t)(input_frames / p->factor + 0.5);
    effp->out_signal.length =
        output_frames * effp->in_signal.channels;
  }
  return SOX_SUCCESS;
}

static int flow(sox_effect_t *effp, const sox_sample_t *ibuf,
    sox_sample_t *obuf, size_t *isamp, size_t *osamp)
{
  priv_t *p = (priv_t *)effp->priv;
  size_t sample_count = *isamp;

  (void)obuf;
  if (tp_sox_store(&p->tp, ibuf, sample_count) != SOX_SUCCESS)
    return SOX_EOF;
  *osamp = 0;
  return SOX_SUCCESS;
}

static int drain(sox_effect_t *effp, sox_sample_t *obuf, size_t *osamp)
{
  priv_t *p = (priv_t *)effp->priv;
  return tp_sox_drain(&p->tp, obuf, osamp, &effp->clips);
}

static int stop(sox_effect_t *effp)
{
  priv_t *p = (priv_t *)effp->priv;
  tp_sox_free(&p->tp);
  return SOX_SUCCESS;
}

sox_effect_handler_t const *lsx_transientstretch_effect_fn(void)
{
  static sox_effect_handler_t handler = {
    "transientstretch",
    "[-F frame-ms] [-W protect-ms] [-S sensitivity] [-A] [-q] factor",
    SOX_EFF_MCHAN | SOX_EFF_LENGTH,
    getopts, start, flow, drain, stop, NULL, sizeof(priv_t)
  };
  return &handler;
}
