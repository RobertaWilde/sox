/* Drive the loudnessgate effect through the libSoX C API so that signal
 * parameters rejected by file format handlers (e.g. a zero sample rate)
 * can still be exercised.  Prints one line per scenario on stdout.
 */

#include <sox.h>
#include <stdio.h>
#include <stdlib.h>

static void run(double rate, size_t frames, unsigned channels,
    int argc, char *argv[], char const *label)
{
  sox_effect_handler_t const *handler = sox_find_effect("loudnessgate");
  sox_effect_t *effect;
  sox_sample_t input[128], output[128];
  size_t ilen, olen, done = 0, i;

  if (handler == NULL) {
    printf("FAIL %s: loudnessgate effect not found\n", label);
    return;
  }
  effect = sox_create_effect(handler);
  if (sox_effect_options(effect, argc, argv) != SOX_SUCCESS) {
    printf("FAIL %s: bad options\n", label);
    sox_delete_effect(effect);
    return;
  }
  effect->in_signal.rate = rate;
  effect->in_signal.channels = channels;
  effect->out_signal = effect->in_signal;
  if (handler->start(effect) != SOX_SUCCESS) {
    printf("FAIL %s: start\n", label);
    sox_delete_effect(effect);
    return;
  }
  while (done < frames) {
    size_t n = frames - done;
    if (n > 128)
      n = 128;
    for (i = 0; i < n; ++i)
      input[i] = (i & 1) ? SOX_SAMPLE_MAX / 4 : -SOX_SAMPLE_MAX / 4;
    ilen = olen = n;
    handler->flow(effect, input, output, &ilen, &olen);
    done += n;
  }
  olen = 0;
  handler->drain(effect, output, &olen);
  handler->stop(effect);
  printf("ok   %s\n", label);
  sox_delete_effect(effect);
}

int main(void)
{
  char *opts[] = {"-t", "-b", "0.1"};
  if (sox_init() != SOX_SUCCESS)
    return 1;
  run(0.0, 100, 1, 3, opts, "sample rate 0");          /* no divide-by-zero */
  run(48000.0, 1, 1, 3, opts, "single sample (very short)");
  run(48000.0, 0, 1, 3, opts, "no samples at all");
  run(48000.0, 256, 6, 3, opts, "multi-channel frames");
  sox_quit();
  return 0;
}
