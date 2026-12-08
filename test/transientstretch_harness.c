/* Drive transientstretch through the libSoX C API for boundary cases that
 * the WAV file layer cannot represent (notably a zero sample rate). */

#include <sox.h>

#include <stdio.h>
#include <string.h>

static int run_case(const char *label, double rate, size_t frames,
    unsigned channels, const char *factor, int expect_first_impulse)
{
  sox_effect_handler_t const *handler = sox_find_effect("transientstretch");
  sox_effect_t *effect;
  sox_sample_t input[128 * 8];
  sox_sample_t output[128 * 8];
  char *options[] = {(char *)factor};
  size_t done = 0;
  size_t first_output = 0;
  int saw_output = 0;
  int status;

  if (handler == NULL) {
    printf("FAIL %s: transientstretch effect not found\n", label);
    return 1;
  }
  effect = sox_create_effect(handler);
  effect->flows = 1;
  if (sox_effect_options(effect, 1, options) != SOX_SUCCESS) {
    printf("FAIL %s: bad options\n", label);
    sox_delete_effect(effect);
    return 1;
  }

  effect->in_signal.rate = rate;
  effect->in_signal.channels = channels;
  effect->out_signal = effect->in_signal;
  if (handler->start(effect) != SOX_SUCCESS) {
    printf("FAIL %s: start failed\n", label);
    sox_delete_effect(effect);
    return 1;
  }

  while (done < frames) {
    size_t count = frames - done;
    size_t input_samples;
    size_t output_capacity = sizeof(output) / sizeof(output[0]);
    if (count > 128)
      count = 128;
    memset(input, 0, sizeof(input));
    if (done == 0 && frames > 0) {
      input[0] = SOX_SAMPLE_MAX;
      if (channels > 1)
        input[1] = SOX_SAMPLE_MAX / 2;
    }
    input_samples = count * channels;
    handler->flow(effect, input, output, &input_samples, &output_capacity);
    done += count;
  }

  for (;;) {
    size_t output_samples = sizeof(output) / sizeof(output[0]);
    memset(output, 0, sizeof(output));
    status = handler->drain(effect, output, &output_samples);
    if (!saw_output && output_samples > 0) {
      first_output = (size_t)output[0];
      saw_output = 1;
    }
    if (status == SOX_EOF || output_samples == 0)
      break;
  }

  sox_delete_effect(effect);

  if (expect_first_impulse &&
      (!saw_output || first_output != (size_t)SOX_SAMPLE_MAX)) {
    printf("FAIL %s: first output sample is %zu, expected %d\n",
        label, first_output, (int)SOX_SAMPLE_MAX);
    return 1;
  }
  printf("ok   %s\n", label);
  return 0;
}

int main(void)
{
  int failures = 0;

  if (sox_init() != SOX_SUCCESS)
    return 1;

  failures += run_case("sample rate 0", 0.0, 100, 1, "1", 1);
  failures += run_case("single sample", 48000.0, 1, 1, "0.8", 1);
  failures += run_case("zero samples", 48000.0, 0, 1, "1", 0);
  failures += run_case("six channels", 48000.0, 256, 6, "1", 1);
  failures += run_case("stereo dense-ish", 44100.0, 4096, 2, "0.8", 1);

  sox_quit();
  return failures ? 1 : 0;
}
