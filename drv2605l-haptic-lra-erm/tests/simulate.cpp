// Runs the sketch against the fakes and prints a trace of what it did, one event a line:
//   <ms> WRITE <register> <value>   <ms> TONE <pin> <Hz> <ms>   <ms> PRINT <text>
// Arguments: until=<ms>  key=<char>@<ms>  press=<from>-<until>
//            calibration-fails  calibration-hangs  no-resonance
// With the single argument "strengths" it prints pctToRtp() for 0-100% instead.
// SKETCH is the path of the .ino file, set by test_sketch.py.
#include <string.h>
#include "Arduino.h"
Sim sim;
FakeSerial Serial;
#include SKETCH

int main(int argc, char **argv) {
  if (argc == 2 && !strcmp(argv[1], "strengths")) {
    for (int pct = 0; pct <= 100; pct++) printf("%d\n", pctToRtp(pct));
    return 0;
  }
  unsigned long until = 0, a, b;
  char c;
  for (int i = 1; i < argc; i++) {
    if (sscanf(argv[i], "until=%lu", &until) == 1) continue;
    if (sscanf(argv[i], "key=%c@%lu", &c, &a) == 2) sim.keys.push_back({a, c});
    else if (sscanf(argv[i], "press=%lu-%lu", &a, &b) == 2) sim.presses.push_back({a, b});
    else if (!strcmp(argv[i], "calibration-fails")) sim.calibrationFails = true;
    else if (!strcmp(argv[i], "calibration-hangs")) sim.calibrationHangs = true;
    else if (!strcmp(argv[i], "no-resonance")) sim.noResonance = true;
    else return fprintf(stderr, "unknown argument: %s\n", argv[i]), 2;
  }
  setup();
  while (sim.now < until) {
    loop();
    sim.now++;
  }
  printf("%lu END\n", sim.now);
}
