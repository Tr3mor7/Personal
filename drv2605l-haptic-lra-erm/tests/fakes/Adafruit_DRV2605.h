// Stand-in for the Adafruit DRV2605 Library plus the chip behind it. Register names,
// addresses and what each method writes follow the real library. Every register write
// is printed as a "WRITE" line of the trace.
#pragma once
#include "Arduino.h"

#define DRV2605_REG_STATUS 0x00
#define DRV2605_REG_MODE 0x01
#define DRV2605_MODE_INTTRIG 0x00
#define DRV2605_MODE_REALTIME 0x05
#define DRV2605_MODE_AUTOCAL 0x07
#define DRV2605_REG_RTPIN 0x02
#define DRV2605_REG_LIBRARY 0x03
#define DRV2605_REG_WAVESEQ1 0x04
#define DRV2605_REG_GO 0x0C
#define DRV2605_REG_RATEDV 0x16
#define DRV2605_REG_CLAMPV 0x17
#define DRV2605_REG_AUTOCALCOMP 0x18
#define DRV2605_REG_AUTOCALEMP 0x19
#define DRV2605_REG_FEEDBACK 0x1A
#define DRV2605_REG_CONTROL1 0x1B
#define DRV2605_REG_CONTROL2 0x1C
#define DRV2605_REG_CONTROL3 0x1D
#define DRV2605_REG_CONTROL4 0x1E
#define DRV2605_REG_LRARESON 0x22

class Adafruit_DRV2605 {
  uint8_t reg[0x23] = {};
  unsigned long goEnds = 0;

public:
  bool begin() {
    writeRegister8(DRV2605_REG_MODE, 0x00);
    writeRegister8(DRV2605_REG_RTPIN, 0x00);
    useERM();
    writeRegister8(DRV2605_REG_CONTROL3, reg[DRV2605_REG_CONTROL3] | 0x20);
    return true;
  }
  void writeRegister8(uint8_t r, uint8_t v) {
    printf("%lu WRITE %d %d\n", sim.now, r, v);
    reg[r] = v;
    if (r == DRV2605_REG_GO && v == 1) {
      bool calibrating = reg[DRV2605_REG_MODE] == DRV2605_MODE_AUTOCAL;
      goEnds = sim.now + (calibrating ? 1000 : 150);
      if (calibrating) reg[DRV2605_REG_STATUS] = sim.calibrationFails ? 0x08 : 0x00;
    }
  }
  uint8_t readRegister8(uint8_t r) {
    if (r == DRV2605_REG_GO) {  // GO clears itself when playback or calibration ends
      bool hung = sim.calibrationHangs && reg[DRV2605_REG_MODE] == DRV2605_MODE_AUTOCAL;
      if (sim.now >= goEnds && !hung) reg[r] = 0;
    }
    if (r == DRV2605_REG_LRARESON) {  // valid only while the motor is being driven
      bool driven = reg[DRV2605_REG_MODE] == DRV2605_MODE_REALTIME && reg[DRV2605_REG_RTPIN];
      return driven && !sim.noResonance ? 42 : 0;  // 42 x 98.46 us -> 241.8 Hz
    }
    return reg[r];
  }
  void setWaveform(uint8_t slot, uint8_t w) { writeRegister8(DRV2605_REG_WAVESEQ1 + slot, w); }
  void selectLibrary(uint8_t lib) { writeRegister8(DRV2605_REG_LIBRARY, lib); }
  void go() { writeRegister8(DRV2605_REG_GO, 1); }
  void stop() { writeRegister8(DRV2605_REG_GO, 0); }
  void setMode(uint8_t m) { writeRegister8(DRV2605_REG_MODE, m); }
  void setRealtimeValue(uint8_t v) { writeRegister8(DRV2605_REG_RTPIN, v); }
  void useERM() { writeRegister8(DRV2605_REG_FEEDBACK, reg[DRV2605_REG_FEEDBACK] & 0x7F); }
  void useLRA() { writeRegister8(DRV2605_REG_FEEDBACK, reg[DRV2605_REG_FEEDBACK] | 0x80); }
};
