// Stand-in for the Arduino core, just large enough to run the sketch on a computer.
// Time is simulated: it moves only when the sketch calls delay() or the simulator
// advances it, so a 30 s demo runs instantly and always with the same timing.
#pragma once
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <deque>
#include <string>
#include <utility>

#define F(text) text
#define HEX 16
#define LOW 0
#define HIGH 1
#define INPUT_PULLUP 2

struct Sim {
  unsigned long now = 0;                                   // ms
  std::deque<std::pair<unsigned long, char>> keys;         // characters sent to Serial
  std::deque<std::pair<unsigned long, unsigned long>> presses;  // button held from, until
  int buttonPin = -1;                                      // the pin set to INPUT_PULLUP
  bool calibrationFails = false, calibrationHangs = false, noResonance = false;
};
extern Sim sim;

inline unsigned long millis() { return sim.now; }
inline void delay(unsigned long ms) { sim.now += ms; }
inline void pinMode(int pin, int mode) {
  if (mode == INPUT_PULLUP) sim.buttonPin = pin;
}
inline int digitalRead(int pin) {
  for (auto &p : sim.presses)
    if (pin == sim.buttonPin && sim.now >= p.first && sim.now < p.second) return LOW;
  return HIGH;
}
inline void tone(int pin, int hz, int ms) { printf("%lu TONE %d %d %d\n", sim.now, pin, hz, ms); }

// Each finished line of Serial output becomes one "PRINT" line of the trace.
struct FakeSerial {
  std::string line;
  void begin(long) {}
  explicit operator bool() const { return true; }
  int available() { return !sim.keys.empty() && sim.keys.front().first <= sim.now; }
  int read() {
    if (!available()) return -1;
    char c = sim.keys.front().second;
    sim.keys.pop_front();
    return c;
  }
  void print(const char *s) { line += s; }
  void print(int v, int base = 10) {
    char b[32];
    snprintf(b, sizeof b, base == HEX ? "%X" : "%d", v);
    line += b;
  }
  void print(double v, int digits) {
    char b[32];
    snprintf(b, sizeof b, "%.*f", digits, v);
    line += b;
  }
  template <class T> void println(T v) { print(v); end(); }
  template <class T> void println(T v, int arg) { print(v, arg); end(); }
  void end() {
    printf("%lu PRINT %s\n", sim.now, line.c_str());
    line.clear();
  }
};
extern FakeSerial Serial;
