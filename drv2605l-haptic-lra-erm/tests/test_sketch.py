"""Tests for the haptic sketch, run on a computer with no board, driver or motor.

The sketch is compiled with an ordinary C++ compiler against small fakes of the Arduino
core and the Adafruit DRV2605 library (tests/fakes), once for each motor and board. The
tests then check the driver registers it writes, the sounds and the text it prints.
Run with:  python3 -m unittest discover -s tests
"""

import os
import re
import shutil
import subprocess
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SKETCH = os.path.join(HERE, "..", "DRV2605L_Haptic_LRA_ERM", "DRV2605L_Haptic_LRA_ERM.ino")

MODE, RTP, LIBRARY, WAVESEQ1, GO = 0x01, 0x02, 0x03, 0x04, 0x0C
RATEDV, CLAMPV, FEEDBACK, CONTROL1, CONTROL3, CONTROL4 = 0x16, 0x17, 0x1A, 0x1B, 0x1D, 0x1E
REALTIME, STANDBY = 0x05, 0x40
START = 5000  # ms; commands are sent after setup, which takes up to 3 s

programs = {}


def setUpModule():
    compiler = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise RuntimeError("these tests need a C++ compiler (g++ or clang++) on PATH, or CXX set to one")
    tmp = tempfile.TemporaryDirectory()
    unittest.addModuleCleanup(tmp.cleanup)
    with open(SKETCH, encoding="utf-8") as f:
        source = f.read()
    for motor, use_erm in (("ERM", "true"), ("LRA", "false")):
        # The motor is a constant in the sketch, so each choice is tested from a copy.
        text, n = re.subn(r"const bool USE_ERM = \w+;", f"const bool USE_ERM = {use_erm};", source)
        if n != 1:
            raise RuntimeError("expected one 'const bool USE_ERM = ...;' line in the sketch")
        copy = os.path.join(tmp.name, motor + ".ino")
        with open(copy, "w", encoding="utf-8") as f:
            f.write(text)
        for board, flags in (("ESP32", ["-DARDUINO_ARCH_ESP32"]), ("Uno", [])):
            exe = os.path.join(tmp.name, f"{motor}_{board}.exe")
            r = subprocess.run([compiler, "-std=c++11", "-Wall", *flags, f'-DSKETCH="{copy}"'.replace("\\", "/"),
                                "-I", os.path.join(HERE, "fakes"), os.path.join(HERE, "simulate.cpp"),
                                "-o", exe], capture_output=True, text=True)
            if r.returncode:
                raise RuntimeError(f"the sketch does not compile for {motor} on {board}:\n{r.stderr}")
            programs[motor, board] = exe


def simulate(motor, board, *args):
    r = subprocess.run([programs[motor, board], *args], capture_output=True, text=True, timeout=20, check=True)
    return r.stdout.splitlines()


class Run:
    """The trace of one simulated run."""

    def __init__(self, motor="ERM", board="ESP32", *args, until=START + 1000):
        self.writes, self.tones, self.prints = [], [], []
        for line in simulate(motor, board, f"until={until}", *args):
            t, kind, *rest = line.split(" ", 2)
            t = int(t)
            if kind == "WRITE":
                self.writes.append((t, *map(int, rest[0].split())))
            elif kind == "TONE":
                self.tones.append((t, *map(int, rest[0].split())))
            elif kind == "PRINT":
                self.prints.append((t, rest[0] if rest else ""))
        self.text = "\n".join(p for _, p in self.prints)

    def values(self, register, since=0):
        return [v for t, r, v in self.writes if r == register and t >= since]

    def last(self, register):
        return self.values(register)[-1]

    def drive(self):
        """(start ms, RTP value) for each strength set while playing in real time."""
        out, mode, rtp = [], None, 0
        for t, r, v in self.writes:
            if r == MODE:
                mode = v
            elif r == RTP:
                rtp = v
            else:
                continue
            if mode == REALTIME:
                out.append((t, rtp))
        return out

    def stopped_at(self):
        """Time of the last write, which must be standby with the drive at zero."""
        t, r, v = self.writes[-1]
        assert (r, v) == (MODE, STANDBY), f"last write was register {r} = {v}, not standby"
        assert self.last(RTP) == 0, "the drive value was left on"
        return t

    def time_of(self, text):
        return next(t for t, p in self.prints if text in p)


ALL = [(m, b) for m in ("ERM", "LRA") for b in ("ESP32", "Uno")]


class Setup(unittest.TestCase):
    def test_erm_registers(self):
        for board, clamp in (("ESP32", 0x8B), ("Uno", 0x99)):  # 3.0 V and 3.3 V full scale
            with self.subTest(board=board):
                run = Run("ERM", board)
                self.assertEqual(run.last(CLAMPV), clamp)
                self.assertEqual(run.last(FEEDBACK) & 0x80, 0)          # ERM mode
                self.assertEqual(run.last(CONTROL3) & 0x20, 0x20)       # ERM open loop
                self.assertEqual(run.last(CONTROL3) & 0x08, 0)          # signed RTP data
                self.assertEqual(run.last(LIBRARY), 2)
                self.assertIn(f"OD_CLAMP = 0x{clamp:X}", run.text)

    def test_lra_registers(self):
        run = Run("LRA")
        self.assertEqual(run.last(RATEDV), 0x2F)                # 1.2 V rms at 240 Hz
        self.assertEqual(run.last(CLAMPV), 0x50)                # 1.70 V peak
        self.assertEqual(run.last(CONTROL1) & 0x1F, 16)         # half of a 240 Hz period
        self.assertEqual(run.last(FEEDBACK) & 0x80, 0x80)       # LRA mode
        self.assertEqual(run.last(CONTROL3) & 0x01, 0)          # LRA closed loop
        self.assertEqual(run.last(LIBRARY), 6)
        self.assertIn("Calibration passed.", run.text)

    def test_ends_in_standby(self):
        for motor, board in ALL:
            with self.subTest(motor=motor, board=board):
                Run(motor, board).stopped_at()

    def test_failed_calibration_is_reported(self):
        for fault in ("calibration-fails", "calibration-hangs"):
            with self.subTest(fault=fault):
                run = Run("LRA", "ESP32", fault)
                self.assertIn("Calibration FAILED", run.text)
                self.assertNotIn("Calibration passed", run.text)
                self.assertIn("Send: c = click", run.text)      # carries on to the menu
                run.stopped_at()


class Strength(unittest.TestCase):
    def test_strength_scale(self):
        for motor, board in ALL:
            with self.subTest(motor=motor, board=board):
                rtp = [int(v) for v in simulate(motor, board, "strengths")]
                self.assertEqual(rtp[0], 0)
                self.assertEqual(rtp[100], 127)                 # signed full scale; 128+ would reverse
                self.assertEqual(rtp, sorted(rtp))
                if motor == "LRA":
                    self.assertEqual(rtp[50], 64)               # half of full scale

    def test_erm_never_drops_below_its_minimum_voltage(self):
        for board, full in (("ESP32", 3.0), ("Uno", 3.3)):
            with self.subTest(board=board):
                rtp = [int(v) for v in simulate("ERM", board, "strengths")]
                self.assertAlmostEqual(rtp[1] / 127 * full, 2.0, delta=0.03)
                self.assertAlmostEqual(rtp[50] / 127 * full, (2.0 + full) / 2, delta=0.02)


class Commands(unittest.TestCase):
    def test_breath_rises_4_s_then_falls_6_s(self):
        for motor, board in ALL:
            with self.subTest(motor=motor, board=board):
                run = Run(motor, board, f"key=r@{START}", until=START + 12000)
                drive = [(t - START, v) for t, v in run.drive() if t >= START]
                peak = max(v for _, v in drive)
                self.assertEqual(peak, 127)
                up = [v for t, v in drive if t < 4000]
                down = [v for t, v in drive if 4000 <= t < 10000]
                self.assertEqual(up, sorted(up))
                self.assertEqual(down, sorted(down, reverse=True))
                self.assertLess(up[0], peak)
                self.assertEqual(up[0], down[-1])               # ends at the strength it began with
                self.assertAlmostEqual(run.stopped_at() - START, 10000, delta=150)

    def test_buzz(self):
        for key, strength in (("b", 100), ("h", 50)):
            for motor, board in ALL:
                with self.subTest(key=key, motor=motor, board=board):
                    expected = int(simulate(motor, board, "strengths")[strength])
                    run = Run(motor, board, f"key={key}@{START}", until=START + 3000)
                    on = [(t, v) for t, v in run.drive() if t >= START and v]
                    self.assertEqual({v for _, v in on}, {expected})
                    self.assertAlmostEqual(run.stopped_at() - START, 1000, delta=150)

    def test_click_plays_effect_1_and_returns_to_standby(self):
        run = Run("ERM", "ESP32", f"key=c@{START}")
        self.assertEqual(run.values(WAVESEQ1, START), [1])
        self.assertEqual(run.values(GO, START), [1])
        self.assertEqual(run.values(MODE, START), [0x00, STANDBY])

    def test_demo_is_three_breaths_between_chimes(self):
        for board, pin in (("ESP32", 18), ("Uno", 8)):
            with self.subTest(board=board):
                run = Run("ERM", board, f"key=d@{START}", until=START + 35000)
                self.assertEqual([(p, hz) for _, p, hz, _ in run.tones],
                                 [(pin, 1568), (pin, 2093), (pin, 2093), (pin, 1568)])
                self.assertEqual(run.values(MODE, START).count(STANDBY), 3)
                self.assertAlmostEqual(run.time_of("Demo done") - START, 30000, delta=1500)

    def test_s_stops_a_breath(self):
        for motor in ("ERM", "LRA"):
            with self.subTest(motor=motor):
                run = Run(motor, "ESP32", f"key=r@{START}", f"key=s@{START + 2000}", until=START + 12000)
                self.assertAlmostEqual(run.stopped_at() - START, 2000, delta=150)

    def test_erm_start_voltage_sweep(self):
        for board, full in (("ESP32", 3.0), ("Uno", 3.3)):
            with self.subTest(board=board):
                run = Run("ERM", board, f"key=f@{START}", until=START + 20000)
                steps = [float(p[:-2]) for _, p in run.prints if re.fullmatch(r"\d\.\d V", p)]
                self.assertEqual(steps, [n / 10 for n in range(10, round(full * 10) + 1)])
                self.assertIn("Sweep done", run.text)
                run.stopped_at()

    def test_sweep_can_be_stopped(self):
        run = Run("ERM", "ESP32", f"key=f@{START}", f"key=s@{START + 1000}", until=START + 20000)
        self.assertNotIn("Sweep done", run.text)
        self.assertAlmostEqual(run.stopped_at() - START, 1000, delta=150)

    def test_lra_resonance(self):
        run = Run("LRA", "ESP32", f"key=f@{START}")
        self.assertIn("Resonance: 241.8 Hz", run.text)
        run.stopped_at()
        run = Run("LRA", "ESP32", f"key=f@{START}", "no-resonance")
        self.assertIn("No reading", run.text)

    def test_recalibrate_is_lra_only(self):
        self.assertIn("Not needed", Run("ERM", "ESP32", f"key=x@{START}").text)
        run = Run("LRA", "ESP32", f"key=x@{START}", until=START + 3000)
        self.assertEqual(run.text.count("Calibration passed."), 2)

    def test_unknown_keys_do_nothing(self):
        run = Run("ERM", "ESP32", f"key=z@{START}", f"key=\n@{START + 1}")
        self.assertEqual([w for w in run.writes if w[0] >= START], [])


class Button(unittest.TestCase):
    def test_press_starts_and_second_press_stops_the_demo(self):
        run = Run("ERM", "ESP32", f"press={START}-{START + 100}",
                  f"press={START + 3000}-{START + 3100}", until=START + 40000)
        self.assertEqual(run.text.count("Demo session"), 1)
        self.assertNotIn("Demo done", run.text)
        self.assertAlmostEqual(run.stopped_at() - START, 3000, delta=250)

    def test_contact_bounce_is_ignored(self):
        run = Run("ERM", "ESP32", *(f"press={t}-{t + 5}" for t in range(START, START + 50, 10)))
        self.assertNotIn("Demo session", run.text)


class Safety(unittest.TestCase):
    def test_every_command_keeps_the_driver_within_limits(self):
        for motor, board in ALL:
            for key in "cbhrdfxts?":
                with self.subTest(motor=motor, board=board, key=key):
                    run = Run(motor, board, f"key={key}@{START}", until=START + 40000)
                    self.assertLessEqual(max(run.values(RTP)), 127)
                    # Bit 0 of Control4 permanently burns the settings into the chip.
                    self.assertFalse([v for v in run.values(CONTROL4) if v & 0x01])
                    run.stopped_at()


if __name__ == "__main__":
    unittest.main()
