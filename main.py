"""Dynamic response of a preloaded mass-spring-damper with a unilateral stop.

Python generates excitation and plots results; C++ solves the motion.
All default values are illustrative, not experimental data.
Requirements: Python 3, numpy, matplotlib and g++ (C++17) on PATH.
Run: python main.py
"""

import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np


# ==================== MODEL PARAMETERS ====================
MASS_KG = 0.05
STIFFNESS_N_M = 12_000.0
PRELOAD_N = 4.0
DAMPING_RATIO = 0.05  # Fraction of critical damping, 0 <= zeta < 1.
G0 = 9.80665         # Standard gravitational acceleration [m/s^2].

# Illustrative one-sided acceleration PSD [g^2/Hz].
# Interpolation between breakpoints is logarithmic on both axes.
PSD_FREQ_HZ = np.array([10.0, 50.0, 150.0, 500.0])
PSD_G2_HZ = np.array([0.015, 0.10, 0.10, 0.012])
RANDOM_GRMS = 5.0    # Target RMS; None uses the PSD without rescaling.
RANDOM_DURATION_S = 10.0
RANDOM_STEP_S = 0.00005
RANDOM_SEED = 42     # Use None for a new random realization on each run.
RANDOM_PLOT_STRIDE = 20  # Number of integration steps per plotted window.


def random_acceleration():
    """Synthesize a time history through inverse FFT and random phases."""
    n = round(RANDOM_DURATION_S / RANDOM_STEP_S)
    if n < 2 or not (0 < PSD_FREQ_HZ[0] < PSD_FREQ_HZ[-1] < 0.5 / RANDOM_STEP_S):
        raise ValueError("Check simulation duration, frequency band and time step.")
    if (len(PSD_FREQ_HZ) != len(PSD_G2_HZ)
            or np.any(np.diff(PSD_FREQ_HZ) <= 0)
            or np.any(PSD_G2_HZ <= 0)):
        raise ValueError("PSD breakpoints must have increasing frequencies and positive values.")
    df = 1.0 / (n * RANDOM_STEP_S)
    first = math.ceil(PSD_FREQ_HZ[0] / df)
    last = math.floor(PSD_FREQ_HZ[-1] / df)
    if last < first:
        raise ValueError("Simulation is too short for the selected frequency band.")

    frequencies = np.arange(first, last + 1) * df
    psd = np.exp(np.interp(np.log(frequencies),
                           np.log(PSD_FREQ_HZ), np.log(PSD_G2_HZ)))
    amplitudes = np.sqrt(2.0 * psd * df)
    phases = np.random.default_rng(RANDOM_SEED).uniform(0, 2 * np.pi, len(frequencies))

    spectrum = np.zeros(n // 2 + 1, dtype=np.complex128)
    spectrum[first:last + 1] = (n / 2) * amplitudes * np.exp(1j * phases)
    acceleration_g = np.fft.irfft(spectrum, n=n)
    rms = np.linalg.norm(acceleration_g) / np.sqrt(n)
    print(f"RMS from PSD: {rms:.3f} g")
    if RANDOM_GRMS is not None:
        if RANDOM_GRMS <= 0:
            raise ValueError("Target RMS must be positive.")
        acceleration_g *= RANDOM_GRMS / rms
    print(f"Excitation RMS: {np.linalg.norm(acceleration_g) / np.sqrt(n):.3f} g")
    print(f"Acceleration range: {acceleration_g.min():.2f} to {acceleration_g.max():.2f} g")
    return acceleration_g * G0


def run_solver(executable, *args):
    """Run the C++ solver and parse its CSV output."""
    result = subprocess.run(
        [str(executable), *map(str, args)],
        check=True, stdout=subprocess.PIPE, text=True,
    )
    return list(csv.DictReader(result.stdout.splitlines()))


def simulate_random(executable, directory):
    acceleration = random_acceleration()
    file_path = Path(directory) / "acceleration.bin"
    # Binary float64 data in m/s^2. Append the periodic endpoint of the IFFT.
    with file_path.open("wb") as file:
        acceleration.astype(np.float64, copy=False).tofile(file)
        acceleration[:1].tofile(file)

    samples = run_solver(
        executable, file_path, MASS_KG, STIFFNESS_N_M,
        PRELOAD_N, RANDOM_STEP_S, DAMPING_RATIO, RANDOM_PLOT_STRIDE,
    )
    time_s = np.array([float(s["time_s"]) for s in samples])
    position_mm = np.array([1000 * float(s["peak_x_m"]) for s in samples])

    threshold_g = PRELOAD_N / (MASS_KG * G0)
    print(f"Lift-off threshold: {threshold_g:.3f} g")
    print(f"Maximum sampled displacement: {position_mm.max():.6f} mm")

    # Plot min/max envelopes rather than drawing every input sample.
    starts = np.arange(0, acceleration.size, RANDOM_PLOT_STRIDE)
    ends = np.minimum(starts + RANDOM_PLOT_STRIDE, acceleration.size)
    block_time_s = (starts + ends) * RANDOM_STEP_S / 2
    lows_g = np.minimum.reduceat(acceleration, starts) / G0
    highs_g = np.maximum.reduceat(acceleration, starts) / G0

    fig, (accel_axis, position_axis) = plt.subplots(
        2, 1, sharex=True, figsize=(11, 6), layout="constrained"
    )
    accel_axis.fill_between(block_time_s, lows_g, highs_g, label="Min–max envelope")
    accel_axis.axhline(threshold_g, color="tab:red", linestyle="--",
                       label="Lift-off threshold")
    accel_axis.set_ylabel("Base acceleration [g]")
    accel_axis.legend()
    position_axis.plot(time_s, position_mm)
    position_axis.set(xlabel="Time [s]", ylabel="Peak displacement per window [mm]")
    for axis in (accel_axis, position_axis):
        axis.grid(alpha=0.3)


def main():
    source = Path(__file__).resolve().with_name("main.cpp")
    executable_name = "solver.exe" if sys.platform == "win32" else "solver"
    with TemporaryDirectory() as directory:
        executable = Path(directory) / executable_name
        subprocess.run(["g++", "-std=c++17", "-O2", str(source), "-o", str(executable)],
                       check=True)
        simulate_random(executable, directory)
    plt.show()


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError:
        sys.exit("Compiler not found. Make sure g++ is installed and on PATH.")
    except subprocess.CalledProcessError as error:
        sys.exit(f"Compilation or solver execution failed (exit code {error.returncode}).")
