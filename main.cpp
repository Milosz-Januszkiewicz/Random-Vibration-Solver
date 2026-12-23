// Dynamic response of a preloaded mass-spring-damper with a rigid stop.
// x >= 0; m*x'' + c*x' + k*x = m*a(t) - F0 + R.
// x is relative to the moving base. Positive a(t) produces a positive inertial load.
// R is the unilateral contact reaction. Impacts have restitution e = 0.
// Gravity is omitted; all parameters use SI units.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

struct State {
    double x;  // m
    double v;  // m/s
};

// Exact solution of m*x'' + c*x' + k*x = constant for 0 <= zeta < 1.
State advance(State start, double dt, double equilibrium, double omega,
              double decayRate, double dampedOmega) {
    const double angle = dampedOmega * dt;
    const double sine = std::sin(angle) / dampedOmega;
    const double cosine = std::cos(angle);
    const double halfSine = std::sin(angle / 2.0);
    const double decay = std::exp(-decayRate * dt);
    const double distance = equilibrium - start.x;
    const double stepResponse = -std::expm1(-decayRate * dt)
        + decay * (2.0 * halfSine * halfSine - decayRate * sine);
    return {
        start.x + distance * stepResponse + decay * start.v * sine,
        decay * (start.v * (cosine - decayRate * sine)
                 + omega * omega * distance * sine)
    };
}

double number(const char* argument) {
    const std::string input(argument);
    std::size_t end;
    const double value = std::stod(input, &end);
    if (end != input.size() || !std::isfinite(value)) {
        throw std::invalid_argument("Parameters must be finite numbers.");
    }
    return value;
}

// One constant-load step with a rigid unilateral stop at x = 0.
State randomStep(State start, double dt, double equilibrium, double omega,
                 double decayRate, double dampedOmega, std::size_t& openings) {
    if (start.x == 0.0 && start.v == 0.0) {
        if (equilibrium <= 0.0) {
            return start;
        }
        ++openings;
        return advance(start, dt, equilibrium, omega, decayRate, dampedOmega);
    }

    const auto at = [&](double elapsed) {
        return advance(start, elapsed, equilibrium, omega, decayRate, dampedOmega);
    };
    const State end = at(dt);
    double right = dt;
    if (end.x > 0.0) {
        if (start.v >= 0.0 || end.v <= 0.0) {
            return end;
        }
        // Check whether an interior minimum crosses the stop.
        double left = 0.0;
        for (int i = 0; i < 32; ++i) {
            const double mid = (left + right) / 2.0;
            if (at(mid).v < 0.0) {
                left = mid;
            } else {
                right = mid;
            }
        }
        if (at(right).x > 0.0) {
            return end;
        }
    }

    double left = 0.0;
    for (int i = 0; i < 32; ++i) {
        const double mid = (left + right) / 2.0;
        if (at(mid).x > 0.0) {
            left = mid;
        } else {
            right = mid;
        }
    }
    const State seated{0.0, 0.0};
    if (equilibrium > 0.0 && right < dt) {
        ++openings;
        return advance(seated, dt - right, equilibrium, omega, decayRate, dampedOmega);
    }
    return seated;
}

void runRandom(int argc, char* argv[]) {
    if (argc != 8) {
        throw std::invalid_argument("Usage: solver file mass stiffness preload dt damping_ratio output_stride");
    }

    const double mass = number(argv[2]);
    const double stiffness = number(argv[3]);
    const double preload = number(argv[4]);
    const double dt = number(argv[5]);
    const double dampingRatio = number(argv[6]);
    const double outputStride = number(argv[7]);
    if (mass <= 0.0 || stiffness <= 0.0 || preload <= 0.0 || dt <= 0.0 ||
        dampingRatio < 0.0 || dampingRatio >= 1.0 ||
        outputStride < 1.0 || outputStride > 1e9 || std::floor(outputStride) != outputStride) {
        throw std::invalid_argument("Invalid random-mode parameters.");
    }
    const double omega = std::sqrt(stiffness / mass);
    if (!std::isfinite(omega) || omega <= 0.0 || dt * omega > std::acos(-1.0) / 10.0) {
        throw std::invalid_argument("Use at least 20 steps per natural period.");
    }
    const double decayRate = dampingRatio * omega;
    const double dampedOmega = omega * std::sqrt(1.0 - dampingRatio * dampingRatio);
    const auto stride = static_cast<std::size_t>(outputStride);

    std::ifstream input(argv[1], std::ios::binary);
    double previous;
    if (!input.read(reinterpret_cast<char*>(&previous), sizeof(previous)) ||
        !std::isfinite(previous)) {
        throw std::runtime_error("Missing or invalid first acceleration sample.");
    }
    std::cout << std::setprecision(17) << "time_s,peak_x_m\n0,0\n";
    State state{0.0, 0.0};
    std::size_t step = 0;
    std::size_t openings = 0;
    double blockPeak = 0.0;
    double acceleration;
    while (input.read(reinterpret_cast<char*>(&acceleration), sizeof(acceleration))) {
        if (!std::isfinite(acceleration)) {
            throw std::runtime_error("Non-finite acceleration sample.");
        }
        // Positive base excitation acts in the opening direction.
        const double midpointAcceleration = 0.5 * (previous + acceleration);
        const double equilibrium = (mass * midpointAcceleration - preload) / stiffness;
        state = randomStep(state, dt, equilibrium, omega, decayRate, dampedOmega,
                           openings);
        blockPeak = std::max(blockPeak, state.x);
        previous = acceleration;
        ++step;
        if (step % stride == 0) {
            std::cout << step * dt << ',' << blockPeak << '\n';
            blockPeak = 0.0;
        }
    }
    if (!input.eof() || input.gcount() != 0 || step == 0) {
        throw std::runtime_error("Incomplete or corrupt acceleration file.");
    }
    if (step % stride != 0) {
        std::cout << step * dt << ',' << blockPeak << '\n';
    }
    std::cerr << "Number of lift-offs: " << openings << '\n';
}

int main(int argc, char* argv[]) {
    try {
        runRandom(argc, argv);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
