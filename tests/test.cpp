#include "measure.h"

#include <limits>

using namespace test;

namespace {

void rejected_inputs() {
    using cateq::design_graphic_eq;
    constexpr auto inf = std::numeric_limits<double>::infinity();
    constexpr auto nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto rate : {-inf, 0.0, 32000.0, 44099.99, 192000.01, inf, nan}) {
        require(!design_graphic_eq(rate, {}), "bad sample rate");
    }
    gains_db target{};
    for (double& g : target) {
        for (const auto value : {-inf, -12.0001, 12.0001, inf, nan}) {
            g = value;
            require(!design_graphic_eq(48000.0, target), "bad slider");
        }
        g = 0.0;
    }
    require(!design_graphic_eq(48000.0, {}, static_cast<octave_grid>(7)), "bad grid");
}

void identity(int rate, octave_grid grid) {
    const auto design = fit(rate, {}, grid);
    for (std::size_t i = 0; i < design.rows.size(); ++i) {
        const auto& s = design.rows[i];
        require(s.b0 == 1 && s.b1 == 0 && s.b2 == 0 && s.a1 == 0 && s.a2 == 0, "identity");
        const double hz = grid == octave_grid::exact
            ? std::ldexp(31.25, static_cast<int>(i))
            : 1000 * std::exp((double(i) - 5) * 0.3 * std::log(10.0));
        require(std::abs(design.centers_hz[i] - hz) < 1e-8, "grid mismatch");
    }
}

void verify_rows(const graphic_eq_design& design, int rate) {
    for (std::size_t i = 0; i < design.rows.size(); ++i) {
        const auto& s = design.rows[i];
        const auto g = design.section_gains_db[i];
        const auto freq = design.centers_hz[i] / rate;
        const auto pole_delta = std::sqrt(complex{s.a1 * s.a1 - 4.0 * s.a2, 0.0});
        require(std::abs(-s.a1 + pole_delta) < 2 && std::abs(-s.a1 - pole_delta) < 2,
                "unstable pole");
        auto gain = [&](double f) {
            return db(transfer(s, std::polar(1.0, -2 * pi * f)));
        };
        require(std::abs(gain(0)) < 1e-6, "DC gain");
        require(std::abs(gain(freq) - g) < 1e-6, "peak gain");
        require(std::abs(gain(freq / 2) - 0.30 * g) < 1e-6, "lower octave gain");
        if (std::abs(g) > 1e-5) {
            const double peak = std::pow(10.0, g / 10.0);
            const double lower = std::pow(10.0, 0.30 * g / 10.0);
            const double beta = 2.25 * (lower - 1) / (peak - lower);
            const double y = 0.5 / freq;
            const double distance = (y - 1 / y) * (y - 1 / y);
            const double nyquist = 10 * std::log10((distance + beta * peak) / (distance + beta));
            require(std::abs(gain(0.5) - nyquist) < 1e-6, "Nyquist tuning");
        }
    }
}

void sweep(int rate, octave_grid grid) {
    identity(rate, grid);
    for (std::size_t i = 0; i < cateq::band_count; ++i) {
        for (double gain : {1e-15, 1e-10, 1e-7, 0.01, 1.0, 6.0, 12.0}) {
            gains_db target{};
            target[i] = gain;
            const auto boost = fit(rate, target, grid);
            verify_rows(boost, rate);
            const auto score = measure(boost, rate, target, 33);
            require(score.overall < 0.6 && score.overall <= gain + 1e-7, "one-band error");
            target[i] = -gain;
            const auto cut = fit(rate, target, grid);
            verify_rows(cut, rate);
            for (double f : boost.centers_hz) {
                const complex h = response(boost, f / rate) * response(cut, f / rate);
                require(std::abs(h - 1.0) < 1e-6, "opposite targets are not reciprocal");
            }
        }
    }

    // Interior plateau with more error than the binary corner set.
    constexpr gains_db mixed{-12, 12, 12, -1.15, -1.15, 12, 12, -12, 0, 0};
    const auto design = fit(rate, mixed, grid);
    verify_rows(design, rate);
    require(measure(design, rate, mixed, 500).overall < 0.85, "interior plateau");
}

} // namespace

int main() {
    rejected_inputs();
    for (int rate : rates) {
        for (auto grid : grids) {
            sweep(rate, grid);
        }
    }
}
