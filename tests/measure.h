#ifndef CATEQ_TESTS_MEASURE_H
#define CATEQ_TESTS_MEASURE_H

#include "cateq/graphic_eq.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>

namespace test {

using cateq::gains_db;
using cateq::graphic_eq_design;
using cateq::octave_grid;
using complex = std::complex<double>;
inline constexpr double pi = 3.14159265358979323846;
inline constexpr int rates[] = {44100, 48000, 88200, 96000, 176400, 192000};
inline constexpr octave_grid grids[] = {octave_grid::exact, octave_grid::iec};

inline void require(bool ok, const char* what) {
    if (!ok) {
        std::cerr << "FAIL " << what << '\n';
        std::exit(EXIT_FAILURE);
    }
}

inline graphic_eq_design fit(double rate, const gains_db& target, octave_grid grid) {
    const auto result = cateq::design_graphic_eq(rate, target, grid);
    require(result.has_value(), "unexpected design rejection");
    return *result;
}

// Evaluate the returned SOS directly, independently of the optimizer.
inline complex transfer(const cateq::section& s, complex z) {
    return (s.b0 + z * (s.b1 + z * s.b2)) / (1.0 + z * (s.a1 + z * s.a2));
}

inline complex response(const graphic_eq_design& design, double cycles) {
    const auto z = std::polar(1.0, -2.0 * pi * cycles);
    complex h{1.0, 0.0};
    for (const auto& s : design.rows) {
        h *= transfer(s, z);
    }
    return h;
}

inline double db(complex h) {
    const double value = 20.0 * std::log10(std::abs(h));
    require(std::isfinite(value), "non-finite response");
    return value;
}

struct score {
    double centers = 0.0;
    double overall = 0.0;
};

// No interpolated target is assumed between unequal sliders.
inline score measure(const graphic_eq_design& design, double rate,
                     const gains_db& target, int samples) {
    score result;
    for (std::size_t i = 0; i < target.size(); ++i) {
        const double f = design.centers_hz[i];
        auto error = [&](double hz) {
            return std::abs(db(response(design, hz / rate)) - target[i]);
        };
        result.centers = std::max(result.centers, error(f));
        if (i > 0 && target[i - 1] == target[i]) {
            const double lo = design.centers_hz[i - 1];
            for (int j = 1; j < samples - 1; ++j) {
                const double hz = lo * std::pow(f / lo, double(j) / (samples - 1));
                result.overall = std::max(result.overall, error(hz));
            }
        }
    }
    result.overall = std::max(result.overall, result.centers);
    return result;
}

} // namespace test

#endif
