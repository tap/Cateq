#include "cateq/graphic_eq.h"

#include <algorithm>
#include <cmath>

namespace cateq {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double db_to_log_power = 0.23025850929940456840; // ln(10) / 10
constexpr double lower_octave_fraction = 0.30;
constexpr double midpoint_weight = 0.30;
constexpr double step = 0.37;
constexpr int passes = 18;

double square(double x) noexcept {
    return x * x;
}

// In the bilinear variable x = tan^2(pi*f/fs), anchor the peak and its
// lower octave. The analog bell at fs/2 sets the high-frequency boundary.
struct tuning {
    double peak;
    double lower;
    double nyquist_distance;
};

tuning tune(double center, double rate) noexcept {
    const double angle = pi * center / rate;
    const double ratio = 0.5 * rate / center;
    return {square(std::tan(angle)), square(std::tan(0.5 * angle)),
            square(ratio - 1.0 / ratio)};
}

bool stable(const section& s) noexcept {
    // Jury conditions for both poles and zeros, after normalization.
    return std::isfinite(s.b0) && s.b0 > 0.0 && std::abs(s.b2) < s.b0
        && std::abs(s.b1) < s.b0 + s.b2
        && std::abs(s.a2) < 1.0 && std::abs(s.a1) < 1.0 + s.a2;
}

bool make_section(const tuning& t, double gain, section& row) noexcept {
    if (!std::isfinite(gain) || std::abs(gain) > 24.0) {
        return false;
    }
    if (std::abs(gain) < 1e-10) {
        row = {1.0, 0.0, 0.0, 0.0, 0.0};
        return true;
    }

    // Power increments avoid subtracting two rounded values near unity.
    // Derive the boost once. Its reciprocal gives the matching cut.
    const double z = db_to_log_power * std::abs(gain);
    const double p = std::expm1(z);
    const double r = std::expm1(lower_octave_fraction * z);
    const double beta = 2.25 * r / (p - r);
    const double sum = t.nyquist_distance + beta;
    const double alpha = t.nyquist_distance / sum;
    const double n = std::sqrt(1.0 + p * beta / sum);
    const double u = t.peak * std::sqrt(alpha);

    // Choose the denominator power at the lower octave for a stationary
    // peak, then solve for the two positive damping terms (docs/design.md).
    const double power = alpha * p / (p - r) * square(t.peak - t.lower);
    const double a2 = (power - square(u - t.lower)) / t.lower;
    const double b2 = ((1.0 + r) * power - square(u - n * t.lower)) / t.lower;
    if (!(a2 > 0.0 && b2 > 0.0)) {
        return false;
    }
    const double a = std::sqrt(a2);
    const double b = std::sqrt(b2);
    std::array<double, 3> num{n + u + b, 2.0 * (u - n), n + u - b};
    std::array<double, 3> den{1.0 + u + a, 2.0 * (u - 1.0), 1.0 + u - a};
    if (gain < 0.0) {
        num.swap(den);
    }
    row = {num[0] / den[0], num[1] / den[0], num[2] / den[0],
           den[1] / den[0], den[2] / den[0]};
    return stable(row);
}

// Rotate each polynomial by exp(j*w) before taking its squared magnitude.
// Evaluating the rounded output rows keeps the fit tied to the actual filter.
struct probe {
    double cosine, sine;

    double power(double first, double middle, double last) const noexcept {
        return square((first + last) * cosine + middle) + square((first - last) * sine);
    }

    double response_db(const graphic_eq_design& design) const noexcept {
        double product = 1.0;
        for (const auto& row : design.rows) {
            product *= power(row.b0, row.b1, row.b2) / power(1.0, row.a1, row.a2);
        }
        return 10.0 * std::log10(product);
    }
};

probe at(double hz, double rate) noexcept {
    const double w = 2.0 * pi * hz / rate;
    return {std::cos(w), std::sin(w)};
}

} // namespace

std::optional<graphic_eq_design>
design_graphic_eq(double sample_rate_hz, const gains_db& target, octave_grid grid) noexcept {
    if (!(sample_rate_hz >= 44100.0 && sample_rate_hz <= 192000.0)
        || (grid != octave_grid::exact && grid != octave_grid::iec)) {
        return std::nullopt;
    }
    for (double gain : target) {
        if (!(gain >= -12.0 && gain <= 12.0)) {
            return std::nullopt;
        }
    }

    graphic_eq_design design{};
    design.section_gains_db = target;
    std::array<tuning, band_count> bands{};
    std::array<probe, band_count> centers{};
    std::array<probe, band_count - 1> mids{};
    std::array<double, band_count - 1> weights{};
    for (std::size_t i = 0; i < band_count; ++i) {
        const double hz = grid == octave_grid::exact
            ? 31.25 * static_cast<double>(1u << i)
            : 1000.0 * std::pow(10.0, 0.3 * (static_cast<double>(i) - 5.0));
        design.centers_hz[i] = hz;
        bands[i] = tune(hz, sample_rate_hz);
        centers[i] = at(hz, sample_rate_hz);
        if (i > 0) {
            mids[i - 1] = at(std::sqrt(hz * design.centers_hz[i - 1]), sample_rate_hz);
            // Only constrain a midpoint when the neighbors are nearly level.
            const double slope = std::abs(target[i] - target[i - 1]);
            weights[i - 1] = midpoint_weight * std::max(0.0, 1.0 - slope / 6.0);
        }
    }

    for (int pass = 0; pass <= passes; ++pass) {
        for (std::size_t i = 0; i < band_count; ++i) {
            if (!make_section(bands[i], design.section_gains_db[i], design.rows[i])) {
                return std::nullopt;
            }
        }
        if (pass == passes) {
            break; // The final rows must reflect the last update.
        }

        gains_db errors{};
        for (std::size_t i = 0; i < band_count; ++i) {
            errors[i] = target[i] - centers[i].response_db(design);
        }
        for (std::size_t i = 0; i < mids.size(); ++i) {
            if (weights[i] > 0.0) {
                const double wanted = 0.5 * (target[i] + target[i + 1]);
                const double correction = weights[i] * (wanted - mids[i].response_db(design));
                errors[i] += correction;
                errors[i + 1] += correction;
            }
        }
        for (std::size_t i = 0; i < band_count; ++i) {
            design.section_gains_db[i] += step * errors[i];
        }
    }
    return design;
}

} // namespace cateq
