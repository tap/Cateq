#ifndef CATEQ_GRAPHIC_EQ_H
#define CATEQ_GRAPHIC_EQ_H

#include <array>
#include <cstddef>
#include <optional>

namespace cateq {

inline constexpr std::size_t band_count = 10;
using gains_db = std::array<double, band_count>;

enum class octave_grid {
    exact,  // 31.25 * 2^i Hz, including 1 kHz and 16 kHz
    iec     // IEC 61260-1 base ten, 1000 * 10^(0.3 * (i - 5)) Hz
};

// H(z) = (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2).
// Each row contains its own scale. Use all rows once, in order.
struct section {
    double b0, b1, b2, a1, a2;
};

struct graphic_eq_design {
    std::array<double, band_count> centers_hz;
    gains_db section_gains_db; // Adjusted peak gains, not the slider values.
    std::array<section, band_count> rows;
};

// Control thread only. Fixed storage and 18 simultaneous feedback passes.
// Low band first. Returns nullopt for invalid inputs or an invalid fit.
// Rates 44100..192000 Hz, commands -12..+12 dB, all finite.
[[nodiscard]] std::optional<graphic_eq_design>
design_graphic_eq(double sample_rate_hz, const gains_db& target,
                  octave_grid grid = octave_grid::exact) noexcept;

} // namespace cateq

#endif
