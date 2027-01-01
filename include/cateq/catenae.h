#ifndef CATEQ_CATENAE_H
#define CATEQ_CATENAE_H

#include "cateq/graphic_eq.h"
#include <catenae/biquad_design.h>

namespace cateq {

// A catenae design holds at most eight rows. Keep these tables in series.
// from_table also requires host-supplied latency, tail and residue metadata.
using half_design = catenae::biquad_design<double, band_count / 2>;

struct cascade_tables {
    half_design::table_type low;
    half_design::table_type high;
};

[[nodiscard]] inline cascade_tables to_catenae_tables(const graphic_eq_design& design) noexcept {
    cascade_tables tables{};
    constexpr auto half = band_count / 2;
    for (std::size_t i = 0; i < band_count; ++i) {
        const auto& s = design.rows[i];
        auto& dest = i < half ? tables.low[i] : tables.high[i - half];
        dest = {s.b0, s.b1, s.b2, s.a1, s.a2};
    }
    return tables;
}

} // namespace cateq

#endif
