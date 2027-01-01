#include "cateq/catenae.h"
#include "measure.h"
#include <catenae/biquad.h>

using namespace test;

namespace {

void impulse(int rate, octave_grid grid) {
    constexpr gains_db target{12, 12, -12, -12, -12, 12, -12, -12, 12, 12};
    const auto design = fit(rate, target, grid);
    const auto tables = cateq::to_catenae_tables(design);

    // Only exercise run(). Dummy numbers are local to this test and must
    // never be used to schedule a tail or report latency in an application.
    using stage = catenae::biquad<double, 1, 5>;
    const stage low{cateq::half_design::from_table(tables.low, {})};
    const stage high{cateq::half_design::from_table(tables.high, {})};
    stage::state a{}, b{};
    stage::workspace work{};
    std::array<double, 251> block{};
    std::array<complex, cateq::band_count> z{}, phase{}, sum{};
    for (std::size_t i = 0; i < z.size(); ++i) {
        z[i] = std::polar(1.0, -2 * pi * design.centers_hz[i] / rate);
    }
    phase.fill(1.0);
    block[0] = 1.0;
    for (std::size_t start = 0; start < 2u * static_cast<unsigned>(rate); start += block.size()) {
        require(low.run(a, work, block, block) == block.size(), "low frames");
        require(high.run(b, work, block, block) == block.size(), "high frames");
        for (const auto value : block) {
            for (std::size_t i = 0; i < z.size(); ++i) {
                sum[i] += phase[i] * value;
                phase[i] *= z[i];
            }
        }
        block.fill(0.0);
    }
    for (std::size_t i = 0; i < z.size(); ++i) {
        const auto expected = response(design, design.centers_hz[i] / rate);
        require(std::abs(sum[i] - expected) < 1e-6, "catenae complex impulse response");
    }
}

} // namespace

int main() {
    for (int rate : rates) {
        for (auto grid : grids) {
            impulse(rate, grid);
        }
    }
}
