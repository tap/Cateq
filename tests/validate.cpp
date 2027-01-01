#include "measure.h"

#include <fstream>
#include <iomanip>
#include <random>

using namespace test;

namespace {

gains_db corner(unsigned preset) {
    gains_db target{};
    for (std::size_t i = 0; i < target.size(); ++i) {
        target[i] = ((preset >> (target.size() - 1 - i)) & 1u) ? 12.0 : -12.0;
    }
    return target;
}

void corners(int rate, octave_grid grid, const std::array<double, 1024>& reference) {
    const bool compare = rate == 44100 && grid == octave_grid::exact;
    score worst;
    unsigned better = 0;
    for (unsigned p = 0; p < reference.size(); ++p) {
        const auto target = corner(p);
        const auto design = fit(rate, target, grid);
        const auto s = measure(design, rate, target, 500);
        worst.centers = std::max(worst.centers, s.centers);
        worst.overall = std::max(worst.overall, s.overall);
        if (compare && s.overall < reference[p]) {
            ++better;
        }
        if (compare && p == 787) {
            std::cout << "Fig. 3 peak dB " << s.overall << " (SGE " << reference[p] << ")\n";
        }
    }
    std::cout << rate << (grid == octave_grid::exact ? " exact" : " IEC  ")
              << "  center " << worst.centers << "  peak " << worst.overall << '\n';
    require(worst.centers < 0.40 && worst.overall < 0.73, "corner accuracy");
    if (compare) {
        const double baseline = *std::max_element(reference.begin(), reference.end());
        std::cout << "44.1 kHz SGE peak " << baseline << ", lower on " << better << "/1024\n";
        require(std::abs(baseline - 0.965574333) < 1e-6, "SGE reference maximum");
        require(std::abs(reference[787] - 0.788766588) < 1e-6, "SGE Fig. 3 reference");
        require(worst.overall < baseline && better > 900, "paired SGE comparison");
    }
}

void mixed() {
    std::mt19937 rng(20270101);
    double centers = 0.0, overall = 0.0;
    for (auto grid : grids) {
        for (int p = 0; p < 4096; ++p) {
            // Interleave off-grid rates with both ends of the supported range.
            const double rate = p % 4 == 0 ? 44100.0 : p % 4 == 1 ? 192000.0
                                : 44100.0 + double(rng() % 147901);
            gains_db target{};
            for (auto& g : target) {
                g = 24.0 * (double(rng()) / rng.max()) - 12.0;
            }
            if (p % 3 != 0) {
                for (std::size_t i = static_cast<std::size_t>(p % 3); i < target.size(); i += 2) {
                    target[i] = target[i - 1];
                }
            }
            const auto s = measure(fit(rate, target, grid), rate, target, 81);
            centers = std::max(centers, s.centers);
            overall = std::max(overall, s.overall);
        }
    }
    std::cout << "Mixed targets  center " << centers << "  peak " << overall << '\n';
    require(centers < 0.45 && overall < 0.90, "mixed target accuracy");
}

} // namespace

int main(int argc, char** argv) {
    require(argc == 2, "supply tests/sge-44100.txt");
    std::ifstream input(argv[1]);
    std::array<double, 1024> reference{};
    for (auto& value : reference) {
        require(bool(input >> value) && value > 0.0 && value < 1.0, "invalid SGE score");
    }
    input >> std::ws;
    require(input.eof(), "unexpected extra reference data");
    std::cout << std::fixed << std::setprecision(8);
    for (int rate : rates) {
        for (auto grid : grids) {
            corners(rate, grid, reference);
        }
    }
    mixed();
}
