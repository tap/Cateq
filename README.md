# cateq

The equalizer companion library for [catenae](https://github.com/tap/catenae).

This first design takes ten graphic EQ slider settings and returns a cascade of
ten double-precision biquads. The control thread fits the gains by measuring
the current cascade at the band centers and between adjacent bands. The
section design uses the sample rate directly.

## Use the designer

```cpp
#include <cateq/graphic_eq.h>

const cateq::gains_db sliders{3, 3, 1, 0, -2, -2, 0, 1, 2, 2};
const auto eq = cateq::design_graphic_eq(48000.0, sliders);
if (eq) {
    // Transfer eq->rows to the audio engine between blocks.
}
```

- Pass gains from lowest to highest, each within ±12 dB, at 44,100–192,000 Hz.
  Invalid input or a failed numerical check gives `std::nullopt`. Keep the last
  valid design in that case.
- The default centers are 31.25, 62.5, 125, 250, 500, 1000, 2000, 4000, 8000
  and 16000 Hz. Pass `cateq::octave_grid::iec` as the third argument for
  the IEC base-ten grid. The result includes the actual centers and fitted
  section gains. Internal boosts and cuts can exceed the slider range.
- Each row stores `b0, b1, b2, a1, a2` with denominator
  `1 + a1 z^-1 + a2 z^-2`. Run the rows in series, with no extra gain.
  Use double coefficients and state. Leave headroom for boost.
- Fit off the audio thread. The host owns state, synchronization and smooth
  transitions when coefficients change. This library has no audio callback.

## Build and check

Use a C++17 compiler and CMake 3.25 or later. No downloads are needed.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build -V
```

As a subproject, link `cateq::cateq`. For the optional adapter, add catenae
before cateq and link `cateq::catenae`. To exercise both in this build, set
`-DCATEQ_CATENAE_SOURCE_DIR=/path/to/catenae` when configuring.

## Use with catenae

```cpp
#include <cateq/catenae.h>
#include <catenae/biquad.h>

void update(const cateq::graphic_eq_design& eq,
            catenae::biquad<double, 1, 5>& first,
            catenae::biquad<double, 1, 5>& second,
            const catenae::biquad_numbers& low_numbers,
            const catenae::biquad_numbers& high_numbers) {
    const auto tables = cateq::to_catenae_tables(eq);
    first.set_design(cateq::half_design::from_table(tables.low, low_numbers));
    second.set_design(cateq::half_design::from_table(tables.high, high_numbers));
}
```

Run the first stage into the second. The split respects catenae's eight-section
limit. Apply both updates between calls, on the thread that owns the stages.
The current `from_table` interface requires latency, tail and residue metadata
for each half. The adapter supplies coefficients only. Use metadata appropriate
to the supplied rows. A direct change of design can cause a transient.

See the [design and validation notes](docs/design.md) for the derivation, test
limits, the 2019 reference comparison and its reproduction instructions.
