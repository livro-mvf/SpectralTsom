# SpectralTsom

## Build on Linux

Use CMake 3.25 or newer, a C++23 compiler, Git, MPI, pkg-config, PETSc
and yaml-cpp. Install GoogleTest for the tests below. The build downloads
TSOM at commit a74b50d172eef97c37b2e0757d0d7cdd9c83c680 into the build tree.
A separate local tsom directory is optional.

The fractional model requires GRIPP at the exact revision below with no
changes to tracked files. From the SpectralTsom root, run the first two
commands only when creating a new sibling checkout.

~~~sh
git clone https://github.com/gripp-inverseproblem/Gripp.git ../Gripp
git -C ../Gripp checkout --detach 63506f641f20bccb8b053e129e50c76ab2a5c6cd
~~~

For an existing checkout elsewhere, pass -DFRAC_GRIPP_SOURCE_DIR=/absolute/path/to/Gripp
to CMake. Keep test output in a fresh build directory to preserve published results.

~~~sh
cmake -S . -B build -DANOMALOUS_ENABLE_NATIVE_ARCH=OFF -DANOMALOUS_ENABLE_LTO=OFF -DANOMALOUS_BUILD_TESTS=ON -DFRAC_RESULTS_DIR="$PWD/build/results"
cmake --build build -j4
ctest --test-dir build --output-on-failure -E "^fractional_phase_"
~~~

The command above runs the core tests. Omit the -E filter to include the fractional simulations, which can take several hours.

## CompactModel

Build the standalone solver without GRIPP or the TSOM download.

~~~sh
cmake -S CompactModel/_shared -B build-compact
cmake --build build-compact -j4
~~~

Both builds use the bundled bgclib from AnomalousDiffusion commit
0a7fbd036079d07383f52e691fa963da8d1bd1ff.
