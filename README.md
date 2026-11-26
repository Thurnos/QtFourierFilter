# Fourier Image Filter
C++17, Qt Widgets (Qt 5.15 or Qt 6), FFTW3 double precision, CMake.

## Build on Ubuntu/Debian
    sudo apt install build-essential cmake qt6-base-dev libfftw3-dev
    cmake -S . -B build
    cmake --build build
    ./build/QtFourierFilter

## Windows / Qt Creator
Install Qt 6 and a matching compiler using the Qt installer. Install FFTW for the same architecture/compiler (for example using vcpkg and an MSVC Qt kit). Open CMakeLists.txt in Qt Creator. If using vcpkg, set CMAKE_TOOLCHAIN_FILE to its scripts/buildsystems/vcpkg.cmake before configuring, with the matching triplet, e.g. x64-windows. Alternatively set FFTW_INCLUDE_DIR and FFTW_LIBRARY in CMake configuration to the header folder and compatible import library. Ensure FFTW DLLs are on PATH or beside the executable. Do not mix incompatible compiler kits/libraries. Build and run.

## Use
Open a grayscale or color image (converted to grayscale). The center panel is the original DFT log magnitude, shifted for display only. Set the cutoff and click Apply filter. Save as PNG or BMP. The percentage is relative to the maximum radial frequency in cycles/pixel, not the percentage of coefficients retained. At 0%, only DC remains; at 100%, all coefficients remain. Ideal low-pass filtering can cause ringing near sharp edges. Large images can temporarily block the UI because processing is synchronous.

## Verification
- At 100%, output should equal the grayscale input (up to numerical rounding).
- At 0%, output should be constant, equal to the rounded mean intensity.
- Constant input should be unchanged for every cutoff.
- At intermediate cutoffs, fine details should disappear progressively.
- Test both odd and even image sizes and a non-square image.

The project source was prepared without a local Qt/FFTW toolchain, so compilation and GUI execution have not been verified here.
