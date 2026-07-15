# Containerized build for the complexity-driven pruning reference implementation.
#
# Mirrors the Conan flow documented in README.md, pinned to a known-good
# toolchain (Ubuntu 24.04 -> gcc-13, satisfying the C++20 / gcc >= 12
# requirement). Boost is installed from the system (libboost-dev); the Conan
# recipe manages the remaining libraries (Eigen, fmt, range-v3, yaml-cpp,
# GoogleTest).
#
#   docker build -t csgp .
#   docker run --rm csgp             # runs all scenes
#   docker run --rm csgp Gears       # run a subset (scenes matching "Gears")
#
# Note: the full six-scene sweep is memory-hungry (the ManySpheres scene needs
# well over 8 GB). Give the container enough RAM, e.g. `docker run --memory=16g`,
# or run a subset by naming scenes.
FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

# Toolchain + system Boost (the Conan recipe does not manage Boost).
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        git \
        python3 \
        pipx \
        libboost-dev \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Conan for the project libraries.
RUN pipx install conan
ENV PATH="/root/.local/bin:${PATH}"
RUN conan profile detect

WORKDIR /work

# Pre-fetch/build the dependencies first so this layer is cached across source
# edits (populates the Conan cache; the full build below reuses it).
COPY conanfile.py ./
RUN conan install . --build=missing -s build_type=Release

# Build the library, run the unit tests, and build the benchmarks in one step
# (this is the `conan build` flow from README.md's "Building" section).
COPY . .
RUN conan build . --build=missing -s build_type=Release

ENTRYPOINT ["./build/Release/benchmarks/results_benchmark"]
