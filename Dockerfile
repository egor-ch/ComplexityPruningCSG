# Stage 1: builder
FROM ubuntu:22.04 AS builder

# ensure apt is noninteractive
ENV DEBIAN_FRONTEND=noninteractive

# install system tools
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      build-essential \
      cmake \
      python3 \
      python3-pip \
      git \
      ca-certificates && \
    rm -rf /var/lib/apt/lists/*

# install Conan
RUN pip3 install --no-cache-dir conan

# Create app directory
WORKDIR /app

# Copy only conanfile first to leverage layer caching
COPY conanfile.py conanfile.py

# Install dependencies via Conan
# (this will generate a conanbuildinfo.cmake)
RUN conan install . --build=missing

# Copy the rest of your project
COPY . .

# Create a build dir and compile
RUN mkdir build && cd build && \
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_EXPORT_COMPILE_COMMANDS=ON && \
    cmake --build . -- -j$(nproc) && \
    ctest --output-on-failure

# Stage 2: runtime
FROM ubuntu:22.04

# you may need MPI runtime if you run with HPX+MPI
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      libboost-container1.81 \
      libyaml-cpp0.7 \
      libhpx1 \
      libopenmpi3 && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /app
# copy the built binaries from the builder stage
COPY --from=builder /app/build /app

# default entrypoint: drop to a shell
ENTRYPOINT ["/bin/bash"]
