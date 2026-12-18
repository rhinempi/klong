FROM ubuntu:18.04

COPY . /root/megahit
WORKDIR /root/megahit

RUN apt-get update && apt-get install -y --no-install-recommends \
    bzip2 \
    ca-certificates \
    curl \
    cmake \
    gzip \
    g++ \
    libgomp1 \
    libbz2-dev \
    make \
    patch \
    python \
    zlib1g-dev && \
    curl --proto '=https' --tlsv1.2 -fsSLo /tmp/rustup-init.sh https://sh.rustup.rs && \
    sh /tmp/rustup-init.sh -y --profile minimal --default-toolchain 1.94.0 && \
    rm /tmp/rustup-init.sh && \
    rm -rf build && \
    mkdir -p build && \
    cd build && \
    cmake -DCMAKE_BUILD_TYPE=Release .. && \
    make -j4 install && \
    apt-get autoremove --purge -y \
    cmake \
    g++ \
    make \
    zlib1g-dev

RUN megahit --test && megahit --test --kmin-1pass
ENTRYPOINT ["megahit"]
