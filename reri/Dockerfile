# regenie v4.1.3.1 with --reri (RERI for GxE with a 0/1 covariate, binary and time-to-event traits)
# Build:  docker build --platform linux/amd64 -t manu148/regenie-reri:4.1.3.1-reri3-counts reri/
ARG BASE=ubuntu:24.04

FROM ${BASE} AS build
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      g++ gfortran make cmake patch ca-certificates curl \
      zlib1g-dev libzstd-dev libsqlite3-dev libopenblas-dev liblapacke-dev \
      libboost-iostreams-dev libboost-filesystem-dev libboost-system-dev libboost-thread-dev \
      libboost-date-time-dev libboost-timer-dev libboost-chrono-dev \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /src
ADD --checksum=sha256:8dacc5b854f73544de0f53219397be92ae85cc5649dd80b1573df9357c3b8bf5 \
    https://github.com/rgcgithub/regenie/archive/refs/tags/v4.1.3.1.tar.gz regenie.tar.gz
ADD --checksum=sha256:6935a8c9694caaa195b1ea361b566526ca6f263e39a6b2dc841188a374017719 \
    https://github.com/jpfeuffer/bgen/archive/refs/tags/v1.2.0.tar.gz bgen.tar.gz
COPY regenie-4.1.3.1-reri.patch .

# BGEN library (CMake fork of bgen 1.1.7, as used by Bioconda), without tools and tests
RUN tar -xzf bgen.tar.gz && cd bgen-1.2.0 \
 && sed -i '/CMP0167/d' CMakeLists.txt \
 && cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBGEN_BUILD_TESTS=OFF -DBGEN_BUILD_TOOLS=OFF -DCMAKE_INSTALL_PREFIX=/opt/bgen-inst \
 && cmake --build build -j"$(nproc)" && cmake --install build

# Put BGEN and its dependencies where regenie's CMakeLists.txt looks for them
RUN set -e; BP=/opt/bgen; L=/usr/lib/x86_64-linux-gnu; I=/opt/bgen-inst; \
    mkdir -p $BP/build/db $BP/build/3rd_party/zstd-1.1.0 $BP/build/3rd_party/sqlite3 \
             $BP/build/3rd_party/boost_1_55_0 $BP/genfile/include $BP/db/include; \
    cp $I/lib/libbgen.a $BP/build/; cp $I/lib/libbgen_db.a $BP/build/db/libdb.a; \
    cp $L/libzstd.a $BP/build/3rd_party/zstd-1.1.0/; cp $L/libsqlite3.a $BP/build/3rd_party/sqlite3/; \
    { echo "CREATE $BP/build/3rd_party/boost_1_55_0/libboost.a"; \
      for b in filesystem thread date_time timer chrono system; do echo "ADDLIB $L/libboost_$b.a"; done; \
      echo SAVE; echo END; } | ar -M; \
    cp -r $I/include/genfile $BP/genfile/include/; cp -r $I/include/db $BP/db/include/

# regenie + RERI patch
RUN tar -xzf regenie.tar.gz && cd regenie-4.1.3.1 && patch -p1 < ../regenie-4.1.3.1-reri.patch \
 && BGEN_PATH=/opt/bgen HAS_BOOST_IOSTREAM=1 OPENBLAS_ROOT=/usr cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
 && cmake --build build -j"$(nproc)" \
 && install -m 755 build/regenie /usr/local/bin/regenie && regenie --version

FROM ${BASE}
ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      liblapacke libopenblas0-pthread libboost-iostreams1.83.0 libgfortran5 libgomp1 \
      zlib1g libbz2-1.0 liblzma5 libzstd1 gzip ca-certificates \
 && rm -rf /var/lib/apt/lists/*
COPY --from=build /usr/local/bin/regenie /usr/local/bin/regenie
COPY --from=build /src/regenie-4.1.3.1/LICENSE /src/regenie-4.1.3.1-reri.patch /opt/regenie-reri/
LABEL org.opencontainers.image.title="regenie with --reri (binary and Cox)" \
      org.opencontainers.image.version="4.1.3.1-reri3-counts" \
      org.opencontainers.image.source="https://github.com/rgcgithub/regenie" \
      org.opencontainers.image.licenses="MIT"
CMD ["/bin/bash"]
