# MACS2 2.2.9.1, MACS3 3.0.3, MACS3 3.1.0 and RapidMACS v1.3.0 in one image: the container in which RapidMACS v1.3.0
# was timed against the three, so that every program runs on the same system libraries and, where it can, on one
# Python and one linear-algebra library. README.md of this directory says how the image was built.
#
# What it is: bioconda's latest container of MACS2 2.2.9.1 (build py310h6813faf_6: Debian 12, glibc 2.36, Python
# 3.10.22, OpenBLAS 0.3.34, conda-forge GCC 16.2) with one change, NumPy 1.26.4 in place of NumPy 2.2.6, and three
# programs added:
#   RapidMACS v1.3.0   compiled here with the container's compiler, against htslib 1.23 with the container's zlib
#                      and libdeflate (conda-forge's 1.25)
#   MACS3 3.0.3        from its PyPI source archive, on the container's Python, NumPy and OpenBLAS (those of MACS2)
#   MACS3 3.1.0        from its PyPI source archive, on CPython 3.12.14 with NumPy 2.5.5: it requires Python 3.12 or
#                      later, and no bioconda build of MACS2 2.2.9.1 has it
#
# Why NumPy is changed: for compatibility. With the container's NumPy 2.2.6, MACS2 2.2.9.1 did not complete the
# paired-end calls of the benchmark that remove duplicates; with NumPy 1.26.4 it completed every call. Bioconda's
# package declares "numpy >=1.21,<3", so NumPy 1.26.4 is inside its stated range; no published container of the
# build has it. The NumPy files are conda-forge's package numpy 1.26.4 py310hb13e2d6_0, copied from bioconda's
# MACS2 container of June 2024 (build py310h7c593f9_1), where it is installed. It uses the BLAS and LAPACK of the
# container, OpenBLAS 0.3.34, as the NumPy it replaces did.
#
# Build: ./build.sh, which passes RapidMACS's source at v1.3.0 as the build context "rapidmacs". By hand:
#   docker build --build-context rapidmacs=<directory with RapidMACS's source at v1.3.0> -t macs-all-numpy1:rapidmacs-v1.3.0 .
# The stage "macs2" (--target macs2) is the MACS2 container with NumPy 1.26.4 and nothing else.
#
# Everything the build fetches is fixed here: the two containers by digest; htslib, CPython and the two source
# archives of MACS3 by SHA-256; the packages from PyPI by version, in the two constraints files. In this directory:
# those two files, and zlib-1.3.2/zlib.h and zconf.h (the headers of conda-forge's package zlib 1.3.2 h25fd6f3_3;
# the container has the library of that package, libzlib 1.3.2 h25fd6f3_3, without its headers).
# Needs Docker 24 or later (ADD --checksum, --build-context).

FROM quay.io/biocontainers/macs2:2.2.9.1--py310h7c593f9_1@sha256:5b8ea8508ad73d3972d1f3f03812a688a0f785cb76f69a76acc7bf1dd3755ecf AS numpy1

# ---- MACS2 2.2.9.1 as bioconda distributes it, on NumPy 1.26.4 -------------------------------------------------------
FROM quay.io/biocontainers/macs2:2.2.9.1--py310h6813faf_6@sha256:5009013d700d473c4aa4ceb514fd28cbe31919125578c4bc1866efcfee5ff2d2 AS macs2
RUN cd /usr/local/lib/python3.10/site-packages && ls -d numpy numpy-*.dist-info && ls /usr/local/conda-meta | grep '^numpy-' \
 && rm -rf numpy numpy-*.dist-info /usr/local/conda-meta/numpy-2*
COPY --from=numpy1 /usr/local/lib/python3.10/site-packages/numpy /usr/local/lib/python3.10/site-packages/numpy
COPY --from=numpy1 /usr/local/lib/python3.10/site-packages/numpy-1.26.4.dist-info /usr/local/lib/python3.10/site-packages/numpy-1.26.4.dist-info
COPY --from=numpy1 /usr/local/conda-meta/numpy-1.26.4-py310hb13e2d6_0.json /usr/local/conda-meta/numpy-1.26.4-py310hb13e2d6_0.json
RUN python -c "import numpy, MACS2; print('numpy', numpy.__version__); numpy.show_config()" | head -40 && macs2 --version \
 && ldd /usr/local/lib/python3.10/site-packages/numpy/core/_multiarray_umath*.so | grep -E 'blas|lapack|not found'

# ---- RapidMACS v1.3.0, compiled in the container ---------------------------------------------------------------------
FROM macs2
COPY zlib-1.3.2/zlib.h zlib-1.3.2/zconf.h /usr/local/include/
RUN echo "818667d6ab6a37fe7469cb06a7f0cb2c2cb2f2c948a03e5accf1a4a74bf3020a  /usr/local/include/zlib.h" | sha256sum -c \
 && echo "0718a11beb3295b345fb29a63b44b654b282d82c4cd0513f6225587f2b29b8bb  /usr/local/include/zconf.h" | sha256sum -c \
 && ln -s libz.so.1.3.2 /usr/local/lib/libz.so
ADD --checksum=sha256:63927199ef9cea03096345b95d96cb600ae10385248b2ef670b0496c2ab7e4cd \
    https://github.com/samtools/htslib/releases/download/1.23/htslib-1.23.tar.bz2 /opt/src/htslib-1.23.tar.bz2
RUN mkdir -p /opt/build && tar -xjf /opt/src/htslib-1.23.tar.bz2 --no-same-owner -C /opt/build && mv /opt/build/htslib-1.23 /opt/build/htslib
COPY --from=rapidmacs . /opt/build/rapidmacs
ENV CPATH=/usr/local/include LIBRARY_PATH=/usr/local/lib
# htslib as a static library with zlib and libdeflate, which htslib then uses to read and write BAM and other BGZF
# files: the htslib packages of Debian, Ubuntu and Homebrew, which RapidMACS's release links, are built with it.
# bzip2, lzma and libcurl are left out: they serve CRAM and remote files, and no benchmark line reads either.
RUN cd /opt/build/htslib \
 && make config.h CC=x86_64-conda-linux-gnu-gcc \
 && sed -i -e '/HAVE_LIBBZ2/d' -e '/HAVE_LIBLZMA/d' -e '/HAVE_LZMA_H/d' -e '/HAVE_LIBCURL/d' config.h \
 && echo '#define HAVE_LIBDEFLATE 1' >> config.h && ls -l /usr/local/include/libdeflate.h /usr/local/lib/libdeflate.so.0 \
 && cat config.h \
 && make -j"$(nproc)" lib-static CC=x86_64-conda-linux-gnu-gcc AR=x86_64-conda-linux-gnu-ar \
      RANLIB=x86_64-conda-linux-gnu-ranlib NONCONFIGURE_OBJS=
# The checksum is that of the binary that was timed. Build with --build-arg RAPIDMACS_SHA256= to compile another
# version of the source.
ARG RAPIDMACS_SHA256=705fc205147c41ed23a2e2b8af8307e85155f1823736ca980684b96feb1d2aab
RUN cd /opt/build/rapidmacs \
 && make -j"$(nproc)" CXX=x86_64-conda-linux-gnu-g++ AR=x86_64-conda-linux-gnu-ar HTSLIB_DIR=/opt/build/htslib LIBDEFLATE_DIR=/usr/local/lib \
      OPENMP_LDFLAGS="-fopenmp -Wl,-rpath,/usr/local/lib" \
 && cp bin/rapidmacs /usr/local/bin/rapidmacs \
 && x86_64-conda-linux-gnu-g++ --version | head -1 && ldd /usr/local/bin/rapidmacs && sha256sum /usr/local/bin/rapidmacs \
 && case "$(sha256sum /usr/local/bin/rapidmacs)" in "$RAPIDMACS_SHA256"*) ;; *) echo "rapidmacs is not the recorded binary ($RAPIDMACS_SHA256)"; exit 1;; esac

# ---- MACS3 3.0.3 on the Python and NumPy of MACS2 --------------------------------------------------------------------
RUN mkdir -p /opt/cc/bin /opt/src \
 && ln -s /usr/local/bin/x86_64-conda-linux-gnu-gcc /opt/cc/bin/gcc && ln -s /usr/local/bin/x86_64-conda-linux-gnu-gcc /opt/cc/bin/cc \
 && ln -s /usr/local/bin/x86_64-conda-linux-gnu-g++ /opt/cc/bin/g++ && ln -s /usr/local/bin/x86_64-conda-linux-gnu-g++ /opt/cc/bin/c++
COPY constraints-macs3-3.0.3.txt constraints-macs3-3.1.0.txt /opt/src/
RUN export PATH=/opt/cc/bin:$PATH CC=gcc CXX=g++ \
 && python -m venv --system-site-packages /opt/macs3-3.0.3 \
 && /opt/macs3-3.0.3/bin/python -m pip download --no-cache-dir --no-deps --no-binary macs3 -d /opt/src macs3==3.0.3 \
 && echo "ee1c892901c4010ff9e201b433c0623cbd747a3058300322386a7185623b1684  /opt/src/macs3-3.0.3.tar.gz" | sha256sum -c \
 && PIP_CONSTRAINT=/opt/src/constraints-macs3-3.0.3.txt /opt/macs3-3.0.3/bin/python -m pip install --no-cache-dir /opt/src/macs3-3.0.3.tar.gz \
 && /opt/macs3-3.0.3/bin/macs3 --version && /opt/macs3-3.0.3/bin/python -m pip freeze --local

# ---- MACS3 3.1.0 on its own Python 3.12 ------------------------------------------------------------------------------
ADD --checksum=sha256:7ce4a71285d913955a76053cc7605ea96da8ecada54dba9cf395245961816421 \
    https://github.com/astral-sh/python-build-standalone/releases/download/20260825/cpython-3.12.14%2B20260825-x86_64-unknown-linux-gnu-install_only_stripped.tar.gz \
    /opt/src/cpython-3.12.14.tar.gz
RUN tar -xzf /opt/src/cpython-3.12.14.tar.gz --no-same-owner -C /opt && mv /opt/python /opt/cpython-3.12.14 \
 && /opt/cpython-3.12.14/bin/python3.12 --version
# NumPy's wheel for Python 3.12 needs libstdc++, which this image has only in conda's /usr/local/lib (found there by
# conda's own programs through their run paths). Give the second interpreter the same two files, and nothing else.
RUN mkdir -p /opt/syslib \
 && ln -s /usr/local/lib/libstdc++.so.6 /opt/syslib/libstdc++.so.6 \
 && ln -s /usr/local/lib/libgcc_s.so.1 /opt/syslib/libgcc_s.so.1 \
 && echo /opt/syslib > /etc/ld.so.conf.d/00-conda-cxx.conf && ldconfig \
 && ldconfig -p | grep -E 'libstdc|libgcc_s'
RUN export PATH=/opt/cc/bin:$PATH CC=gcc CXX=g++ \
 && /opt/cpython-3.12.14/bin/python3.12 -m venv /opt/macs3-3.1.0 \
 && /opt/macs3-3.1.0/bin/python -m pip download --no-cache-dir --no-deps --no-binary macs3 -d /opt/src macs3==3.1.0 \
 && echo "aae548b86ab652717dca281fa2e33645fc1dc8091264ccbf7ce09cf8a13532e0  /opt/src/macs3-3.1.0.tar.gz" | sha256sum -c \
 && PIP_CONSTRAINT=/opt/src/constraints-macs3-3.1.0.txt /opt/macs3-3.1.0/bin/python -m pip install --no-cache-dir /opt/src/macs3-3.1.0.tar.gz \
 && /opt/macs3-3.1.0/bin/macs3 --version && /opt/macs3-3.1.0/bin/python -m pip freeze --local
