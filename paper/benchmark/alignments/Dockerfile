# The tools of make_alignments.sh: Chromap Suite 1.2.1 from its release package, and the samtools 1.13 of
# Ubuntu 22.04. x86-64 only.
#
#   docker build -t rapidmacs-alignments:chromap-suite-1.2.1 paper/benchmark/alignments
ARG UBUNTU_IMAGE="ubuntu:22.04@sha256:2edbbc5dc405e9612ba3584ce95480277e3eb374407b5505fe26f17df77c7dbc"
FROM ${UBUNTU_IMAGE}

ARG CHROMAP_SUITE_DEB="https://github.com/morphic-bio/Chromap-suite/releases/download/v1.2.1/chromap-suite_1.2.1-1.ubuntu22.04.1_amd64.deb"
ARG CHROMAP_SUITE_DEB_SHA256="fca1c9649c51e04a5591925a6b16b44cd31e7f309392a0c34903f404e35fb3ea"
ENV DEBIAN_FRONTEND=noninteractive LC_ALL=C

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl gawk samtools time \
    && curl -fsSL -o /tmp/chromap-suite.deb "${CHROMAP_SUITE_DEB}" \
    && echo "${CHROMAP_SUITE_DEB_SHA256}  /tmp/chromap-suite.deb" | sha256sum -c - \
    && apt-get install -y --no-install-recommends /tmp/chromap-suite.deb \
    && ln -sf /usr/lib/chromap-suite/bin/chromap /usr/local/bin/chromap \
    && rm -rf /var/lib/apt/lists/* /tmp/chromap-suite.deb

# The versions that made the files of the paper's runs.
RUN test "$(chromap --version 2>&1 | tail -n 1)" = "1.2.1" \
    && samtools --version | head -n 1 | grep -qx "samtools 1.13"

WORKDIR /data
CMD ["chromap", "--version"]
