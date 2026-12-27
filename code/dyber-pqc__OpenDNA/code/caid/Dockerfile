# The CAID submission container.
#
# Separate from the repository-root Dockerfile, which is the general-purpose
# CLI image for a scheduler. This one implements one interface and nothing
# else: the one CAID's harness calls, documented in entrypoint.sh and in
# crates/opendna-cli/CAID.md.
#
# Build it from the repository root, because the build needs the trained heads
# in `models/`, which are not in git:
#
#   docker build -f caid/Dockerfile -t opendna-caid .
#
# Run it the way their harness does -- no network, input and output as paths,
# the embedding model mounted rather than baked in:
#
#   docker run --rm --network none \
#       -v "$PWD/in:/in:ro" -v "$PWD/out:/out" \
#       -v /srv/esm2_t30_150M_UR50D:/embedder:ro \
#       opendna-caid /in/targets.fasta /out
#
# Against their stated requirements:
#
#   CPU only                  no CUDA in this image; --device defaults to the
#                             fastest available, which here is the CPU
#   command line, no prompts  one ENTRYPOINT taking two paths
#   no internet access        --offline, and the only thing that ever wanted
#                             the network is the embedding model, which is
#                             mounted
#   under 48 GB of RAM        the 150M-parameter embedder and a 3.4 MB head;
#                             measured peak is well under a gigabyte
#   no more than 24 threads   OPENDNA_THREADS, default 4, passed to --threads
#   under 6 hours a sequence  seconds, for anything within the 1024-residue
#                             window; a long sequence is windowed and is still
#                             far inside the limit
#
# What this image deliberately does NOT contain: the ESM-2 embedding model.
# Their guidelines say to keep protein language models out and have the
# organisers precompute embeddings or mount the model. Reading precomputed
# .npy/.h5 embeddings is not implemented yet, so the mount is the route this
# image takes -- which their guidelines sanction for large models, but it is a
# mount they have to be told about, and CAID.md says so plainly.

FROM rust:1.97-slim-bookworm AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential pkg-config cmake \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY Cargo.toml Cargo.lock clippy.toml rustfmt.toml ./
COPY crates ./crates
RUN cargo build --release --locked -p opendna-cli

FROM debian:bookworm-slim

# No ca-certificates. The root image carries them for the one download the
# general-purpose CLI can make; this one runs with --offline and no network,
# so shipping trust roots it must never use would only invite a reader to
# wonder what reaches out.

COPY --from=builder /src/target/release/opendna /usr/local/bin/opendna
COPY caid/entrypoint.sh /usr/local/bin/opendna-caid
COPY LICENSE /usr/share/doc/opendna/LICENSE
COPY LICENSE-MODELS.md /usr/share/doc/opendna/LICENSE-MODELS.md
COPY crates/opendna-cli/CAID.md /usr/share/doc/opendna/CAID.md

# The trained head: ours, small, and the thing being assessed. Loading it needs
# only the weights and the metadata -- checked, by running a prediction against
# a directory holding just those two -- but the metrics go in as well, so that
# what the image claims about its own accuracy travels with it and a reader
# inside the container can see the numbers without the network.
#
# HEADS exists because `models/*.safetensors` is not in git: the weights are
# published separately, so CI has no copy of them and could not build this
# image at all with the path hard-coded. CI builds it with
# `--build-arg HEADS=caid/no-heads`, which yields an image that is complete
# except for the weights -- enough to prove the image builds, the entrypoint is
# where it should be, and every refusal in it fires. A submission is built with
# the default.
ARG HEADS=models
COPY ${HEADS}/ /opt/opendna/heads/

RUN chmod +x /usr/local/bin/opendna-caid \
    && useradd --create-home --uid 1000 opendna

USER opendna
WORKDIR /work

ENV OPENDNA_EMBEDDER=/embedder \
    OPENDNA_HEADS=/opt/opendna/heads \
    OPENDNA_THREADS=4

ENTRYPOINT ["opendna-caid"]
