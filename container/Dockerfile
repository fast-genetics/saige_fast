# saige_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t saige_fast .
#   docker run --rm -v "$PWD":/data saige_fast createSparseGRM --plinkFile=/data/mydata --outputPrefix=/data/out
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has bundled cases compiled in
COPY tests/key/cases ./tests/key/cases
COPY tests/key/sets ./tests/key/sets
COPY tests/key/step12/fmt ./tests/key/step12/fmt
COPY tests/key/step12/s1 ./tests/key/step12/s1
COPY tests/key/step12/s2f ./tests/key/step12/s2f
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/saige_fast /usr/local/bin/saige_fast
ENTRYPOINT ["saige_fast"]
