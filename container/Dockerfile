# saige_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t saige_fast .
#   docker run --rm -v "$PWD":/data saige_fast popkin -i /data/mydata -o /data/out
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has bundled cases compiled in
COPY tests/key/cases ./tests/key/cases
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/saige_fast /usr/local/bin/saige_fast
ENTRYPOINT ["saige_fast"]
