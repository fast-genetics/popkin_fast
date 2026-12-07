# popkin_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t popkin_fast .
#   docker run --rm -v "$PWD":/data popkin_fast popkin -i /data/mydata -o /data/out
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has bundled cases compiled in
COPY tests/key/cases ./tests/key/cases
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/popkin_fast /usr/local/bin/popkin_fast
ENTRYPOINT ["popkin_fast"]
