FROM rust:1.100.1-trixie AS build
WORKDIR /source
COPY Cargo.toml Cargo.lock rust-toolchain.toml README.md LICENSE ./
COPY src ./src
RUN cargo build --release --locked

FROM debian:13.8-slim
COPY --from=build /source/target/release/kira-intervals /usr/local/bin/kira-intervals
COPY LICENSE /usr/share/doc/kira-intervals/copyright
USER 65532:65532
ENTRYPOINT ["/usr/local/bin/kira-intervals"]
