//! The label a benchmark record gives the machine it was made on.

/// `MAC_RUN_HOST` if it is set and not empty, else `<os>-<arch>`, for example
/// `linux-x86_64` or `macos-arm64`.
///
/// The machine's own network name is never read, so it cannot end up in a
/// committed record. `examples/_common.py` has the same rule for the sweeps.
pub fn host_label() -> String {
    label_from(
        std::env::var("MAC_RUN_HOST").ok().as_deref(),
        std::env::consts::OS,
        std::env::consts::ARCH,
    )
}

fn label_from(given: Option<&str>, os: &str, arch: &str) -> String {
    match given.map(str::trim).filter(|s| !s.is_empty()) {
        Some(label) => label.to_string(),
        // Apple's own name for the architecture, as `uname -m` prints it.
        None if os == "macos" && arch == "aarch64" => "macos-arm64".to_string(),
        None => format!("{os}-{arch}"),
    }
}

#[cfg(test)]
mod tests {
    use super::label_from;

    #[test]
    fn a_given_label_wins_and_the_default_is_the_platform() {
        assert_eq!(label_from(Some("node-a"), "linux", "x86_64"), "node-a");
        assert_eq!(label_from(Some(" "), "linux", "x86_64"), "linux-x86_64");
        assert_eq!(label_from(None, "macos", "aarch64"), "macos-arm64");
    }
}
