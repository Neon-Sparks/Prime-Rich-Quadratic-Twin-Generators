fn main() {
    // Stub: prints the version; the first prime is a link check against kt-core.
    let first = kt_core::primes_in(0, 3);
    debug_assert_eq!(first, vec![2]);
    println!("kt {}", env!("CARGO_PKG_VERSION"));
}
