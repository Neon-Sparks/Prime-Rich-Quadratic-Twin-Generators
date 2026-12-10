#![deny(unsafe_code)]

pub mod device;
pub mod family;
pub mod fftsq;
pub mod kind;
pub mod modp;
pub mod primes;
pub mod proof;
pub mod sieve;
pub mod vsq;

pub use primes::{primes_in, PrimeChunks};
pub mod search;
