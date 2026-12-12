#![deny(unsafe_code)]

pub mod autodevice;
pub mod basehunt;
pub mod costdepth;
pub mod device;
pub mod family;
pub mod fftsq;
pub mod kind;
pub mod lockfile;
pub mod modp;
pub mod progress;
pub mod primes;
pub mod proof;
pub mod sieve;
pub mod sparsehunt;
pub mod spiralhunt;
pub mod vsq;

pub use primes::{primes_in, PrimeChunks};
pub mod search;
