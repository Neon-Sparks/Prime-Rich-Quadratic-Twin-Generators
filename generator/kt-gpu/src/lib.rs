//! The card path of `kt`: the checked Fermat test of K·2^m − 1 for a batch of candidates on a graphics card
//! (design: `docs/superpowers/specs/2026-12-08-card-path-design.md`; measured basis: T45, T49, T50, T51).
//!
//! So far: the card's arithmetic and its size table ([`arith`]), and the plain-Rust model of the card's step
//! and product ([`model`]), checked against GMP.
#![deny(unsafe_code)]

pub mod arith;
pub mod model;

pub use arith::{arith_for, digits_to_int, from_r_form, int_to_digits, r_bits, to_r_form, Arith};
pub use model::{model_product, model_square};
