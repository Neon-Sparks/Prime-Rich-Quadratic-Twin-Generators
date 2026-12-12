//! The card path of `kt`: the checked Fermat test of K·2^m − 1 or K·2^m + 1 for a batch of candidates on a graphics
//! card (design: `docs/superpowers/specs/2026-12-08-card-path-design.md`; measured basis: T45, T49, T50, T51).
//!
//! So far: the card's arithmetic and its size table ([`arith`]), the plain-Rust model of the card's step and
//! product ([`model`]), checked against GMP, and the card itself ([`card`]): OpenCL loaded when the program
//! runs, the kernels of T50's two-prime transform with T51's joins, checked against the model word for word; the
//! whole checked test of a batch and [`batch::CardDevice`], in three stages a hunt overlaps; the self-test and the
//! bench ([`selftest`]); the batch trial at the start of a hunt on the card ([`trial`]); and the checked test of
//! b^(2^n) + 1 and Φ_(3·2^n)(b) on the card ([`base`]).
#![deny(unsafe_code)]

pub mod arith;
pub mod base;
pub mod batch;
#[allow(unsafe_code)] // OpenCL buffers and kernel launches go through unsafe calls of opencl3.
pub mod card;
#[allow(unsafe_code)] // The general engine's buffers and kernel launches, as in `card`.
pub mod general;
pub mod huntcard;
pub mod model;
pub mod selftest;
#[allow(unsafe_code)] // The three-term path's buffers and kernel launches, as in `card`.
pub mod sparse;
#[allow(unsafe_code)] // The base-z path's buffers and kernel launches, as in `card`.
pub mod spiral;
pub mod trial;

pub use arith::{arith_for, digits_to_int, from_r_form, int_to_digits, r_bits, to_r_form, Arith};
pub use card::{devices, Card, CardInfo, Slot};
pub use model::{model_product, model_square};
