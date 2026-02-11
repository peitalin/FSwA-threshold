#![forbid(unsafe_code)]

#[cfg(feature = "gaussian")]
mod ctmath;
pub mod encoding;
pub mod error;
pub mod expand_a;
pub mod hash;
pub mod linalg;
#[cfg(feature = "net-tokio")]
pub mod net_tokio;
pub mod params;
pub mod protocol;
pub mod rejection;
pub mod ring;
pub mod rss;
pub mod sampling;
pub mod types;
pub mod verify;

pub use error::{PinoNiotError, Result};
pub use types::{PartySecretKey, Signature, VerificationKey};

#[cfg(test)]
mod tests;
