use thiserror::Error;

pub type Result<T> = std::result::Result<T, PinoNiotError>;

#[derive(Debug, Error)]
pub enum PinoNiotError {
    #[error("io error: {0}")]
    Io(#[from] std::io::Error),

    #[error("not implemented: {0}")]
    NotImplemented(&'static str),

    #[error("invalid parameter: {0}")]
    InvalidParameter(&'static str),

    #[error("protocol invariant violated: {0}")]
    ProtocolInvariant(&'static str),

    #[error("commitment mismatch for party {0}")]
    CommitmentMismatch(usize),

    #[error("invalid wire message: {0}")]
    InvalidWire(&'static str),

    #[error("invalid encoding: {0}")]
    InvalidEncoding(&'static str),

    #[error("missing message from party {0}")]
    MissingMessage(usize),

    #[error("missing share {share_id} for party {party_id}")]
    MissingShare { party_id: usize, share_id: u8 },
}
