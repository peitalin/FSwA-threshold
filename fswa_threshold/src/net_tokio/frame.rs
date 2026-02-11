use crate::error::{PinoNiotError, Result};
use tokio::io::{AsyncRead, AsyncReadExt, AsyncWrite, AsyncWriteExt};

const MAX_FRAME_LEN: usize = 1 << 20;

pub(super) async fn write_frame<W: AsyncWrite + Unpin>(w: &mut W, payload: &[u8]) -> Result<()> {
    if payload.is_empty() {
        return Err(PinoNiotError::InvalidWire("empty frame"));
    }
    if payload.len() > MAX_FRAME_LEN {
        return Err(PinoNiotError::InvalidWire("frame length exceeds limit"));
    }
    let len: u32 = payload
        .len()
        .try_into()
        .map_err(|_| PinoNiotError::InvalidWire("frame too large"))?;
    w.write_all(&len.to_be_bytes()).await?;
    w.write_all(payload).await?;
    w.flush().await?;
    Ok(())
}

pub(super) async fn read_frame<R: AsyncRead + Unpin>(r: &mut R) -> Result<Option<Vec<u8>>> {
    let mut len_buf = [0u8; 4];
    match r.read_exact(&mut len_buf).await {
        Ok(_) => {}
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(e.into()),
    }
    let len = u32::from_be_bytes(len_buf) as usize;
    if len == 0 {
        return Err(PinoNiotError::InvalidWire("empty frame"));
    }
    if len > MAX_FRAME_LEN {
        return Err(PinoNiotError::InvalidWire("frame length exceeds limit"));
    }
    let mut payload = vec![0u8; len];
    r.read_exact(&mut payload).await?;
    Ok(Some(payload))
}
