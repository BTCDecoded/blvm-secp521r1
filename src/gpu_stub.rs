//! CPU-only GPU stubs when CUDA cannot be compiled in.
//!
//! Used for `no_std` builds and for targets other than x86_64 / aarch64.
//! Same public surface as the CUDA module so batch verify can always try
//! GPU and fall back when this module returns `None` / `false`.

#[cfg(feature = "alloc")]
use alloc::vec::Vec;

/// Default minimum batch size (matches the CUDA module).
pub const GPU_BATCH_MIN: usize = 1536;

/// Runtime batch-size floor.
pub fn gpu_batch_min() -> usize {
    GPU_BATCH_MIN
}

/// Per-item Hashstone verify on GPU. Always `None` without CUDA.
#[cfg(feature = "alloc")]
pub fn try_hashstone_verify_batch(
    _messages: &[&[u8]],
    _sigs: &[&[u8]],
    _pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    None
}

/// Per-item Delving verify on GPU. Always `None` without CUDA.
#[cfg(feature = "alloc")]
pub fn try_delving_verify_batch(
    _messages: &[&[u8]],
    _sigs: &[&[u8]],
    _pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    None
}

/// Hashstone GPU verify that ignores [`GPU_BATCH_MIN`]. Always `None` without CUDA.
#[cfg(feature = "alloc")]
#[doc(hidden)]
pub fn try_hashstone_verify_batch_ungated(
    _messages: &[&[u8]],
    _sigs: &[&[u8]],
    _pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    None
}

/// Delving GPU verify that ignores [`GPU_BATCH_MIN`]. Always `None` without CUDA.
#[cfg(feature = "alloc")]
#[doc(hidden)]
pub fn try_delving_verify_batch_ungated(
    _messages: &[&[u8]],
    _sigs: &[&[u8]],
    _pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    None
}

/// True if a CUDA context passed the init KAT.
pub fn gpu_available() -> bool {
    false
}
