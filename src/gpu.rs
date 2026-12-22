//! Runtime-optional CUDA batch verify for Hashstone and Delving P-521 signatures.
//!
//! Portable PTX is embedded at compile time and loaded at runtime through the
//! CUDA Driver API. No `nvcc` is required to build the crate. If the driver,
//! device, PTX load, or init KAT fails, callers stay on the CPU path.
//!
//! Challenges are hashed on the CPU. The GPU checks encodings and the curve
//! equation. Hashstone and Delving use separate kernels and never share a
//! transcript.
//!
//! Runtime:
//! - Opt out: `BLVM_P521_GPU=0` (also `false` / `off` / `no`).
//! - Batch floor: `BLVM_P521_GPU_BATCH_MIN` (default **1536**). Below this the
//!   CPU batch path is faster on the measured host.
//! - Tests and benches use the ungated try APIs.

#![allow(unsafe_code)]

use std::ffi::CStr;
use std::os::raw::c_void;
use std::ptr;
use std::string::String;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};
use std::vec::Vec;
use std::{eprintln, format, thread_local, vec};

#[path = "cuda_dyn.rs"]
mod cuda_dyn;

use cuda_dyn::{
    CU_STREAM_NON_BLOCKING, CUDA_SUCCESS, CuContext, CuDevice, CuDevicePtr, CuFunction, CuModule,
    CuResult, CuStream, CudaDriver,
};

use crate::hash::{delving_challenge, hash_to_scalar};
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Zlib-compressed portable PTX (`.version 7.0`, `.target sm_75`).
const EMBEDDED_PTX_ZLIB: &[u8] = include_bytes!("../cuda/blvm_p521_gpu.ptx.zlib");

const HASHSTONE_KERNEL_NAME: &CStr = c"blvm_p521_hashstone_verify_batch_kernel";
const DELVING_KERNEL_NAME: &CStr = c"blvm_p521_delving_verify_batch_kernel";

/// Heavy 521-bit kernels. 32 threads/block keeps register pressure in check.
const THREADS_PER_BLOCK: u32 = 32;

/// Default minimum batch size for GPU launch.
///
/// Measured on Ryzen 9 9950X + RTX 5080, release, CPU 0, median of 7:
/// Hashstone unique-key GPU beat CPU from 640 up; Delving batches cycling the
/// official valid vectors beat CPU from 1280 up. 1536 is the first size that
/// won both schemes on two replay runs.
pub const GPU_BATCH_MIN: usize = 1536;

thread_local! {
    static TLS_CU_CTX: std::cell::Cell<CuContext> = const { std::cell::Cell::new(ptr::null_mut()) };
}

fn ensure_ctx(drv: &CudaDriver, cu_ctx: CuContext) -> Result<(), CuResult> {
    if TLS_CU_CTX.with(|c| c.get()) == cu_ctx {
        return Ok(());
    }
    let rc = unsafe { (drv.cu_ctx_set_current)(cu_ctx) };
    if rc != CUDA_SUCCESS {
        return Err(rc);
    }
    TLS_CU_CTX.with(|c| c.set(cu_ctx));
    Ok(())
}

struct DeviceRuntime {
    drv: &'static CudaDriver,
    device: CuDevice,
    cu_ctx: CuContext,
    module: CuModule,
    hashstone_fn: CuFunction,
    delving_fn: CuFunction,
}

unsafe impl Send for DeviceRuntime {}
unsafe impl Sync for DeviceRuntime {}

impl Drop for DeviceRuntime {
    fn drop(&mut self) {
        let _ = ensure_ctx(self.drv, self.cu_ctx);
        unsafe {
            if !self.module.is_null() {
                let _ = (self.drv.cu_module_unload)(self.module);
            }
            let _ = (self.drv.cu_device_primary_ctx_release)(self.device);
        }
        TLS_CU_CTX.with(|c| {
            if c.get() == self.cu_ctx {
                c.set(ptr::null_mut());
            }
        });
    }
}

impl DeviceRuntime {
    fn create(drv: &'static CudaDriver, device_index: u32, ptx_nul: &[u8]) -> Result<Self, String> {
        let mut device: CuDevice = 0;
        let rc = unsafe { (drv.cu_device_get)(&mut device, device_index as i32) };
        if rc != CUDA_SUCCESS {
            return Err(format!("cuDeviceGet({device_index}) rc={rc}"));
        }

        let mut cu_ctx: CuContext = ptr::null_mut();
        let rc = unsafe { (drv.cu_device_primary_ctx_retain)(&mut cu_ctx, device) };
        if rc != CUDA_SUCCESS || cu_ctx.is_null() {
            return Err(format!("cuDevicePrimaryCtxRetain({device_index}) rc={rc}"));
        }
        if let Err(rc) = ensure_ctx(drv, cu_ctx) {
            unsafe {
                let _ = (drv.cu_device_primary_ctx_release)(device);
            }
            return Err(format!("cuCtxSetCurrent({device_index}) rc={rc}"));
        }

        let mut module: CuModule = ptr::null_mut();
        let rc = unsafe { (drv.cu_module_load_data)(&mut module, ptx_nul.as_ptr().cast()) };
        if rc != CUDA_SUCCESS || module.is_null() {
            unsafe {
                let _ = (drv.cu_device_primary_ctx_release)(device);
            }
            return Err(format!("cuModuleLoadData({device_index}) rc={rc}"));
        }

        let mut hashstone_fn: CuFunction = ptr::null_mut();
        let rc_h = unsafe {
            (drv.cu_module_get_function)(&mut hashstone_fn, module, HASHSTONE_KERNEL_NAME.as_ptr())
        };
        let mut delving_fn: CuFunction = ptr::null_mut();
        let rc_d = unsafe {
            (drv.cu_module_get_function)(&mut delving_fn, module, DELVING_KERNEL_NAME.as_ptr())
        };
        if rc_h != CUDA_SUCCESS
            || hashstone_fn.is_null()
            || rc_d != CUDA_SUCCESS
            || delving_fn.is_null()
        {
            unsafe {
                let _ = (drv.cu_module_unload)(module);
                let _ = (drv.cu_device_primary_ctx_release)(device);
            }
            return Err(format!(
                "cuModuleGetFunction({device_index}) hashstone={rc_h} delving={rc_d}"
            ));
        }

        Ok(Self {
            drv,
            device,
            cu_ctx,
            module,
            hashstone_fn,
            delving_fn,
        })
    }
}

struct GpuState {
    dev: Arc<DeviceRuntime>,
    stream: CuStream,
    d_pks: CuDevicePtr,
    d_sigs: CuDevicePtr,
    d_chals: CuDevicePtr,
    d_out: CuDevicePtr,
    cap_pks: usize,
    cap_sigs: usize,
    cap_chals: usize,
    cap_out: usize,
}

unsafe impl Send for GpuState {}

impl Drop for GpuState {
    fn drop(&mut self) {
        let _ = ensure_ctx(self.dev.drv, self.dev.cu_ctx);
        unsafe {
            if self.d_pks != 0 {
                let _ = (self.dev.drv.cu_mem_free)(self.d_pks);
            }
            if self.d_sigs != 0 {
                let _ = (self.dev.drv.cu_mem_free)(self.d_sigs);
            }
            if self.d_chals != 0 {
                let _ = (self.dev.drv.cu_mem_free)(self.d_chals);
            }
            if self.d_out != 0 {
                let _ = (self.dev.drv.cu_mem_free)(self.d_out);
            }
            if !self.stream.is_null() {
                let _ = (self.dev.drv.cu_stream_destroy)(self.stream);
            }
        }
    }
}

impl GpuState {
    fn create(dev: Arc<DeviceRuntime>) -> Result<Self, CuResult> {
        ensure_ctx(dev.drv, dev.cu_ctx)?;
        let mut stream: CuStream = ptr::null_mut();
        let rc = unsafe { (dev.drv.cu_stream_create)(&mut stream, CU_STREAM_NON_BLOCKING) };
        if rc != CUDA_SUCCESS || stream.is_null() {
            return Err(rc);
        }
        Ok(Self {
            dev,
            stream,
            d_pks: 0,
            d_sigs: 0,
            d_chals: 0,
            d_out: 0,
            cap_pks: 0,
            cap_sigs: 0,
            cap_chals: 0,
            cap_out: 0,
        })
    }

    fn ensure_buf(
        drv: &CudaDriver,
        ptr: &mut CuDevicePtr,
        cap: &mut usize,
        need: usize,
    ) -> Result<(), CuResult> {
        if *cap >= need {
            return Ok(());
        }
        if *ptr != 0 {
            let _ = unsafe { (drv.cu_mem_free)(*ptr) };
            *ptr = 0;
            *cap = 0;
        }
        let mut new_ptr: CuDevicePtr = 0;
        let rc = unsafe { (drv.cu_mem_alloc)(&mut new_ptr, need) };
        if rc != CUDA_SUCCESS || new_ptr == 0 {
            return Err(rc);
        }
        *ptr = new_ptr;
        *cap = need;
        Ok(())
    }

    fn launch_batch(
        &mut self,
        pks: &[u8],
        sigs: &[u8],
        challenges: &[u8],
        count: usize,
        out: &mut [u8],
        hashstone: bool,
    ) -> Result<(), CuResult> {
        if count == 0 {
            return Ok(());
        }
        let drv = self.dev.drv;
        ensure_ctx(drv, self.dev.cu_ctx)?;

        let pk_bytes = count * PUBKEY_SIZE;
        let sig_bytes = count * SIGNATURE_SIZE;
        let chal_bytes = count * ELEMENT_SIZE;
        Self::ensure_buf(drv, &mut self.d_pks, &mut self.cap_pks, pk_bytes)?;
        Self::ensure_buf(drv, &mut self.d_sigs, &mut self.cap_sigs, sig_bytes)?;
        Self::ensure_buf(drv, &mut self.d_chals, &mut self.cap_chals, chal_bytes)?;
        Self::ensure_buf(drv, &mut self.d_out, &mut self.cap_out, count)?;

        unsafe {
            let rc =
                (drv.cu_memcpy_htod_async)(self.d_pks, pks.as_ptr().cast(), pk_bytes, self.stream);
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }
            let rc = (drv.cu_memcpy_htod_async)(
                self.d_sigs,
                sigs.as_ptr().cast(),
                sig_bytes,
                self.stream,
            );
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }
            let rc = (drv.cu_memcpy_htod_async)(
                self.d_chals,
                challenges.as_ptr().cast(),
                chal_bytes,
                self.stream,
            );
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }

            let blocks = count.div_ceil(THREADS_PER_BLOCK as usize) as u32;
            let mut d_pks = self.d_pks;
            let mut d_sigs = self.d_sigs;
            let mut d_chals = self.d_chals;
            let mut d_out = self.d_out;
            let mut n_arg = count as u64;
            let mut params: [*mut c_void; 5] = [
                (&mut d_pks as *mut CuDevicePtr).cast(),
                (&mut d_sigs as *mut CuDevicePtr).cast(),
                (&mut d_chals as *mut CuDevicePtr).cast(),
                (&mut d_out as *mut CuDevicePtr).cast(),
                (&mut n_arg as *mut u64).cast(),
            ];
            let func = if hashstone {
                self.dev.hashstone_fn
            } else {
                self.dev.delving_fn
            };
            let rc = (drv.cu_launch_kernel)(
                func,
                blocks,
                1,
                1,
                THREADS_PER_BLOCK,
                1,
                1,
                0,
                self.stream,
                params.as_mut_ptr(),
                ptr::null_mut(),
            );
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }
            let rc =
                (drv.cu_memcpy_dtoh_async)(out.as_mut_ptr().cast(), self.d_out, count, self.stream);
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }
            let rc = (drv.cu_stream_synchronize)(self.stream);
            if rc != CUDA_SUCCESS {
                return Err(rc);
            }
        }
        Ok(())
    }
}

struct GpuPool {
    slot: Mutex<Option<GpuState>>,
}

fn env_disabled(name: &str) -> bool {
    match std::env::var(name) {
        Ok(v) => matches!(
            v.trim().to_ascii_lowercase().as_str(),
            "0" | "false" | "off" | "no"
        ),
        Err(_) => false,
    }
}

/// Runtime batch-size floor (default [`GPU_BATCH_MIN`]).
pub fn gpu_batch_min() -> usize {
    static MIN: OnceLock<usize> = OnceLock::new();
    *MIN.get_or_init(|| {
        std::env::var("BLVM_P521_GPU_BATCH_MIN")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .filter(|&n| n >= 1)
            .unwrap_or(GPU_BATCH_MIN)
    })
}

fn decompress_embedded_ptx() -> Option<Vec<u8>> {
    let mut ptx = miniz_oxide::inflate::decompress_to_vec_zlib(EMBEDDED_PTX_ZLIB).ok()?;
    ptx.push(0);
    Some(ptx)
}

fn decode_hex(hex: &str) -> Vec<u8> {
    let bytes = hex.as_bytes();
    let mut out = Vec::with_capacity(bytes.len() / 2);
    let mut i = 0;
    while i + 1 < bytes.len() {
        let nibble = |c: u8| -> u8 {
            match c {
                b'0'..=b'9' => c - b'0',
                b'a'..=b'f' => c - b'a' + 10,
                b'A'..=b'F' => c - b'A' + 10,
                _ => 0,
            }
        };
        out.push((nibble(bytes[i]) << 4) | nibble(bytes[i + 1]));
        i += 2;
    }
    out
}

/// Device self-test. Fail-closed: a miss leaves verification on CPU.
fn device_init_kat(state: &mut GpuState) -> Result<(), &'static str> {
    let h_pk = decode_hex(
        "81a73d352443de29195dd91d6a64b5959479b52a6e5b123d9ab9e5ad7a112d7a8dd1ad3f164a3a4832051da6bd16b59fe21baeb490862c32ea05a5919d2ede37ad7d",
    );
    let h_sig = decode_hex(
        "01a1e4db6967154c560429b2985f98bbbc2a3ea3bae8820ef2a55b3c6502667e3f698c6b48f5a889347302b860e9f6aa7dd068100ac518dedadfc3d020096e5c291300d6e7342f7a147d420b4d714e9b1b142a9c5dd3cedab98fe3d2d2c2afc73faa61a347b898a8d9a31fdf454e708cbd313ef4a3a7ec165ce6fdb46c21ac84132f7f27",
    );
    let h_msg = [0u8; 32];
    if h_pk.len() != 66 || h_sig.len() != 132 {
        return Err("Hashstone init KAT fixture length");
    }
    let h_e = hash_to_scalar(b"schnorr/challenge", &[&h_sig[..66], &h_pk, &h_msg]).to_bytes();
    let mut h_bad = h_sig.clone();
    h_bad[80] ^= 1;
    let mut h_pks = h_pk.clone();
    h_pks.extend_from_slice(&h_pk);
    let mut h_sigs = h_sig.clone();
    h_sigs.extend_from_slice(&h_bad);
    let mut h_chals = h_e.to_vec();
    h_chals.extend_from_slice(&h_e);
    let mut h_out = [0u8; 2];
    if state
        .launch_batch(&h_pks, &h_sigs, &h_chals, 2, &mut h_out, true)
        .is_err()
    {
        return Err("Hashstone init KAT launch failed");
    }
    if h_out[0] == 0 {
        return Err("Hashstone init KAT rejected known-good vector");
    }
    if h_out[1] != 0 {
        return Err("Hashstone init KAT accepted mutated signature");
    }

    let d_pk = decode_hex(
        "00c6858e06b70404e9cd9e3ecb662395b4429c648139053fb521f828af606b4d3dbaa14b5e77efe75928fe1dc127a2ffa8de3348b3c1856a429bf97e7e31c2e5bd66",
    );
    let d_sig = decode_hex(
        "01c69a48c43c52bfddb33b32cb5a87b507de5b33f8c8c6af72f3feb0794464979e63241c9e82c8f1fb99e21121ba66d5868a812e8df5cb0001224d0ae118d25442f000efdbdd3d58d2d3b488254bddb7e448c2f2e63ef44e4abc039728315a3332b3ca710d5e7486a8f367d04a2eb52605d93abd3a07316c5c66dabd1c9ac70cdee22762",
    );
    let d_msg = decode_hex("8b88b43905a9709b2866ba9d1360f5455357966d7b37bfe25d40d5b6b52f1454");
    if d_pk.len() != 66 || d_sig.len() != 132 {
        return Err("Delving init KAT fixture length");
    }
    let d_e = delving_challenge(&d_sig[..66], &d_pk, &d_msg);
    let mut d_bad = d_sig.clone();
    // `r = p` is non-canonical for Delving (`p = 2^521 - 1`).
    d_bad[0] = 0x01;
    for b in d_bad.iter_mut().take(66).skip(1) {
        *b = 0xff;
    }
    let mut d_pks = d_pk.clone();
    d_pks.extend_from_slice(&d_pk);
    let mut d_sigs = d_sig.clone();
    d_sigs.extend_from_slice(&d_bad);
    let mut d_chals = d_e.to_vec();
    d_chals.extend_from_slice(&d_e);
    let mut d_out = [0u8; 2];
    if state
        .launch_batch(&d_pks, &d_sigs, &d_chals, 2, &mut d_out, false)
        .is_err()
    {
        return Err("Delving init KAT launch failed");
    }
    if d_out[0] == 0 {
        return Err("Delving init KAT rejected known-good vector");
    }
    if d_out[1] != 0 {
        return Err("Delving init KAT accepted r = p");
    }
    Ok(())
}

fn try_create_pool() -> Option<GpuPool> {
    if env_disabled("BLVM_P521_GPU") {
        return None;
    }
    let drv = cuda_dyn::driver()?;
    if drv.device_count == 0 {
        return None;
    }
    let ptx = decompress_embedded_ptx()?;
    let runtime = match DeviceRuntime::create(drv, 0, &ptx) {
        Ok(rt) => Arc::new(rt),
        Err(e) => {
            eprintln!("[BLVM_P521_GPU] runtime PTX init failed: {e}");
            return None;
        }
    };
    let mut state = match GpuState::create(runtime) {
        Ok(st) => st,
        Err(rc) => {
            eprintln!("[BLVM_P521_GPU] CUDA stream create failed rc={rc}");
            return None;
        }
    };
    if let Err(reason) = device_init_kat(&mut state) {
        eprintln!("[BLVM_P521_GPU] init KAT failed ({reason}) — using CPU");
        return None;
    }
    eprintln!(
        "[BLVM_P521_GPU] native CUDA ready batch_min={} init_kat=ok",
        gpu_batch_min()
    );
    Some(GpuPool {
        slot: Mutex::new(Some(state)),
    })
}

fn gpu_pool() -> Option<&'static GpuPool> {
    static POOL: OnceLock<Option<GpuPool>> = OnceLock::new();
    POOL.get_or_init(try_create_pool).as_ref()
}

fn lock_gpu_slot() -> Option<MutexGuard<'static, Option<GpuState>>> {
    let pool = gpu_pool()?;
    let guard = pool.slot.lock().ok()?;
    if guard.is_some() { Some(guard) } else { None }
}

fn verify_ungated(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
    hashstone: bool,
) -> Option<Vec<bool>> {
    let n = messages.len();
    if sigs.len() != n || pubkeys.len() != n {
        return None;
    }
    if n == 0 {
        return Some(Vec::new());
    }

    let mut results = vec![false; n];
    let mut pk_buf = Vec::new();
    let mut sig_buf = Vec::new();
    let mut chal_buf = Vec::new();
    let mut gpu_index = Vec::new();
    for i in 0..n {
        if pubkeys[i].len() != PUBKEY_SIZE || sigs[i].len() != SIGNATURE_SIZE {
            continue;
        }
        pk_buf.extend_from_slice(pubkeys[i]);
        sig_buf.extend_from_slice(sigs[i]);
        let e = if hashstone {
            hash_to_scalar(
                b"schnorr/challenge",
                &[&sigs[i][..ELEMENT_SIZE], pubkeys[i], messages[i]],
            )
            .to_bytes()
        } else {
            delving_challenge(&sigs[i][..ELEMENT_SIZE], pubkeys[i], messages[i])
        };
        chal_buf.extend_from_slice(&e);
        gpu_index.push(i);
    }
    if gpu_index.is_empty() {
        return Some(results);
    }

    let m = gpu_index.len();
    let mut guard = lock_gpu_slot()?;
    let state = guard.as_mut()?;
    let mut raw = vec![0u8; m];
    match state.launch_batch(&pk_buf, &sig_buf, &chal_buf, m, &mut raw, hashstone) {
        Ok(()) => {
            for (slot, &ok) in gpu_index.iter().zip(raw.iter()) {
                results[*slot] = ok != 0;
            }
            Some(results)
        }
        Err(rc) => {
            eprintln!("[BLVM_P521_GPU] batch launch failed rc={rc} — sticky CPU failover");
            *guard = None;
            None
        }
    }
}

/// Per-item Hashstone verify on GPU. Returns `None` if GPU is unavailable,
/// the batch is below the floor, or a launch fails.
pub fn try_hashstone_verify_batch(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    if messages.len() < gpu_batch_min() {
        return None;
    }
    try_hashstone_verify_batch_ungated(messages, sigs, pubkeys)
}

/// Per-item Delving verify on GPU. Returns `None` if GPU is unavailable,
/// the batch is below the floor, or a launch fails.
pub fn try_delving_verify_batch(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    if messages.len() < gpu_batch_min() {
        return None;
    }
    try_delving_verify_batch_ungated(messages, sigs, pubkeys)
}

/// Hashstone GPU verify that ignores [`GPU_BATCH_MIN`].
#[doc(hidden)]
pub fn try_hashstone_verify_batch_ungated(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    verify_ungated(messages, sigs, pubkeys, true)
}

/// Delving GPU verify that ignores [`GPU_BATCH_MIN`].
#[doc(hidden)]
pub fn try_delving_verify_batch_ungated(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
) -> Option<Vec<bool>> {
    verify_ungated(messages, sigs, pubkeys, false)
}

/// True if a CUDA context passed the init KAT.
pub fn gpu_available() -> bool {
    lock_gpu_slot().is_some()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn embedded_ptx_decompresses_with_expected_entries() {
        let bytes = decompress_embedded_ptx().expect("embedded PTX must decompress");
        assert_eq!(bytes.last(), Some(&0), "PTX buffer must be NUL-terminated");
        let text = std::str::from_utf8(&bytes[..bytes.len() - 1]).expect("PTX must be UTF-8");
        assert!(text.contains(".visible .entry blvm_p521_hashstone_verify_batch_kernel("));
        assert!(text.contains(".visible .entry blvm_p521_delving_verify_batch_kernel("));
    }

    #[test]
    fn default_batch_min_is_measured_1536() {
        assert_eq!(GPU_BATCH_MIN, 1536);
    }
}
