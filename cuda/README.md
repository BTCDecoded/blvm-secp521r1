# P-521 CUDA batch verify

Portable PTX (`cuda/blvm_p521_gpu.ptx.zlib`, `.version 7.0`, `.target sm_75`) is embedded on default `std` 64-bit builds. The host loads it at runtime through the CUDA Driver API (`libcuda.so.1` / `nvcuda.dll`). `nvcc` is not required to build the crate. `no_std` builds stay on the CPU path. The empty `gpu` feature is kept so `--features gpu` still parses.

Hashstone and Delving use separate kernels. Challenges are hashed on the CPU. Secret signing and ECDH stay on the CPU.

Regenerate PTX after editing `cuda/include/*.cuh`:

```bash
./cuda/build_ptx.sh
```

Runtime:

| Var | Meaning |
|-----|---------|
| `BLVM_P521_GPU=0` | Disable GPU at runtime |
| `BLVM_P521_GPU_BATCH_MIN` | Minimum batch size for GPU dispatch (default **1536**) |

The default floor is the measured crossover on this crate's reference host. Smaller batches stay on the CPU path.
