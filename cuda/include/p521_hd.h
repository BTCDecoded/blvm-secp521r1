#pragma once
#ifdef __CUDACC__
#define P521_HD __host__ __device__
#define P521_HD_INLINE __host__ __device__ __forceinline__
#else
#define P521_HD
#define P521_HD_INLINE inline
#endif
