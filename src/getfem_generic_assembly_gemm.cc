/*===========================================================================

 Copyright (C) 2026-2026 Yves Renard

 This file is a part of GetFEM

 GetFEM  is  free software;  you  can  redistribute  it  and/or modify it
 under  the  terms  of the  GNU  Lesser General Public License as published
 by  the  Free Software Foundation;  either version 3 of the License,  or
 (at your option) any later version along with the GCC Runtime Library
 Exception either version 3.1 or (at your option) any later version.
 This program  is  distributed  in  the  hope  that it will be useful,  but
 WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
 License and GCC Runtime Library Exception for more details.
 You  should  have received a copy of the GNU Lesser General Public License
 along  with  this program;  if not, write to the Free Software Foundation,
 Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301, USA.

===========================================================================*/

/* Matrix product for the small and medium size products of the assembly
   (the sizes met are below 300), without BLAS:

     C(M,N) (+)= A(M,K) op(B),  op(B) = B (K,N) or B^T (B of size N,K),

   column major. A block of MR rows and NR columns of C is kept in vector
   registers over the whole loop on k. The vector width is chosen at run
   time on x86-64 (AVX-512, AVX2 or SSE2) and is NEON on AArch64. Uses the
   vector extensions of GCC and Clang; ga_gemm_native_available() is false
   for the other compilers and architectures.
*/

#include "getfem/getfem_config.h"

#if (defined(__GNUC__) || defined(__clang__)) \
  && (defined(__x86_64__) || defined(__aarch64__))
# define GA_NATIVE_GEMM
#endif

#ifdef GA_NATIVE_GEMM

#include <cstring>
#include <algorithm>
#if defined(__x86_64__)
# include <immintrin.h>
#endif

namespace getfem {

  namespace {

#   define GA_INLINE inline __attribute__((always_inline))
#   define GA_UNROLL _Pragma("GCC unroll 16")

    // MR x NR block of C kept in registers, MR = NV vectors of VL doubles.
    template <typename V, int VL, int NV, int NR>
    GA_INLINE void ga_micro(size_type K, const double *A, size_type lda,
                            const double *B, size_type bsk, size_type bsj,
                            double *C, size_type ldc, bool acc) {
      V c[NR][NV];
      GA_UNROLL for (int j = 0; j < NR; ++j)
        GA_UNROLL for (int v = 0; v < NV; ++v)
          if (acc) std::memcpy(&c[j][v], C + v*VL + j*ldc, sizeof(V));
          else c[j][v] = V{};
      for (size_type k = 0; k < K; ++k) {
        V a[NV];
        GA_UNROLL for (int v = 0; v < NV; ++v)
          std::memcpy(&a[v], A + v*VL + k*lda, sizeof(V));
        const double *b = B + k*bsk;
        GA_UNROLL for (int j = 0; j < NR; ++j) {
          const double bj = b[j*bsj];
          GA_UNROLL for (int v = 0; v < NV; ++v) c[j][v] += a[v] * bj;
        }
      }
      GA_UNROLL for (int j = 0; j < NR; ++j)
        GA_UNROLL for (int v = 0; v < NV; ++v)
          std::memcpy(C + v*VL + j*ldc, &c[j][v], sizeof(V));
    }

    // Last m < MR rows: A and C copied into zero-padded blocks.
    template <typename V, int VL, int NV, int NR>
    GA_INLINE void ga_micro_padded(size_type m, size_type K, const double *A,
                                   size_type lda, const double *B,
                                   size_type bsk, size_type bsj, double *C,
                                   size_type ldc, bool acc, double *pa) {
      const int MR = NV*VL;
      double c[MR*NR];
      for (size_type k = 0; k < K; ++k) {
        std::memcpy(pa + k*MR, A + k*lda, m*sizeof(double));
        std::fill(pa + k*MR + m, pa + (k+1)*MR, 0.);
      }
      for (int j = 0; j < NR; ++j)
        for (int i = 0; i < MR; ++i)
          c[i + j*MR] = (acc && size_type(i) < m) ? C[i + j*ldc] : 0.;
      ga_micro<V, VL, NV, NR>(K, pa, MR, B, bsk, bsj, c, MR, true);
      for (int j = 0; j < NR; ++j)
        std::memcpy(C + j*ldc, c + j*MR, m*sizeof(double));
    }

#   if defined(__x86_64__)
    // Last m < 8 rows with masked loads and stores (AVX-512, MR = 8).
    template <int NR>
    __attribute__((target("avx512f,fma"), noinline))
    void ga_micro_mask_avx512(size_type m, size_type K, const double *A,
                              size_type lda, const double *B, size_type bsk,
                              size_type bsj, double *C, size_type ldc,
                              bool acc) {
      const __mmask8 mk = __mmask8((1u << m) - 1);
      __m512d c[NR];
      GA_UNROLL for (int j = 0; j < NR; ++j)
        c[j] = acc ? _mm512_maskz_loadu_pd(mk, C + j*ldc) : _mm512_setzero_pd();
      for (size_type k = 0; k < K; ++k) {
        const __m512d a = _mm512_maskz_loadu_pd(mk, A + k*lda);
        const double *b = B + k*bsk;
        GA_UNROLL for (int j = 0; j < NR; ++j)
          c[j] = _mm512_fmadd_pd(a, _mm512_set1_pd(b[j*bsj]), c[j]);
      }
      GA_UNROLL for (int j = 0; j < NR; ++j) _mm512_mask_storeu_pd(C + j*ldc, mk, c[j]);
    }

    // Last m < 8 rows with masked loads and stores (AVX2, MR = 2 x 4).
    template <int NR>
    __attribute__((target("avx2,fma"), noinline))
    void ga_micro_mask_avx2(size_type m, size_type K, const double *A,
                            size_type lda, const double *B, size_type bsk,
                            size_type bsj, double *C, size_type ldc,
                            bool acc) {
      const long long l0 = (long long)(m), l1 = l0 - 4;
      const __m256i m0 = _mm256_set_epi64x(-(l0 > 3), -(l0 > 2), -(l0 > 1), -1);
      const __m256i m1 = _mm256_set_epi64x(-(l1 > 3), -(l1 > 2), -(l1 > 1),
                                           -(l1 > 0));
      __m256d c0[NR], c1[NR];
      GA_UNROLL for (int j = 0; j < NR; ++j) {
        c0[j] = acc ? _mm256_maskload_pd(C + j*ldc, m0) : _mm256_setzero_pd();
        c1[j] = acc ? _mm256_maskload_pd(C + 4 + j*ldc, m1)
                    : _mm256_setzero_pd();
      }
      for (size_type k = 0; k < K; ++k) {
        const __m256d a0 = _mm256_maskload_pd(A + k*lda, m0),
                      a1 = _mm256_maskload_pd(A + 4 + k*lda, m1);
        const double *b = B + k*bsk;
        GA_UNROLL for (int j = 0; j < NR; ++j) {
          const __m256d bj = _mm256_set1_pd(b[j*bsj]);
          c0[j] = _mm256_fmadd_pd(a0, bj, c0[j]);
          c1[j] = _mm256_fmadd_pd(a1, bj, c1[j]);
        }
      }
      GA_UNROLL for (int j = 0; j < NR; ++j) {
        _mm256_maskstore_pd(C + j*ldc, m0, c0[j]);
        _mm256_maskstore_pd(C + 4 + j*ldc, m1, c1[j]);
      }
    }
#   endif

    typedef double v8d __attribute__((vector_size(64)));
    typedef double v4d __attribute__((vector_size(32)));
    typedef double v2d __attribute__((vector_size(16)));

    enum ga_edge { GA_EDGE_PADDED, GA_EDGE_AVX512, GA_EDGE_AVX2 };

    // All the rows of C for NR columns.
    template <typename V, int VL, int NV, int NR, ga_edge EDGE>
    GA_INLINE void ga_panel(size_type M, size_type K, const double *A,
                            size_type lda, const double *B, size_type bsk,
                            size_type bsj, double *C, size_type ldc,
                            bool acc, double *pa) {
      const size_type MR = NV*VL, M0 = M - M % MR;
      for (size_type i = 0; i < M0; i += MR)
        ga_micro<V, VL, NV, NR>(K, A+i, lda, B, bsk, bsj, C+i, ldc, acc);
      if (M0 == M) return;
#     if defined(__x86_64__)
      if (EDGE == GA_EDGE_AVX512) {
        ga_micro_mask_avx512<NR>(M-M0, K, A+M0, lda, B, bsk, bsj, C+M0, ldc,
                                 acc);
        return;
      }
      if (EDGE == GA_EDGE_AVX2) {
        ga_micro_mask_avx2<NR>(M-M0, K, A+M0, lda, B, bsk, bsj, C+M0, ldc,
                               acc);
        return;
      }
#     endif
      ga_micro_padded<V, VL, NV, NR>(M-M0, K, A+M0, lda, B, bsk, bsj, C+M0,
                                     ldc, acc, pa);
    }

    template <typename V, int VL, int NV, int NR, ga_edge EDGE>
    GA_INLINE void ga_gemm_blocked(bool transb, size_type M, size_type N,
                                   size_type K, const double *A,
                                   size_type lda, const double *B,
                                   size_type ldb, double *C, size_type ldc,
                                   bool acc) {
      static_assert(NR <= 12, "remaining columns limited to 11");
      const size_type bsk = transb ? ldb : 1, bsj = transb ? 1 : ldb;
      const size_type KB = 256; // K by blocks for the padded copy of A
      double pa[NV*VL*KB];
      for (size_type k0 = 0; k0 < K; k0 += KB) {
        const size_type kb = std::min(KB, K - k0);
        const double *Ak = A + k0*lda, *Bk = B + k0*bsk;
        const bool ac = acc || k0 > 0;
        size_type j = 0;
        for (; j + NR <= N; j += NR)
          ga_panel<V, VL, NV, NR, EDGE>(M, kb, Ak, lda, Bk+j*bsj, bsk, bsj,
                                        C+j*ldc, ldc, ac, pa);
        switch (N - j) { // remaining columns
#         define GA_REM_COLS(n) case n:                                      \
          if (n < NR) ga_panel<V, VL, NV, (n < NR ? n : 1), EDGE>            \
                        (M, kb, Ak, lda, Bk+j*bsj, bsk, bsj, C+j*ldc, ldc,    \
                         ac, pa);                                             \
          break;
          GA_REM_COLS(1) GA_REM_COLS(2) GA_REM_COLS(3) GA_REM_COLS(4)
          GA_REM_COLS(5) GA_REM_COLS(6) GA_REM_COLS(7) GA_REM_COLS(8)
          GA_REM_COLS(9) GA_REM_COLS(10) GA_REM_COLS(11)
#         undef GA_REM_COLS
          default: break;
        }
      }
    }

    typedef void (*ga_gemm_fn)(bool, size_type, size_type, size_type,
                               const double *, size_type, const double *,
                               size_type, double *, size_type, bool);

#   define GA_GEMM_VERSION(NAME, TARGET, V, VL, NV, NR, EDGE)                \
    TARGET void NAME(bool transb, size_type M, size_type N, size_type K,     \
                     const double *A, size_type lda, const double *B,        \
                     size_type ldb, double *C, size_type ldc, bool acc) {    \
      ga_gemm_blocked<V, VL, NV, NR, EDGE>(transb, M, N, K, A, lda, B, ldb,  \
                                           C, ldc, acc);                     \
    }

#   if defined(__x86_64__)
    GA_GEMM_VERSION(ga_gemm_avx512, __attribute__((target("avx512f,fma"))),
                    v8d, 8, 1, 12, GA_EDGE_AVX512)
    GA_GEMM_VERSION(ga_gemm_avx2, __attribute__((target("avx2,fma"))),
                    v4d, 4, 2, 6, GA_EDGE_AVX2)
    GA_GEMM_VERSION(ga_gemm_sse2, , v2d, 2, 2, 4, GA_EDGE_PADDED)

    ga_gemm_fn ga_select_gemm() {
      __builtin_cpu_init();
      if (__builtin_cpu_supports("avx512f")) return ga_gemm_avx512;
      if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"))
        return ga_gemm_avx2;
      return ga_gemm_sse2;
    }
#   else // AArch64: NEON, 32 vector registers
    GA_GEMM_VERSION(ga_gemm_neon, , v2d, 2, 4, 6, GA_EDGE_PADDED)

    ga_gemm_fn ga_select_gemm() { return ga_gemm_neon; }
#   endif
  }

  bool ga_gemm_native_available() { return true; }

  void ga_gemm_native(bool transb, size_type M, size_type N, size_type K,
                      const scalar_type *A, size_type lda,
                      const scalar_type *B, size_type ldb,
                      scalar_type *C, size_type ldc, bool acc) {
    static const ga_gemm_fn f = ga_select_gemm();
    f(transb, M, N, K, A, lda, B, ldb, C, ldc, acc);
  }

} /* end of namespace getfem */

#else

namespace getfem {

  bool ga_gemm_native_available() { return false; }

  void ga_gemm_native(bool, size_type, size_type, size_type,
                      const scalar_type *, size_type, const scalar_type *,
                      size_type, scalar_type *, size_type, bool)
  { GMM_ASSERT1(false, "No native gemm for this compiler or architecture"); }

} /* end of namespace getfem */

#endif
