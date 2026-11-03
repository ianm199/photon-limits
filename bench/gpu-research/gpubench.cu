// Micro-benchmarks for docs/archive/gpu-performance-plan.md. One JSON object per line on stdout.
//
//   gemm      fp64 GEMM at solver-rs shapes, native and cuBLAS fixed-point emulation (Ozaki), plus f32
//             outer:  X(n x n) = U V^T, k = r            (today's dense-block outer product)
//             struct: C(n x r) = G(n x n) D(n x r)       (a structured pixel-row operator)
//   zgemm     complex fp64 G(N x N) Z(N x r), native and emulated (LDOS dense-G route)
//   fft       batched 2D convolution (forward FFT, pointwise product, inverse), Z2Z and C2C
//   spmv      the g1-modeconv-120x192 row shape (3,201 rows of 4,800 + one row of 5,124,801):
//             one-warp-per-row kernel as in solver-rs, cuSPARSE CSR ALG1 and ALG2
//   lbfgs     L-BFGS two-loop on the device (stream launches, CUDA graph) against one host thread
//   xfer      host<->device copy of one factor, pageable and pinned
//
// Build: nvcc -O3 -std=c++17 -arch=native gpubench.cu -lcublas -lcufft -lcusparse -o gpubench
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cufft.h>
#include <cusparse.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#define CK(x)                                                                                 \
  do {                                                                                        \
    cudaError_t e_ = (x);                                                                     \
    if (e_ != cudaSuccess) {                                                                  \
      fprintf(stderr, "%s:%d %s: %s\n", __FILE__, __LINE__, #x, cudaGetErrorString(e_));      \
      exit(1);                                                                                \
    }                                                                                         \
  } while (0)

static std::string gpu_name;
static cublasHandle_t blas;
static cudaStream_t st;

static void emit(const std::string& s) {
  printf("{\"gpu\":\"%s\",%s}\n", gpu_name.c_str(), s.c_str());
  fflush(stdout);
}

static std::string fmt(const char* f, ...) {
  char buf[2048];
  va_list ap;
  va_start(ap, f);
  vsnprintf(buf, sizeof buf, f, ap);
  va_end(ap);
  return buf;
}

// Times fn over enough repetitions to cover ~min_ms; returns ms per call.
template <class F>
static double time_ms(F fn, double min_ms = 150, int max_reps = 500) {
  fn();
  CK(cudaStreamSynchronize(st));
  cudaEvent_t a, b;
  CK(cudaEventCreate(&a));
  CK(cudaEventCreate(&b));
  CK(cudaEventRecord(a, st));
  fn();
  CK(cudaEventRecord(b, st));
  CK(cudaEventSynchronize(b));
  float one;
  CK(cudaEventElapsedTime(&one, a, b));
  int reps = std::max(1, std::min(max_reps, (int)std::ceil(min_ms / std::max(one, 1e-3f))));
  CK(cudaEventRecord(a, st));
  for (int i = 0; i < reps; i++) fn();
  CK(cudaEventRecord(b, st));
  CK(cudaEventSynchronize(b));
  float tot;
  CK(cudaEventElapsedTime(&tot, a, b));
  CK(cudaEventDestroy(a));
  CK(cudaEventDestroy(b));
  return tot / reps;
}

// ---------------------------------------------------------------- data
// "smooth": a decaying oscillating kernel like a Green's function block, entries 1 to ~1e-2.
// "wide":   log-uniform magnitudes over 1e-8..1 with random signs (stress for the emulation's exponent span).
static void fill_matrix(std::vector<double>& a, int rows, int cols, const char* kind, unsigned seed) {
  std::mt19937_64 g(seed);
  std::uniform_real_distribution<double> u(0, 1);
  a.resize((size_t)rows * cols);
  bool wide = !strcmp(kind, "wide");
  for (int j = 0; j < cols; j++)
    for (int i = 0; i < rows; i++) {
      double v;
      if (wide) {
        v = std::pow(10.0, -8.0 * u(g)) * (u(g) < 0.5 ? -1 : 1);
      } else {
        double d = std::fabs((double)i - j);
        v = std::sin(0.37 * (i + 1) + 0.11 * (j + 1)) / std::sqrt(1.0 + d);
      }
      a[(size_t)j * rows + i] = v;
    }
}

static void fill_normal(std::vector<double>& a, size_t n, unsigned seed) {
  std::mt19937_64 g(seed);
  std::normal_distribution<double> d(0, 1);
  a.resize(n);
  for (auto& x : a) x = d(g);
}

template <class T>
static T* dup(const std::vector<T>& h) {
  T* d;
  CK(cudaMalloc(&d, h.size() * sizeof(T)));
  CK(cudaMemcpy(d, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
  return d;
}

static double max_rel_diff(const std::vector<double>& a, const std::vector<double>& b) {
  double num = 0, den = 0;
  for (size_t i = 0; i < a.size(); i++) {
    num = std::max(num, std::fabs(a[i] - b[i]));
    den = std::max(den, std::fabs(b[i]));
  }
  return num / den;
}

// ---------------------------------------------------------------- gemm
static void bench_gemm(int n, int r, const char* shape, const char* data) {
  bool outer = !strcmp(shape, "outer");
  // outer: C(n x n) = A^T B with A, B r x n.  struct: C(n x r) = A(n x n) B(n x r).
  int m = n, nn = outer ? n : r, k = outer ? r : n;
  int lda = outer ? r : n, ldb = outer ? r : n, ldc = n;
  cublasOperation_t ta = outer ? CUBLAS_OP_T : CUBLAS_OP_N;
  std::vector<double> ha, hb;
  if (outer) {
    fill_normal(ha, (size_t)r * n, 1);
    fill_normal(hb, (size_t)r * n, 2);
  } else {
    fill_matrix(ha, n, n, data, 3);
    fill_normal(hb, (size_t)n * r, 4);
  }
  double* A = dup(ha);
  double* B = dup(hb);
  size_t csz = (size_t)m * nn;
  double *C0, *C1;
  CK(cudaMalloc(&C0, csz * 8));
  CK(cudaMalloc(&C1, csz * 8));
  double one = 1, zero = 0;
  double flops = 2.0 * m * nn * k;

  auto native = [&] { cublasDgemm(blas, ta, CUBLAS_OP_N, m, nn, k, &one, A, lda, B, ldb, &zero, C0, ldc); };
  double t_nat = time_ms(native);
  cublasStatus_t es = CUBLAS_STATUS_SUCCESS;
  auto emul = [&] {
    es = cublasGemmEx(blas, ta, CUBLAS_OP_N, m, nn, k, &one, A, CUDA_R_64F, lda, B, CUDA_R_64F, ldb, &zero, C1, CUDA_R_64F,
                      ldc, CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT, CUBLAS_GEMM_DEFAULT);
  };
  double t_emu = time_ms(emul);
  std::vector<double> c0(csz), c1(csz);
  CK(cudaMemcpy(c0.data(), C0, csz * 8, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(c1.data(), C1, csz * 8, cudaMemcpyDeviceToHost));
  double err = es == CUBLAS_STATUS_SUCCESS ? max_rel_diff(c1, c0) : -1;

  // f32 reference for the f32 phase.
  std::vector<float> fa(ha.begin(), ha.end()), fb(hb.begin(), hb.end());
  float* FA = dup(fa);
  float* FB = dup(fb);
  float* FC;
  CK(cudaMalloc(&FC, csz * 4));
  float onef = 1, zerof = 0;
  double t_f32 = time_ms([&] { cublasSgemm(blas, ta, CUBLAS_OP_N, m, nn, k, &onef, FA, lda, FB, ldb, &zerof, FC, ldc); });
  emit(fmt("\"bench\":\"gemm\",\"shape\":\"%s\",\"data\":\"%s\",\"n\":%d,\"r\":%d,\"gflop\":%.4f,"
           "\"ms_f64\":%.4f,\"tflops_f64\":%.3f,\"ms_f64_emul\":%.4f,\"tflops_f64_emul\":%.3f,\"emul_status\":%d,"
           "\"emul_rel_diff\":%.3e,\"ms_f32\":%.4f,\"tflops_f32\":%.3f",
           shape, data, n, r, flops / 1e9, t_nat, flops / t_nat / 1e9, t_emu, flops / t_emu / 1e9, (int)es, err, t_f32,
           flops / t_f32 / 1e9));
  cudaFree(A), cudaFree(B), cudaFree(C0), cudaFree(C1), cudaFree(FA), cudaFree(FB), cudaFree(FC);
}

// G_ij = exp(i a) / sqrt(1 + |i-j|), a = 0.7 |i-j| + 0.013 i: a smooth complex Green's-like block.
__global__ void fill_green(cuDoubleComplex* G, int N, long total) {
  long t = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (t >= total) return;
  long j = t / N, i = t % N;
  double d = fabs((double)i - (double)j), a = 0.7 * d + 0.013 * i, s = 1.0 / sqrt(1.0 + d);
  G[t] = make_cuDoubleComplex(cos(a) * s, sin(a) * s);
}

static void bench_zgemm(int N, int r) {
  size_t gsz = (size_t)N * N;
  cuDoubleComplex *G, *Z, *C0, *C1;
  if (cudaMalloc(&G, gsz * 16) != cudaSuccess) {
    cudaGetLastError();
    emit(fmt("\"bench\":\"zgemm\",\"N\":%d,\"r\":%d,\"skipped\":\"out of memory\"", N, r));
    return;
  }
  CK(cudaMalloc(&Z, (size_t)N * r * 16));
  CK(cudaMalloc(&C0, (size_t)N * r * 16));
  CK(cudaMalloc(&C1, (size_t)N * r * 16));
  // Fill on the device: a smooth kernel, no host copy of a multi-GB matrix.
  std::vector<cuDoubleComplex> hz((size_t)N * r);
  std::mt19937_64 g(5);
  std::normal_distribution<double> d(0, 1);
  for (auto& x : hz) x = make_cuDoubleComplex(d(g), d(g));
  CK(cudaMemcpy(Z, hz.data(), hz.size() * 16, cudaMemcpyHostToDevice));
  fill_green<<<(unsigned)((gsz + 255) / 256), 256, 0, st>>>(G, N, (long)gsz);
  CK(cudaStreamSynchronize(st));
  cuDoubleComplex one = make_cuDoubleComplex(1, 0), zero = make_cuDoubleComplex(0, 0);
  double flops = 8.0 * N * (double)N * r;
  double t_nat = time_ms([&] { cublasZgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, N, r, N, &one, G, N, Z, N, &zero, C0, N); }, 300, 20);
  cublasStatus_t es = CUBLAS_STATUS_SUCCESS;
  double t_emu = time_ms(
      [&] {
        es = cublasGemmEx(blas, CUBLAS_OP_N, CUBLAS_OP_N, N, r, N, &one, G, CUDA_C_64F, N, Z, CUDA_C_64F, N, &zero, C1,
                          CUDA_C_64F, N, CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT, CUBLAS_GEMM_DEFAULT);
      },
      300, 20);
  std::vector<double> c0((size_t)N * r * 2), c1((size_t)N * r * 2);
  CK(cudaMemcpy(c0.data(), C0, c0.size() * 8, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(c1.data(), C1, c1.size() * 8, cudaMemcpyDeviceToHost));
  double err = es == CUBLAS_STATUS_SUCCESS ? max_rel_diff(c1, c0) : -1;
  emit(fmt("\"bench\":\"zgemm\",\"N\":%d,\"r\":%d,\"G_GB\":%.2f,\"tflop\":%.4f,\"ms_f64\":%.3f,\"tflops_f64\":%.3f,"
           "\"ms_f64_emul\":%.3f,\"tflops_f64_emul\":%.3f,\"emul_status\":%d,\"emul_rel_diff\":%.3e",
           N, r, gsz * 16 / 1e9, flops / 1e12, t_nat, flops / t_nat / 1e9, t_emu, flops / t_emu / 1e9, (int)es, err));
  cudaFree(G), cudaFree(Z), cudaFree(C0), cudaFree(C1);
}

// ---------------------------------------------------------------- fft
__global__ void zmul(cuDoubleComplex* a, const cuDoubleComplex* k, int nk, long total) {
  long t = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (t >= total) return;
  a[t] = cuCmul(a[t], k[t % nk]);
}
__global__ void cmul(cuComplex* a, const cuComplex* k, int nk, long total) {
  long t = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (t >= total) return;
  a[t] = cuCmulf(a[t], k[t % nk]);
}

static void bench_fft(int g, int batch) {
  long n = (long)g * g, tot = n * batch;
  int dims[2] = {g, g};
  unsigned blocks = (unsigned)((tot + 255) / 256);
  {
    cufftHandle p;
    cufftPlanMany(&p, 2, dims, nullptr, 1, n, nullptr, 1, n, CUFFT_Z2Z, batch);
    cufftSetStream(p, st);
    cuDoubleComplex *a, *b, *k;
    CK(cudaMalloc(&a, tot * 16));
    CK(cudaMalloc(&b, tot * 16));
    CK(cudaMalloc(&k, n * 16));
    CK(cudaMemset(a, 0, tot * 16));
    CK(cudaMemset(k, 0, n * 16));
    double t = time_ms([&] {
      cufftExecZ2Z(p, a, b, CUFFT_FORWARD);
      zmul<<<blocks, 256, 0, st>>>(b, k, (int)n, tot);
      cufftExecZ2Z(p, b, a, CUFFT_INVERSE);
    });
    double gb = 6.0 * tot * 16 / 1e9;  // rough: 2 FFTs at ~2 passes each, plus the product (read, write)
    emit(fmt("\"bench\":\"fft\",\"prec\":\"z2z\",\"grid\":%d,\"batch\":%d,\"ms_per_batch\":%.4f,\"us_per_field\":%.2f,"
             "\"gflop\":%.3f,\"min_gb_moved\":%.3f",
             g, batch, t, 1000 * t / batch, 2 * 5.0 * tot * std::log2((double)n) / 1e9, gb));
    cufftDestroy(p);
    cudaFree(a), cudaFree(b), cudaFree(k);
  }
  {
    cufftHandle p;
    cufftPlanMany(&p, 2, dims, nullptr, 1, n, nullptr, 1, n, CUFFT_C2C, batch);
    cufftSetStream(p, st);
    cuComplex *a, *b, *k;
    CK(cudaMalloc(&a, tot * 8));
    CK(cudaMalloc(&b, tot * 8));
    CK(cudaMalloc(&k, n * 8));
    CK(cudaMemset(a, 0, tot * 8));
    CK(cudaMemset(k, 0, n * 8));
    double t = time_ms([&] {
      cufftExecC2C(p, a, b, CUFFT_FORWARD);
      cmul<<<blocks, 256, 0, st>>>(b, k, (int)n, tot);
      cufftExecC2C(p, b, a, CUFFT_INVERSE);
    });
    emit(fmt("\"bench\":\"fft\",\"prec\":\"c2c\",\"grid\":%d,\"batch\":%d,\"ms_per_batch\":%.4f,\"us_per_field\":%.2f", g,
             batch, t, 1000 * t / batch));
    cufftDestroy(p);
    cudaFree(a), cudaFree(b), cudaFree(k);
  }
}

// ---------------------------------------------------------------- spmv
__global__ void csr_spmv_warp(const int* ptr, const int* idx, const double* val, const double* x, double* y, int nrows) {
  int warp = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
  int lane = threadIdx.x % 32;
  if (warp >= nrows) return;
  double s = 0;
  for (int q = ptr[warp] + lane; q < ptr[warp + 1]; q += 32) s += val[q] * x[idx[q]];
  for (int off = 16; off > 0; off /= 2) s += __shfl_down_sync(0xffffffff, s, off);
  if (lane == 0) y[warp] = s;
}

static void bench_spmv() {
  const int n = 3201, per = 4800;
  const long ncols = (long)n * (n + 1) / 2;  // 5,124,801: the hot row covers the whole pattern
  const int rows = n + 1;
  std::vector<int> ptr(rows + 1, 0), idx;
  idx.reserve((size_t)n * per + ncols);
  for (int i = 0; i < n; i++) {
    // Pattern positions of row i of an upper-triangular packed matrix: spread over the whole range.
    std::vector<int> c(per);
    for (int t = 0; t < per; t++) c[t] = (int)(((long)t * ncols / per + (long)i * 997) % ncols);
    std::sort(c.begin(), c.end());
    idx.insert(idx.end(), c.begin(), c.end());
    ptr[i + 1] = (int)idx.size();
  }
  for (long c = 0; c < ncols; c++) idx.push_back((int)c);
  ptr[rows] = (int)idx.size();
  long nnz = (long)idx.size();
  std::vector<double> val, xh;
  fill_normal(val, nnz, 7);
  fill_normal(xh, ncols, 8);
  int* dptr = dup(ptr);
  int* didx = dup(idx);
  double* dval = dup(val);
  double* dx = dup(xh);
  double *dy, *dy2;
  CK(cudaMalloc(&dy, rows * 8));
  CK(cudaMalloc(&dy2, rows * 8));
  double bytes = nnz * 12.0 + nnz * 8.0;  // values + indices + gathered x (upper bound on DRAM traffic)
  unsigned blocks = (unsigned)((32L * rows + 255) / 256);
  double t_warp = time_ms([&] { csr_spmv_warp<<<blocks, 256, 0, st>>>(dptr, didx, dval, dx, dy, rows); }, 300, 50);
  emit(fmt("\"bench\":\"spmv\",\"impl\":\"warp_per_row\",\"nnz\":%ld,\"hot_row\":%ld,\"ms\":%.4f,\"GBps\":%.1f", nnz, ncols,
           t_warp, bytes / t_warp / 1e6));

  cusparseHandle_t sp;
  cusparseCreate(&sp);
  cusparseSetStream(sp, st);
  cusparseSpMatDescr_t A;
  cusparseDnVecDescr_t X, Y;
  cusparseCreateCsr(&A, rows, ncols, nnz, dptr, didx, dval, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO,
                    CUDA_R_64F);
  cusparseCreateDnVec(&X, ncols, dx, CUDA_R_64F);
  cusparseCreateDnVec(&Y, rows, dy2, CUDA_R_64F);
  double one = 1, zero = 0;
  std::vector<double> y1(rows), y2(rows);
  CK(cudaMemcpy(y1.data(), dy, rows * 8, cudaMemcpyDeviceToHost));
  for (auto alg : {CUSPARSE_SPMV_CSR_ALG1, CUSPARSE_SPMV_CSR_ALG2}) {
    size_t ws = 0;
    cusparseSpMV_bufferSize(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, A, X, &zero, Y, CUDA_R_64F, alg, &ws);
    void* buf = nullptr;
    CK(cudaMalloc(&buf, std::max<size_t>(ws, 16)));
    cusparseSpMV_preprocess(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, A, X, &zero, Y, CUDA_R_64F, alg, buf);
    double t = time_ms([&] { cusparseSpMV(sp, CUSPARSE_OPERATION_NON_TRANSPOSE, &one, A, X, &zero, Y, CUDA_R_64F, alg, buf); },
                       300, 500);
    CK(cudaMemcpy(y2.data(), dy2, rows * 8, cudaMemcpyDeviceToHost));
    emit(fmt("\"bench\":\"spmv\",\"impl\":\"cusparse_%s\",\"nnz\":%ld,\"ms\":%.4f,\"GBps\":%.1f,\"rel_diff_vs_warp\":%.2e",
             alg == CUSPARSE_SPMV_CSR_ALG1 ? "alg1" : "alg2", nnz, t, bytes / t / 1e6, max_rel_diff(y2, y1)));
    cudaFree(buf);
  }
  cusparseDestroySpMat(A);
  cusparseDestroyDnVec(X);
  cusparseDestroyDnVec(Y);
  cusparseDestroy(sp);
  cudaFree(dptr), cudaFree(didx), cudaFree(dval), cudaFree(dx), cudaFree(dy), cudaFree(dy2);
}

// ---------------------------------------------------------------- lbfgs two-loop
constexpr int NB = 256;  // partial-sum blocks, fixed so the reduction order is fixed
__global__ void dot_part(const double* a, const double* b, long n, double* part) {
  __shared__ double sh[256];
  double s = 0;
  for (long i = blockIdx.x * 256L + threadIdx.x; i < n; i += 256L * NB) s += a[i] * b[i];
  sh[threadIdx.x] = s;
  __syncthreads();
  for (int o = 128; o > 0; o /= 2) {
    if (threadIdx.x < o) sh[threadIdx.x] += sh[threadIdx.x + o];
    __syncthreads();
  }
  if (threadIdx.x == 0) part[blockIdx.x] = sh[0];
}
// x += c * y with c = sign * rho * sum(part) (+ base[i] when base != null). Every block reduces the
// partials in the same order; block 0 stores the coefficient.
__global__ void axpy_part(double* x, const double* y, long n, const double* part, double rho, double* store, const double* base,
                          int mode) {
  __shared__ double sh[NB];
  __shared__ double coef;
  sh[threadIdx.x] = part[threadIdx.x];
  __syncthreads();
  for (int o = NB / 2; o > 0; o /= 2) {
    if (threadIdx.x < o) sh[threadIdx.x] += sh[threadIdx.x + o];
    __syncthreads();
  }
  if (threadIdx.x == 0) {
    double a = rho * sh[0];
    if (mode == 0) {  // first loop: alpha = rho s.q ; q -= alpha y
      if (blockIdx.x == 0) *store = a;
      coef = -a;
    } else {  // second loop: beta = rho y.r ; r += (alpha - beta) s
      coef = *base - a;
    }
  }
  __syncthreads();
  for (long i = blockIdx.x * 256L + threadIdx.x; i < n; i += 256L * gridDim.x) x[i] += coef * y[i];
}
__global__ void scale_k(double* x, long n, double g) {
  for (long i = blockIdx.x * 256L + threadIdx.x; i < n; i += 256L * gridDim.x) x[i] *= g;
}

static void bench_lbfgs(long N, int m) {
  std::vector<double> h;
  fill_normal(h, N, 11);
  double* g = dup(h);
  std::vector<double*> S(m), Y(m);
  std::vector<std::vector<double>> hs(m), hy(m);
  for (int i = 0; i < m; i++) {
    fill_normal(hs[i], N, 100 + i);
    fill_normal(hy[i], N, 200 + i);
    S[i] = dup(hs[i]);
    Y[i] = dup(hy[i]);
  }
  std::vector<double> rho(m);
  for (int i = 0; i < m; i++) rho[i] = 1.0 / N;
  double *q, *part, *alpha;
  CK(cudaMalloc(&q, N * 8));
  CK(cudaMalloc(&part, NB * 8));
  CK(cudaMalloc(&alpha, m * 8));
  unsigned grid = (unsigned)std::min<long>(1024, (N + 255) / 256);
  auto two_loop = [&] {
    cudaMemcpyAsync(q, g, N * 8, cudaMemcpyDeviceToDevice, st);
    for (int i = m - 1; i >= 0; i--) {
      dot_part<<<NB, 256, 0, st>>>(S[i], q, N, part);
      axpy_part<<<grid, 256, 0, st>>>(q, Y[i], N, part, rho[i], alpha + i, nullptr, 0);
    }
    scale_k<<<grid, 256, 0, st>>>(q, N, 0.9);
    for (int i = 0; i < m; i++) {
      dot_part<<<NB, 256, 0, st>>>(Y[i], q, N, part);
      axpy_part<<<grid, 256, 0, st>>>(q, S[i], N, part, rho[i], nullptr, alpha + i, 1);
    }
  };
  double t_stream = time_ms(two_loop, 200, 2000);
  cudaGraph_t gr;
  cudaGraphExec_t ge;
  CK(cudaStreamBeginCapture(st, cudaStreamCaptureModeGlobal));
  two_loop();
  CK(cudaStreamEndCapture(st, &gr));
  CK(cudaGraphInstantiate(&ge, gr, 0));
  double t_graph = time_ms([&] { cudaGraphLaunch(ge, st); }, 200, 2000);
  // Stream version with a host sync after every kernel pair, as a host-driven loop would.
  double t_sync = time_ms(
      [&] {
        cudaMemcpyAsync(q, g, N * 8, cudaMemcpyDeviceToDevice, st);
        for (int i = m - 1; i >= 0; i--) {
          dot_part<<<NB, 256, 0, st>>>(S[i], q, N, part);
          axpy_part<<<grid, 256, 0, st>>>(q, Y[i], N, part, rho[i], alpha + i, nullptr, 0);
          cudaStreamSynchronize(st);
        }
        scale_k<<<grid, 256, 0, st>>>(q, N, 0.9);
        for (int i = 0; i < m; i++) {
          dot_part<<<NB, 256, 0, st>>>(Y[i], q, N, part);
          axpy_part<<<grid, 256, 0, st>>>(q, S[i], N, part, rho[i], nullptr, alpha + i, 1);
          cudaStreamSynchronize(st);
        }
      },
      200, 2000);
  // One host thread, same arithmetic.
  std::vector<double> hq(N), al(m);
  auto host = [&] {
    std::copy(h.begin(), h.end(), hq.begin());
    for (int i = m - 1; i >= 0; i--) {
      double s = 0;
      for (long j = 0; j < N; j++) s += hs[i][j] * hq[j];
      al[i] = rho[i] * s;
      for (long j = 0; j < N; j++) hq[j] -= al[i] * hy[i][j];
    }
    for (long j = 0; j < N; j++) hq[j] *= 0.9;
    for (int i = 0; i < m; i++) {
      double s = 0;
      for (long j = 0; j < N; j++) s += hy[i][j] * hq[j];
      double b = rho[i] * s;
      for (long j = 0; j < N; j++) hq[j] += (al[i] - b) * hs[i][j];
    }
  };
  host();
  int hreps = N > 2000000 ? 3 : 20;
  auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < hreps; i++) host();
  double t_host = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / hreps;
  std::vector<double> dq(N);
  CK(cudaMemcpy(dq.data(), q, N * 8, cudaMemcpyDeviceToHost));
  emit(fmt("\"bench\":\"lbfgs\",\"N\":%ld,\"m\":%d,\"kernels\":%d,\"MB_moved\":%.1f,\"us_stream\":%.1f,\"us_graph\":%.1f,"
           "\"us_sync_each\":%.1f,\"us_host_1thread\":%.1f,\"rel_diff_host\":%.2e",
           N, m, 4 * m + 2, (8.0 * m + 3) * N * 8 / 1e6, 1000 * t_stream, 1000 * t_graph, 1000 * t_sync, 1000 * t_host,
           max_rel_diff(dq, hq)));
  cudaGraphExecDestroy(ge);
  cudaGraphDestroy(gr);
  for (int i = 0; i < m; i++) cudaFree(S[i]), cudaFree(Y[i]);
  cudaFree(g), cudaFree(q), cudaFree(part), cudaFree(alpha);
}

// ---------------------------------------------------------------- transfers
static void bench_xfer(long N) {
  std::vector<double> pageable(N, 1.0);
  double* pinned;
  CK(cudaMallocHost(&pinned, N * 8));
  double* d;
  CK(cudaMalloc(&d, N * 8));
  double t_pg = time_ms([&] { cudaMemcpyAsync(d, pageable.data(), N * 8, cudaMemcpyHostToDevice, st); });
  double t_pn = time_ms([&] { cudaMemcpyAsync(d, pinned, N * 8, cudaMemcpyHostToDevice, st); });
  double t_dpg = time_ms([&] { cudaMemcpyAsync(pageable.data(), d, N * 8, cudaMemcpyDeviceToHost, st); });
  emit(fmt("\"bench\":\"xfer\",\"MB\":%.2f,\"us_h2d_pageable\":%.1f,\"us_h2d_pinned\":%.1f,\"us_d2h_pageable\":%.1f", N * 8 / 1e6,
           1000 * t_pg, 1000 * t_pn, 1000 * t_dpg));
  cudaFreeHost(pinned);
  cudaFree(d);
}

int main(int argc, char** argv) {
  std::string only = argc > 1 ? argv[1] : "all";
  cudaDeviceProp p;
  CK(cudaGetDeviceProperties(&p, 0));
  gpu_name = p.name;
  CK(cudaStreamCreate(&st));
  cublasCreate(&blas);
  cublasSetStream(blas, st);
  void* ws;
  size_t wsz = 1ull << 30;
  CK(cudaMalloc(&ws, wsz));
  cublasSetWorkspace(blas, ws, wsz);
  cublasStatus_t es = cublasSetEmulationStrategy(blas, CUBLAS_EMULATION_STRATEGY_EAGER);
  int cv;
  cublasGetVersion(blas, &cv);
  emit(fmt("\"bench\":\"info\",\"cc\":\"%d.%d\",\"sms\":%d,\"l2_MB\":%.0f,\"mem_GB\":%.1f,\"cublas\":%d,\"set_emul_status\":%d",
           p.major, p.minor, p.multiProcessorCount, p.l2CacheSize / 1048576.0, p.totalGlobalMem / 1e9, cv, (int)es));
  auto want = [&](const char* b) { return only == "all" || only == b; };
  if (want("xfer")) bench_xfer(3201L * 81);
  if (want("lbfgs")) {
    bench_lbfgs(3201L * 81, 10);
    bench_lbfgs(156801L * 50, 10);
  }
  if (want("spmv")) bench_spmv();
  if (want("gemm")) {
    for (int n : {801, 3201, 7321})
      for (int r : {41, 81, 161}) {
        bench_gemm(n, r, "outer", "normal");
        bench_gemm(n, r, "struct", "smooth");
      }
    bench_gemm(3201, 81, "struct", "wide");
    bench_gemm(7321, 81, "struct", "wide");
    bench_gemm(15000, 100, "struct", "smooth");
  }
  if (want("fft")) {
    bench_fft(560, 50);
    bench_fft(800, 50);
  }
  if (want("zgemm")) {
    bench_zgemm(6400, 50);
    bench_zgemm(20000, 50);
    bench_zgemm(40000, 50);
  }
  return 0;
}
