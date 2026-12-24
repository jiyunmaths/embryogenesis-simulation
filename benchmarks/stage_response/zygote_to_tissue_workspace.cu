#include <cuda_runtime.h>

// The unweighted sum uses the existing compact workspace. Store only the
// additional response-weighted sum, then expand one tile of force inputs.
__global__ void weighted_sum(const float* phi, const double* response,
                             double* weighted, int size, int cells) {
    int v = blockIdx.x * blockDim.x + threadIdx.x;
    if (v >= size) return;
    double total = 0.;
    for (int i = 0; i < cells; ++i) {
        float p = phi[i * size + v];
        float s = p * (1.f - p);
        total += response[i] * double(s * s);
    }
    weighted[v] = total;
}

__global__ void expand_modulated(const float* phi, const float* squared,
                                  const double* sum, const double* weighted,
                                  const double* response, float* excluded,
                                  double* attraction, int size, int cells,
                                  double base, double beta) {
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= cells * size) return;
    int v = j % size;
    float p = phi[j];
    float s = p * (1.f - p);
    double r = response[j / size];
    excluded[j] = squared[v] - p * p;
    attraction[j] = base * (sum[v] + beta * r * weighted[v]
                             - (1. + beta * r * r) * double(s * s));
}

extern "C" int tissue_weighted_sum(const float* phi, const double* response,
                                   double* weighted, int size, int cells,
                                   cudaStream_t stream) {
    weighted_sum<<<(size + 255) / 256, 256, 0, stream>>>(phi, response, weighted, size, cells);
    return int(cudaGetLastError());
}

extern "C" int tissue_expand_modulated(const float* phi, const float* squared,
                                       const double* sum, const double* weighted,
                                       const double* response, float* excluded,
                                       double* attraction, int size, int cells,
                                       double base, double beta, cudaStream_t stream) {
    expand_modulated<<<(cells * size + 255) / 256, 256, 0, stream>>>(
        phi, squared, sum, weighted, response, excluded, attraction, size, cells, base, beta);
    return int(cudaGetLastError());
}
