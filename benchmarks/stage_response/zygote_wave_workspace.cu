// Same per-voxel sums and iteration order as spatial_arrays, exclusion and rank2
// at zero adhesion modulation. Retain one sum per voxel, expand only one force tile.
#include <cuda_runtime.h>

__global__ void summarize(const float* phi, float* h, float* shell, float* occupied,
                          float* squared, double* shell_sum, int n, int cells) {
    int v = blockDim.x * blockIdx.x + threadIdx.x;
    if (v >= n) return;
    float occ = 0, pp = 0;
    double ss = 0;
    for (int i = 0; i < cells; ++i) {
        int j = i*n+v;
        float p = phi[j], s = p*(1.f-p), p2 = p*p;
        float occ_i = p2*(3.f-2.f*p);
        h[j] = occ_i;
        shell[j] = s;
        occ += occ_i;
        pp += p2;
        ss += double(s*s);
    }
    occupied[v] = occ;
    squared[v] = pp;
    shell_sum[v] = ss;
}

__global__ void expand(const float* phi, const float* squared, const double* shell_sum,
                       float* excluded, double* attraction, int n, int cells, double adhesion) {
    int j = blockDim.x * blockIdx.x + threadIdx.x;
    if (j >= cells*n) return;
    int v = j%n;
    float p = phi[j], s = p*(1.f-p);
    excluded[j] = squared[v] - p*p;
    attraction[j] = adhesion*(shell_sum[v] - double(s*s));
}

extern "C" int workspace_summary(const float* phi, float* h, float* shell, float* occupied,
                                 float* squared, double* shell_sum, int size, int cells,
                                 cudaStream_t stream) {
    summarize<<<(size+255)/256,256,0,stream>>>(phi,h,shell,occupied,squared,shell_sum,size,cells);
    return int(cudaGetLastError());
}
extern "C" int workspace_expand(const float* phi, const float* squared, const double* shell_sum,
                                float* ex, double* att, int size, int cells, double base,
                                cudaStream_t stream) {
    expand<<<(cells*size+255)/256,256,0,stream>>>(phi,squared,shell_sum,ex,att,size,cells,base);
    return int(cudaGetLastError());
}
