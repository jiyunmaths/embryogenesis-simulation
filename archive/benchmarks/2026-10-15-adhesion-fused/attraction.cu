#include <cuda_runtime.h>
__global__ void attraction16(const double* __restrict__ fields,double* __restrict__ out,long n,double adhesion){
 long v=(long)blockIdx.x*blockDim.x+threadIdx.x;
 if(v>=n)return;
 double values[16];double total=0.;
 #pragma unroll
 for(int i=0;i<16;i++){values[i]=fields[(long)i*n+v];total+=values[i];}
 #pragma unroll
 for(int i=0;i<16;i++)out[(long)i*n+v]=adhesion*(total-values[i]);
}
extern "C" int attraction(const double* fields,double* out,long n,double adhesion,void* stream,int device){
 cudaError_t code=cudaSetDevice(device);if(code!=cudaSuccess)return (int)code;
 attraction16<<<(n+255)/256,256,0,(cudaStream_t)stream>>>(fields,out,n,adhesion);
 return (int)cudaGetLastError();
}
