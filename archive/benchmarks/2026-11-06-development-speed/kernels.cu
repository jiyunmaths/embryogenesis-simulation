#include <cuda_runtime.h>
#include <cstdint>

// Off-diagonal A_ij=A0(1+beta*r_i*r_j): two sums, not a dense GEMM.
__global__ void adhesion_rank2(const double* fields, const double* response,
 double* out, long size, int cells, double base, double beta) {
 long v=(long)blockIdx.x*blockDim.x+threadIdx.x;
 if(v>=size)return;
 double total=0., weighted=0.;
 for(int j=0;j<cells;j++){
  double s=fields[(long)j*size+v];total+=s;weighted+=response[j]*s;
 }
 for(int i=0;i<cells;i++){
  double r=response[i],s=fields[(long)i*size+v];
  out[(long)i*size+v]=base*(total+beta*r*weighted-(1.+beta*r*r)*s);
 }
}

// Partial volume and Newton derivative; no full-grid double temporaries.
__global__ void projection_partial(const float* field,const double* carry,
 const int64_t* indices,const double* shifts,const int* status,double* partial,
 long size,int chunks) {
 __shared__ double sv[256],sd[256];
 int t=threadIdx.x,a=blockIdx.y,chunk=blockIdx.x;
 long v=(long)chunk*256+t;
 double volume=0.,slope=0.;
 if(v<size && status[a]==0){
  long index=indices[a]*size+v;
  double p=(double)field[index]+carry[index];
  double weight=6.*p*(1.-p);
  double candidate=fmin(1.,fmax(0.,p+shifts[a]*weight));
  volume=candidate*candidate*(3.-2.*candidate);
  slope=6.*candidate*(1.-candidate)*weight;
 }
 sv[t]=volume;sd[t]=slope;__syncthreads();
 for(int stride=128;stride;stride>>=1){
  if(t<stride){sv[t]+=sv[t+stride];sd[t]+=sd[t+stride];}__syncthreads();
 }
 if(t==0){partial[((long)a*2)*chunks+chunk]=sv[0];partial[((long)a*2+1)*chunks+chunk]=sd[0];}
}

__global__ void projection_update(const double* partial,const double* targets,
 double* shifts,int* status,int chunks,double voxel_volume) {
 __shared__ double sv[256],sd[256];int t=threadIdx.x,a=blockIdx.x;
 double v=0.,d=0.;
 for(int j=t;j<chunks;j+=256){v+=partial[((long)a*2)*chunks+j];d+=partial[((long)a*2+1)*chunks+j];}
 sv[t]=v;sd[t]=d;__syncthreads();
 for(int stride=128;stride;stride>>=1){
  if(t<stride){sv[t]+=sv[t+stride];sd[t]+=sd[t+stride];}__syncthreads();
 }
 if(t==0 && status[a]==0){
  double error=targets[a]-sv[0]*voxel_volume;
  double slope=sd[0]*voxel_volume;
  if(!isfinite(error)||!isfinite(slope)){status[a]=-1;}
  else if(fabs(error)<=1.e-7*targets[a]){status[a]=1;}
  else if(slope<=1.e-12){status[a]=-1;}
  else {shifts[a]+=error/slope;}
 }
}

__global__ void projection_store(float* field,double* carry,const int64_t* indices,
 const double* shifts,long size) {
 long v=(long)blockIdx.x*blockDim.x+threadIdx.x;int a=blockIdx.y;
 if(v>=size)return;
 long index=indices[a]*size+v;
 double p=(double)field[index]+carry[index];
 double weight=6.*p*(1.-p);
 double candidate=fmin(1.,fmax(0.,p+shifts[a]*weight));
 float visible=(float)candidate;field[index]=visible;carry[index]=candidate-(double)visible;
}

extern "C" int rank2(const double* fields,const double* response,double* out,
 long size,int cells,double base,double beta,void* stream,int device){
 cudaError_t e=cudaSetDevice(device);if(e!=cudaSuccess)return (int)e;
 adhesion_rank2<<<(size+255)/256,256,0,(cudaStream_t)stream>>>(fields,response,out,size,cells,base,beta);
 return (int)cudaGetLastError();
}
extern "C" int projection_iteration(const float* field,const double* carry,
 const int64_t* indices,const double* targets,double* shifts,int* status,
 double* partial,long size,int count,int chunks,double dx,void* stream,int device){
 cudaError_t e=cudaSetDevice(device);if(e!=cudaSuccess)return (int)e;
 auto s=(cudaStream_t)stream;
 projection_partial<<<dim3(chunks,count),256,0,s>>>(field,carry,indices,shifts,status,partial,size,chunks);
 projection_update<<<count,256,0,s>>>(partial,targets,shifts,status,chunks,dx*dx*dx);
 return (int)cudaGetLastError();
}
extern "C" int projection_finish(float* field,double* carry,const int64_t* indices,
 const double* shifts,long size,int count,void* stream,int device){
 cudaError_t e=cudaSetDevice(device);if(e!=cudaSuccess)return (int)e;
 projection_store<<<dim3((size+255)/256,count),256,0,(cudaStream_t)stream>>>(field,carry,indices,shifts,size);
 return (int)cudaGetLastError();
}
