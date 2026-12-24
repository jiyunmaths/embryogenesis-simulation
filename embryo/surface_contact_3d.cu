// Experimental three-phase Cartesian mechanics. PyTorch owns float64 arrays.
// No chemistry, cleavage, polarity or production-backend entry points.
#include <cuda_runtime.h>
#include <cmath>

__global__ void volumes_partial(const double* p,double* out,int size) {
  __shared__ double a[256],b[256];
  int t=threadIdx.x,v=blockIdx.x*256+t;
  double x=v<size?p[v]:0.,y=v<size?p[size+v]:0.;
  a[t]=x*x*(3.-2.*x);b[t]=y*y*(3.-2.*y);
  __syncthreads();
  for(int s=128;s;s>>=1){if(t<s){a[t]+=a[t+s];b[t]+=b[t+s];}__syncthreads();}
  if(!t){out[blockIdx.x]=a[0];out[gridDim.x+blockIdx.x]=b[0];}
}

__global__ void update(const double* p,const double* volumes,double* out,
 int nx,int ny,int nz,double dx,double eps,double gain,double kv,
 double target,double mobility,double dt) {
  int v=blockIdx.x*blockDim.x+threadIdx.x,size=nx*ny*nz;
  if(v>=size)return;
  int x=v/(ny*nz),y=(v/nz)%ny,z=v%nz;
  double u[3];
  for(int i=0;i<3;i++) {
    int idx=i*size+v;double q=p[idx],lap=0.;
    if(x+1<nx)lap+=p[idx+ny*nz]-q;if(x>0)lap+=p[idx-ny*nz]-q;
    if(y+1<ny)lap+=p[idx+nz]-q;if(y>0)lap+=p[idx-nz]-q;
    if(z+1<nz)lap+=p[idx+1]-q;if(z>0)lap+=p[idx-1]-q;
    double k=i<2?1.5:2.*gain-1.5;
    double g=k*(2.*q*(1.-q)*(1.-2.*q)-eps*eps*lap/(dx*dx));
    if(i<2)g+=kv*(volumes[i]-target)/target*6.*q*(1.-q);
    u[i]=q-dt*mobility*g;
  }
  double hi=u[0],mid=u[1],lo=u[2],tmp;
  if(hi<mid){tmp=hi;hi=mid;mid=tmp;}if(mid<lo){tmp=mid;mid=lo;lo=tmp;}
  if(hi<mid){tmp=hi;hi=mid;mid=tmp;}
  double tau=(hi+mid+lo-1.)/3.;
  if(lo<=tau){tau=(hi+mid-1.)/2.;if(mid<=tau)tau=hi-1.;}
  for(int i=0;i<3;i++)out[i*size+v]=fmax(u[i]-tau,0.);
}

extern "C" int sc_volumes(const double* p,double* out,int size,void* stream,int device){
  cudaError_t code=cudaSetDevice(device);if(code!=cudaSuccess)return int(code);
  volumes_partial<<<(size+255)/256,256,0,(cudaStream_t)stream>>>(p,out,size);
  return int(cudaGetLastError());
}
extern "C" int sc_step(const double* p,const double* volumes,double* out,
 int nx,int ny,int nz,double dx,double eps,double gain,double kv,
 double target,double mobility,double dt,void* stream,int device){
  cudaError_t code=cudaSetDevice(device);if(code!=cudaSuccess)return int(code);
  update<<<(nx*ny*nz+255)/256,256,0,(cudaStream_t)stream>>>(p,volumes,out,nx,ny,nz,
    dx,eps,gain,kv,target,mobility,dt);
  return int(cudaGetLastError());
}
extern "C" const char* sc_error(int code){return cudaGetErrorString((cudaError_t)code);}
