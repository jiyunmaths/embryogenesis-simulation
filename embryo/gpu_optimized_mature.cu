#include "gpu_precision_kernels.cu"
__global__ void partial_geometry_fast(const float* phi,const float* h,const float* shell,
 const float* occupied,double* partial,int n,int chunks,double dx,double extent) {
 __shared__ double sums[8][256];int t=threadIdx.x,cell=blockIdx.y,chunk=blockIdx.x;
 int size=n*n*n,plane=n*n,v=chunk*256+t,index=cell*size+v;
 double val[8]={};
 if(v<size){
  int i=v/plane,j=(v/n)%n,k=v%n;
  val[0]=h[index];val[1]=val[0]*((i+.5)*dx-extent);
  val[2]=val[0]*((j+.5)*dx-extent);val[3]=val[0]*((k+.5)*dx-extent);val[4]=shell[index];
  float d=float(dx),gx=(phi[index+(i<n-1?plane:0)]-phi[index-(i>0?plane:0)])/((i==0||i==n-1)?d:2.f*d);
  float gy=(phi[index+(j<n-1?n:0)]-phi[index-(j>0?n:0)])/((j==0||j==n-1)?d:2.f*d);
  float gz=(phi[index+(k<n-1?1:0)]-phi[index-(k>0?1:0)])/((k==0||k==n-1)?d:2.f*d);
  float length=fmaxf(sqrtf(gx*gx+gy*gy+gz*gz),1.e-10f);
  float blocked=fminf(1.f,fmaxf(0.f,2.f*(occupied[v]-h[index])));
  float weight=shell[index]*(1.f-blocked);
  val[5]=(-gx/length)*weight;val[6]=(-gy/length)*weight;val[7]=(-gz/length)*weight;
 }
 for(int q=0;q<8;q++)sums[q][t]=val[q];__syncthreads();
 for(int s=128;s>=32;s>>=1){if(t<s)for(int q=0;q<8;q++)sums[q][t]+=sums[q][t+s];__syncthreads();}
 if(t<32){
  for(int q=0;q<8;q++){
   double x=sums[q][t];
   for(int off=16;off;off>>=1){double y=__shfl_down_sync(0xffffffff,x,off);if(t<off)x+=y;}
   if(t==0)partial[(cell*8+q)*chunks+chunk]=x;
  }
 }
}
template<class T> __global__ void gamma_fast(T* gamma,const double* centers,
 const double* polarity,const double* tensions,int cells,int n,T dx,T extent,T width,T contrast) {
 size_t index=(size_t)blockIdx.x*blockDim.x+threadIdx.x,size=(size_t)n*n*n;
 if(index>=size*cells)return;
 int cell=index/size;size_t v=index%size;int i=v/(n*n),j=(v/n)%n,k=v%n;
 T x=(T(i)+T(.5))*dx-extent-T(centers[3*cell]);
 T y=(T(j)+T(.5))*dx-extent-T(centers[3*cell+1]);
 T z=(T(k)+T(.5))*dx-extent-T(centers[3*cell+2]);
 T r=sqrt(x*x+y*y+z*z+width*width);
 T inv=T(1)/r;
 gamma[index]=T(tensions[cell])*(T(1)-contrast*(T(polarity[3*cell])*(x*inv)+T(polarity[3*cell+1])*(y*inv)+T(polarity[3*cell+2])*(z*inv)));
}

__global__ void precision_force_fast(const float* phi,const float* excluded,
 const double* attract,const double* gamma,const double* vf,float* out,
 double* carry,int* rounding,int cells,int n,double dx,double width,
 double repulsion,double dt,int use_carry) {
 __shared__ int active[256],stuck[256];int t=threadIdx.x;
 size_t index=(size_t)blockIdx.x*blockDim.x+t,plane=(size_t)n*n,size=plane*n;
 int a=0,b=0;
 if(index<size*cells){
  int cell=index/size;size_t v=index%size;int i=v/plane,j=(v/n)%n,k=v%n;
  double flux=0,dx2=dx*dx,invdx2=1./dx2;
  if(i<n-1)flux+=.5*(gamma[index]+gamma[index+plane])*double(phi[index+plane]-phi[index])*invdx2;
  if(i>0)flux-=.5*(gamma[index-plane]+gamma[index])*double(phi[index]-phi[index-plane])*invdx2;
  if(j<n-1)flux+=.5*(gamma[index]+gamma[index+n])*double(phi[index+n]-phi[index])*invdx2;
  if(j>0)flux-=.5*(gamma[index-n]+gamma[index])*double(phi[index]-phi[index-n])*invdx2;
  if(k<n-1)flux+=.5*(gamma[index]+gamma[index+1])*double(phi[index+1]-phi[index])*invdx2;
  if(k>0)flux-=.5*(gamma[index-1]+gamma[index])*double(phi[index]-phi[index-1])*invdx2;
  float value=phi[index],one_minus=1.f-value;
  float derivative=((2.f*value)*one_minus)*(1.f-2.f*value);
  double force=width*width*flux-gamma[index]*double(derivative);
  force+=((vf[cell]*6.)*double(value))*double(one_minus);
  float repel=(float(repulsion)*value)*excluded[index];force-=double(repel);
  force+=double(derivative)*attract[index];double increment=dt*force;
  float original=float(double(value)+increment);
  a=(increment!=0.);b=(a&&original==value);
  if(use_carry){
   double corrected=double(value)+(carry[index]+increment);float rounded=float(corrected);
   carry[index]=(rounded<0.f||rounded>1.f)?0.:corrected-double(rounded);
   out[index]=rounded;
  }else{out[index]=original;carry[index]=0.;}
 }
 active[t]=a;stuck[t]=b;__syncthreads();
 for(int s=128;s;s>>=1){if(t<s){active[t]+=active[t+s];stuck[t]+=stuck[t+s];}__syncthreads();}
 if(!t){atomicAdd(rounding,active[0]);atomicAdd(rounding+1,stuck[0]);}
}


extern "C" int fast_geometry(const float* p,const float* h,const float* shell,const float* occupied,
 double* part,double* geom,int cells,int n,double dx,double extent,void* stream,int device){
 try{check(cudaSetDevice(device));int chunks=(n*n*n+255)/256;auto s=(cudaStream_t)stream;
 partial_geometry_fast<<<dim3(chunks,cells),256,0,s>>>(p,h,shell,occupied,part,n,chunks,dx,extent);
 finish_geometry<<<cells,256,0,s>>>(part,geom,chunks,dx);check(cudaGetLastError());return 0;
 }catch(const std::exception& e){error_text=e.what();return 1;}
}
extern "C" int fast_force(const float* p,const float* ex,const double* att,
 const double* centers,const double* polarity,const double* tensions,const double* vf,
 double* gamma,float* out,int* quality,double* carry,int* rounding,
 int cells,int n,int use_carry,double dx,double extent,double width,
 double contrast,double repulsion,double dt,void* stream,int device){
 try{check(cudaSetDevice(device));int count=cells*n*n*n,blocks=(count+255)/256;auto s=(cudaStream_t)stream;
 check(cudaMemsetAsync(quality,0,2*sizeof(int),s));check(cudaMemsetAsync(rounding,0,2*sizeof(int),s));
 gamma_fast<double><<<blocks,256,0,s>>>(gamma,centers,polarity,tensions,cells,n,dx,extent,width,contrast);
 precision_force_fast<<<blocks,256,0,s>>>(p,ex,att,gamma,vf,out,carry,rounding,cells,n,dx,width,repulsion,dt,use_carry);
 clip_quality<<<blocks,256,0,s>>>(out,quality,count);check(cudaGetLastError());return 0;
 }catch(const std::exception& e){error_text=e.what();return 1;}
}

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
