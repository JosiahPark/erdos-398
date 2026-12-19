#include <cstdio>
#include <cstdint>
#include <cassert>
#include <dispatch/dispatch.h>
using U=uint64_t;
constexpr unsigned N=1000000000, W=8, S=N/W;
static unsigned char rejected[N/8]={};
static U remaining=N;
template<U p> static inline U powmod(U v){
 U r=1;
 #pragma clang loop unroll(full)
 for(unsigned bit=0;bit<30;bit++){
   if(((p-1)/2)>>bit&1) r=r*v%p;
   v=v*v%p;
 }
 return r;
}
template<U p> void run(unsigned j) {
 // Compute the product of each block, then prefix products give the starting factorials.
 U block[W]={}, count[W]={};
 auto b=block;auto c=count;
 dispatch_apply(W,dispatch_get_global_queue(QOS_CLASS_UTILITY,0),^(size_t k){
   U a=1,d=1,e=1,f=1;
   for(U n=S*k+1;n<=S*(k+1);n+=4) {
     a=a*n%p;d=d*(n+1)%p;e=e*(n+2)%p;f=f*(n+3)%p;
   }
   b[k]=(a*d%p)*(e*f%p)%p;
 });
 U pref[W+1]={1};
 for(unsigned k=0;k<W;k++) pref[k+1]=pref[k]*block[k]%p;
 auto q=pref;
 dispatch_apply(W,dispatch_get_global_queue(QOS_CLASS_UTILITY,0),^(size_t k){
   U fact=q[k], eliminated=0;
   for(U n=k*S+1;n<=(k+1)*S;n++){
     fact=fact*n%p;
     U index=(n-1)>>3;unsigned mask=1u<<((n-1)&7);
     if(rejected[index]&mask)continue;
     U v=powmod<p>(fact+1);
     if(v==p-1) {rejected[index]|=mask;eliminated++;}
     else assert(v==0||v==1);
   }
   assert(fact==q[k+1]);
   c[k]=eliminated;
 });
 U sum=0; for(auto x:count)sum+=x;
 remaining-=sum;
 printf("%u %llu %llu %llu\n",j,p,sum,remaining); fflush(stdout);
}
int main(){
 static_assert(S%8==0&&W*S==N);
#include "primes.inc"
 for(U n=1;n<=N;n++) if(!(rejected[(n-1)>>3]&(1u<<((n-1)&7))))printf("survivor %llu\n",n);
 assert(remaining==3);
}
