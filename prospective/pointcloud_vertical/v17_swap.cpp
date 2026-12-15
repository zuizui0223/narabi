#include <algorithm>
#include <random>
#include <cmath>
extern "C" void run_swaps(int n,int reps,int sweeps,unsigned seed,const int* order,
 const int* left,const int* right,const double* lo,const double* hi,double* P,double* Y){
 std::mt19937 gen(seed);
 std::uniform_int_distribution<int> pick(0,n-1);
 for(int r=0;r<reps;r++){
  double* p=P+r*n; double* y=Y+r*n;
  for(int t=0;t<n*sweeps;t++){
   int a=pick(gen);
   if(right[a]-left[a]<2)continue;
   int b=std::uniform_int_distribution<int>(left[a],right[a]-2)(gen);
   if(b>=a)++b;
   int i=order[a],j=order[b];
   if(i>j)std::swap(i,j);
   double f=y[j]-y[i];
   bool ok=true;
   for(int k=i;k<j;k++){
    if(p[k]+f<lo[k]||p[k]+f>hi[k]){ok=false;break;}
   }
   if(!ok)continue;
   for(int k=i;k<j;k++)p[k]+=f;
   std::swap(y[i],y[j]);
  }
 }
}
