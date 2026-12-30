#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n; int cols[5000][8],nc[5000],P=0,cur[8];
void gen(int i,int k){ if(i==n){memcpy(cols[P],cur,sizeof cur);nc[P++]=k;return;}
  for(int c=0;c<=k+1;c++){ if(c>k+1)break; cur[i]=c; gen(i+1,c==k+1?k+1:k);} }
int psi(int *adj){int best=0; for(int p=0;p<P;p++){ if(nc[p]<=best)continue; int *c=cols[p],ok=1;
  for(int v=0;v<n&&ok;v++) if(c[v]){int a=0,b=0; for(int u=0;u<n;u++) if(c[u]&&(adj[v]>>u&1)){ if(c[u]==c[v])a++; else b++; } if(b>a+1)ok=0;}
  if(ok)best=nc[p];} return best;}
int main(int ac,char**av){ n=atoi(av[1]); long samp=ac>2?atol(av[2]):0; gen(0,0);
 int E=n*(n-1)/2; long tot=1L<<E; int mx=0; long cnt=0,N=samp?samp:tot;
 for(long g0=0;g0<N;g0++){ long g=samp?(((long)rand()<<16)^rand())&(tot-1):g0; int A[8]={0},B[8]={0},e=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,e++){ if(g>>e&1){A[i]|=1<<j;A[j]|=1<<i;} else {B[i]|=1<<j;B[j]|=1<<i;} }
  int s=psi(A)+psi(B); if(s>mx)mx=s; if(s==n+2)cnt++; if(s>n+2){printf("VIOL\n");return 1;} }
 printf("n=%d colorings=%d max=%d (n+2=%d) attained %ld\n",n,P,mx,n+2,cnt);}
