// critical cells of D_k(G) for all k by element matching. usage: dk type n m [perm...]; type C(clique cycle) G(C_n x P_m) R(P_n x P_m)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned u;
int main(int c,char**v){char T=v[1][0];int n=atoi(v[2]),m=atoi(v[3]),N=n*m;u adj[32]={0};
#define ID(i,a) (remap[(i)*m+(a)])
 int remap[32];for(int i=0;i<N;i++)remap[i]=i;
 int trials=getenv("TR")?atoi(getenv("TR")):1;
 u S=1u<<N;unsigned char*al=malloc(S),*w=malloc(S);
 int best[40][40];int have[40]={0};long bt[40];
 for(int tr=0;tr<trials;tr++){
  if(tr){srand(tr);for(int i=N-1;i>0;i--){int j=rand()%(i+1),t=remap[i];remap[i]=remap[j];remap[j]=t;}}
  memset(adj,0,sizeof adj);
  #define E(x,y) {int X=x,Y=y;adj[X]|=1u<<Y;adj[Y]|=1u<<X;}
  for(int i=0;i<n;i++)for(int a=0;a<m;a++){
   if(T=='C'){for(int b=a+1;b<m;b++)E(ID(i,a),ID(i,b));}else if(a+1<m)E(ID(i,a),ID(i,a+1));
   if(i+1<n)E(ID(i,a),ID(i+1,a)) else if(T!='R'){int p=c>4?atoi(v[4+a]):a;E(ID(n-1,p),ID(0,a));}}
  al[0]=0;for(u s=1;s<S;s++){int b=31-__builtin_clz(s);u r=s&~(1u<<b);int x=al[r],y=1+al[r&~adj[b]];al[s]=x>y?x:y;}
  int A=al[S-1];
  for(int k=1;k<=A;k++){for(u s=0;s<S;s++)w[s]=al[s]<k;
   for(int b=0;b<N;b++){u B=1u<<b;for(u h=0;h<S;h+=2*B)for(u s=h;s<h+B;s++){unsigned char z=w[s]&w[s+B];w[s]^=z;w[s+B]^=z;}}
   int cnt[40]={0};long tot=0;for(u s=0;s<S;s++)if(w[s]){cnt[__builtin_popcount(s)]++;tot++;}
   if(!have[k]||tot<bt[k]){have[k]=1;bt[k]=tot;memcpy(best[k],cnt,sizeof cnt);}}
 }
 printf("%s",v[1]);for(int i=2;i<c;i++)printf(" %s",v[i]);printf(":");
 for(int k=1;k<40;k++)if(have[k]){printf("  k%d{",k);for(int d=0;d<40;d++)if(best[k][d])printf("%d:%d ",d-1,best[k][d]);printf("}");}
 puts("");}
