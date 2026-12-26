// Reads graph6 lines; keeps graphs of girth >= G0 (argv[1]); enumerates all independent minimal ve-dominating sets; prints the well-ve-covered ones.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
int n,m; u64 adj[64], cl[64]; int eu[600],ev[600];
u64 ecov[600]; int elist[64][600], ecnt[64];
long long sizes[65];
static int popc(u64 x){return __builtin_popcountll(x);}
int nsizes; int firstsize;
void rec(int v, u64 S, u64 forb){
  if(nsizes>1) return;
  if(v>0){ int w=v-1; for(int i=0;i<ecnt[w];i++) if(!(ecov[elist[w][i]]&S)) return; }
  if(v==n){
    u64 T=S;
    while(T){int s=__builtin_ctzll(T);T&=T-1; int ok=0;
      for(int e=0;e<m;e++){ if((ecov[e]&S)==(1ULL<<s)){ok=1;break;} }
      if(!ok) return;}
    int sz=popc(S); if(!sizes[sz]){sizes[sz]=1; nsizes++;} return;
  }
  rec(v+1,S,forb);
  if(!((forb>>v)&1)) rec(v+1,S|(1ULL<<v),forb|adj[v]);
}
int girth(){ int g=99; int d[64],par[64],q[64];
  for(int s=0;s<n;s++){ for(int i=0;i<n;i++) d[i]=-1; d[s]=0; par[s]=-1; int h=0,t=0; q[t++]=s;
    while(h<t){int x=q[h++]; u64 A=adj[x]; while(A){int y=__builtin_ctzll(A);A&=A-1;
      if(d[y]<0){d[y]=d[x]+1;par[y]=x;q[t++]=y;} else if(par[x]!=y){int L=d[x]+d[y]+1; if(L<g)g=L;}}}}
  return g;}
int main(int argc,char**argv){
  int G0=atoi(argv[1]); char line[1000]; long long tot=0,pass=0,wv=0;
  while(fgets(line,sizeof line,stdin)){
    int len=strlen(line); while(len&&(line[len-1]=='\n'||line[len-1]=='\r')) line[--len]=0;
    char*p=line; n=p[0]-63; p++;
    memset(adj,0,sizeof adj); int k=0; m=0;
    for(int j=1;j<n;j++) for(int i=0;i<j;i++){ int byte=k/6, bit=5-(k%6); if(((p[byte]-63)>>bit)&1){adj[i]|=1ULL<<j;adj[j]|=1ULL<<i; eu[m]=i;ev[m]=j;m++;} k++; }
    tot++;
    int g=girth(); if(g<G0) continue; pass++;
    for(int i=0;i<n;i++) cl[i]=adj[i]|(1ULL<<i);
    memset(ecnt,0,sizeof ecnt);
    for(int e=0;e<m;e++){ecov[e]=cl[eu[e]]|cl[ev[e]]; int mx=63-__builtin_clzll(ecov[e]); elist[mx][ecnt[mx]++]=e;}
    memset(sizes,0,sizeof sizes); nsizes=0; rec(0,0,0);
    if(nsizes==1){wv++; printf("WVC n=%d m=%d girth=%d %s\n",n,m,g,line);}
  }
  fprintf(stderr,"read %lld, girth>=%d: %lld, wvc: %lld\n",tot,G0,pass,wv);
}
