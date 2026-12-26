// Reads lines "n m u1 v1 ... um vm"; prints the sizes of all independent minimal ve-dominating sets and WVC/no.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
int n,m; u64 adj[64], cl[64]; int eu[600],ev[600];
u64 ecov[600]; int elist[64][600], ecnt[64];
long long sizes[65]; long long limit; long long found;
static int popc(u64 x){return __builtin_popcountll(x);}
int rec(int v, u64 S, u64 forb){
  if(v>0){ int w=v-1; for(int i=0;i<ecnt[w];i++) if(!(ecov[elist[w][i]]&S)) return 0; }
  if(v==n){
    u64 T=S;
    while(T){int s=__builtin_ctzll(T);T&=T-1; int ok=0;
      for(int e=0;e<m;e++){ if((ecov[e]&S)==(1ULL<<s)){ok=1;break;} }
      if(!ok) return 0;}
    sizes[popc(S)]++; found++; return 0;
  }
  rec(v+1,S,forb);
  if(!((forb>>v)&1)) rec(v+1,S|(1ULL<<v),forb|adj[v]);
  return 0;
}
int main(int argc,char**argv){
  char line[100000];
  while(fgets(line,sizeof line,stdin)){
    char*p=line; int k; if(sscanf(p,"%d %d%n",&n,&m,&k)<2) continue; p+=k;
    memset(adj,0,sizeof adj);
    for(int e=0;e<m;e++){sscanf(p,"%d %d%n",&eu[e],&ev[e],&k);p+=k; adj[eu[e]]|=1ULL<<ev[e]; adj[ev[e]]|=1ULL<<eu[e];}
    for(int i=0;i<n;i++) cl[i]=adj[i]|(1ULL<<i);
    memset(ecnt,0,sizeof ecnt);
    for(int e=0;e<m;e++){ecov[e]=cl[eu[e]]|cl[ev[e]]; int mx=63-__builtin_clzll(ecov[e]); elist[mx][ecnt[mx]++]=e;}
    memset(sizes,0,sizeof sizes); found=0; rec(0,0,0);
    int cnt=0; char out[2000]; int o=0;
    for(int i=0;i<=n;i++) if(sizes[i]){o+=sprintf(out+o,"%d:%lld ",i,sizes[i]);cnt++;}
    printf("%s| %s | %s",out, cnt==1?"WVC":"no", line); fflush(stdout);
  }
}
