// gap for S={0,a,b,d} (or general S via argv list) ; brute force with level DP
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int gcd(int x,int y){while(y){int t=x%y;x=y;y=t;}return x;}
// compute level array lam[u] for u<=N : min number of nonzero gens summing to u (gens include d), INF if not
#define INF 1000000
int *lamS,*lamT; char *sig,*th;
int ns; long NMUL=0; int S[64],T[64];
void levels(int *gens,int ng,int N,int *lam,char *mem){
  lam[0]=0; mem[0]=1;
  for(int u=1;u<=N;u++){int best=INF; for(int j=0;j<ng;j++){int g=gens[j]; if(g>0&&g<=u&&lam[u-g]+1<best)best=lam[u-g]+1;} lam[u]=best; mem[u]=(best<INF);}
}
int analyze(int d,int *Sv,int n0,int verbose,int *out){
  int g=0; for(int i=0;i<n0;i++) g=gcd(g,Sv[i]); if(g!=1) return -1;
  for(int i=0;i<n0;i++){S[i]=Sv[i];T[i]=d-Sv[i];}
  long N=NMUL>0? (long)NMUL*d : (long)d*d*2+4*d; // frobenius <= ...
  lamS=realloc(lamS,(N+1)*sizeof(int)); lamT=realloc(lamT,(N+1)*sizeof(int));
  sig=realloc(sig,N+1); th=realloc(th,N+1);
  levels(S,n0,N,lamS,sig); levels(T,n0,N,lamT,th);
  int pS=-1,pT=-1; for(long u=N;u>=0;u--){ if(!sig[u]){pS=u;break;} } for(long u=N;u>=0;u--){ if(!th[u]){pT=u;break;} }
  if(pS>N-2*d||pT>N-2*d){fprintf(stderr,"N small\n");exit(1);}
  // rJ: min n s.t. every u with lamS[u]==n+1 has lamS[u-d]<=n (u>=d)
  int maxbad=0; // largest level m such that exists u with lamS[u]==m and not(u>=d && lamS[u-d]<=m-1)
  long top=(long)pS+ (long)d*4; if(top>N) top=N;
  // levels of elements beyond pS+d: all u>pS+d have u-d in Sigma; but level condition still needs checking; restrict u<= (some bound)
  // we iterate u up to N
  for(long u=1;u<=N;u++){ int m=lamS[u]; if(m>=INF) continue; int ok = (u>=d && lamS[u-d]<=m-1); if(!ok && m>maxbad) maxbad=m; }
  int rJ = maxbad;
  // regF = min n>=rJ with nS==D_n: D_n={u in [0,nd]: sig[u] && th[nd-u]}, nS={u<=nd: lamS[u]<=n}
  int regF=-1;
  for(int n=(rJ<1?1:rJ);;n++){ long nd=(long)n*d; if(nd>N){fprintf(stderr,"N small2\n");exit(1);} int eq=1; for(long u=0;u<=nd;u++){ int inD = sig[u]&&th[nd-u]; int inN = lamS[u]<=n; if(inD!=inN){eq=0;break;} } if(eq){regF=n;break;} }
  if(rJ==0 && regF==1){ /* check n=0 trivially */ }
  // M
  int M=0; int nmax=(pS+pT+1)/d;
  for(int n=nmax;n>=1;n--){ long nd=(long)n*d; int prev=-1; int found=0;
    for(long u=0;u<=nd;u++){ int A=sig[u], B=th[nd-u]; if(A||B){ int t = (A&&B)?0:(A?1:2); if(prev>0 && t>0 && prev!=t){found=1;break;} prev=t; } }
    if(found){M=n;break;} }
  int regR = regF> M+1? regF : M+1;
  out[0]=pS;out[1]=pT;out[2]=rJ;out[3]=regF;out[4]=M;out[5]=regR-regF;
  return regR-regF;
}
int main(int argc,char**argv){
  if(argc>=3 && strcmp(argv[1],"one")==0){ if(getenv("NMUL")) NMUL=atol(getenv("NMUL")); int d=atoi(argv[2]); int Sv[64]; int n0=0; for(int i=3;i<argc;i++) Sv[n0++]=atoi(argv[i]); int o[6]; int r=analyze(d,Sv,n0,1,o); printf("d=%d gap=%d pS=%d pT=%d rJ=%d regF=%d M=%d\n",d,r,o[0],o[1],o[2],o[3],o[4]); return 0; }
  int lo=atoi(argv[1]),hi=atoi(argv[2]);
  for(int d=lo;d<=hi;d++){ int best=0; for(int a=2;a<d-1;a++) for(int b=a+1;b<d-1;b++){ int Sv[4]={0,a,b,d}; int o[6]; int r=analyze(d,Sv,4,0,o); if(r>best)best=r; if(r>=1) printf("d=%d a=%d b=%d gap=%d pS=%d pT=%d rJ=%d regF=%d M=%d\n",d,a,b,r,o[0],o[1],o[2],o[3],o[4]); } printf("d %d maxgap %d\n",d,best); fflush(stdout);} }
