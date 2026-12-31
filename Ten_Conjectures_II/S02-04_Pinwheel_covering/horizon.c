/* Pinwheel covering: exact lifetimes by the rest-vector graph.
   A state is the rest vector r = (r_1,...,r_k), 0 <= r_i < a_i; the agent i may work iff r_i = 0;
   after it works, r_i = a_i - 1 and every other positive entry drops by one.
   The lifetime is the length of a longest walk from the zero vector, or infinite (-1) if a
   directed cycle is reachable.
   Usage:  horizon cert a_1 ... a_k        certificate table (reachable states with values)
           horizon scan k lo hi dmin       all nondecreasing k-tuples in [lo,hi] of density >= dmin */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXK 6
static int K, A[MAXK]; static long R[MAXK], NS;
static unsigned char *col; static int *val; static long *stk; static int *nxt; static double *cnt;
static long enc(int *r){long s=0;for(int i=0;i<K;i++)s+=r[i]*R[i];return s;}
static void dec(long s,int *r){for(int i=0;i<K;i++)r[i]=s/R[i]%A[i];}
static long step(long s,int i){int r[MAXK];dec(s,r);for(int j=0;j<K;j++){if(j==i)r[j]=A[j]-1;else if(r[j]>0)r[j]--;}return enc(r);}
static long lifetime(void){
  NS=1;for(int i=0;i<K;i++){R[i]=NS;NS*=A[i];}
  col=calloc(NS,1);val=calloc(NS,sizeof(int));cnt=calloc(NS,sizeof(double));
  stk=malloc(sizeof(long)*(NS+1));nxt=malloc(sizeof(int)*(NS+1));
  long sp=0;stk[0]=0;nxt[0]=0;col[0]=1;int inf=0;
  while(sp>=0){long s=stk[sp];int r[MAXK];dec(s,r);int i=nxt[sp];while(i<K&&r[i]!=0)i++;
    if(i<K){nxt[sp]=i+1;long t=step(s,i);if(col[t]==1){inf=1;break;}
      if(col[t]==0){sp++;stk[sp]=t;nxt[sp]=0;col[t]=1;continue;}
      if(val[t]+1>val[s])val[s]=val[t]+1;continue;}
    col[s]=2;
    /* number of longest walks from s */
    {int q[MAXK];dec(s,q);double c=0;int any=0;for(int j=0;j<K;j++)if(q[j]==0){any=1;long t=step(s,j);if(val[t]==val[s]-1)c+=cnt[t];}
     cnt[s]=any?c:1; if(val[s]==0)cnt[s]=1;}
    if(sp>0){long p=stk[sp-1];if(val[s]+1>val[p])val[p]=val[s]+1;}sp--;}
  return inf?-1:val[0];}
static void release(void){free(col);free(val);free(cnt);free(stk);free(nxt);}
int main(int argc,char**argv){
  if(argc>2&&!strcmp(argv[1],"cert")){
    K=argc-2;for(int i=0;i<K;i++)A[i]=atoi(argv[i+2]);
    long L=lifetime(); long reach=0; for(long s=0;s<NS;s++)if(col[s]==2)reach++;
    printf("instance"); for(int i=0;i<K;i++)printf(" %d",A[i]);
    printf("\nlifetime %ld, reachable states %ld, longest covers %.0f\n",L,reach,L>=0?cnt[0]:0.0);
    if(L<0){release();return 0;}
    /* check the certificate: every allowed move from a reachable state lowers the value by >= 1 */
    long bad=0; for(long s=0;s<NS;s++)if(col[s]==2){int r[MAXK];dec(s,r);for(int j=0;j<K;j++)if(r[j]==0){long t=step(s,j);if(col[t]!=2||val[t]>val[s]-1)bad++;}}
    printf("certificate check: %ld violations\n",bad);
    for(int v=L;v>=0;v--)for(long s=0;s<NS;s++)if(col[s]==2&&val[s]==v){int r[MAXK];dec(s,r);
      printf("%d ",v);for(int i=0;i<K;i++)printf("%d",r[i]);printf("\n");}
    release();return 0;}
  K=atoi(argv[2]);int lo=atoi(argv[3]),hi=atoi(argv[4]);double dmin=atof(argv[5]);
  int a[MAXK];for(int i=0;i<K;i++)a[i]=lo;long n=0,uns=0,best=-1,nbest=0;char arg[4096]="";
  while(1){double d=0;for(int i=0;i<K;i++)d+=1.0/a[i];
    if(d>=dmin-1e-12){memcpy(A,a,sizeof(int)*K);long L=lifetime();release();n++;
      if(L>=0){uns++;if(L>best){best=L;arg[0]=0;nbest=0;}
        if(L==best&&++nbest<=5){char b[64];strcat(arg," (");for(int i=0;i<K;i++){sprintf(b,i?",%d":"%d",a[i]);strcat(arg,b);}strcat(arg,")");}}}
    int j=K-1;while(j>=0&&a[j]==hi)j--;if(j<0)break;a[j]++;for(int t=j+1;t<K;t++)a[t]=a[j];}
  printf("k=%d periods %d..%d density>=%g: instances %ld, unschedulable %ld, max finite lifetime %ld, attained by %ld instance(s):%s\n",K,lo,hi,dmin,n,uns,best,nbest,arg);
  return 0;}
