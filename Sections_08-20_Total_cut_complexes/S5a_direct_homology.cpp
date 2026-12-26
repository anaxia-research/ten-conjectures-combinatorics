// as top.cpp but over F_p (argument 1)
#include <bits/stdc++.h>
using namespace std; typedef long long ll; ll P;
ll pw_(ll a,ll e){ll r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
int main(int c,char**v){P=atoi(v[1]);int n=atoi(v[2]),m=atoi(v[3]);vector<int>pi(m);for(int i=0;i<m;i++)pi[i]=c>4?atoi(v[4+i]):i;
 int q=(1<<m)-1;ll T=1;for(int i=0;i<n;i++)T*=q;vector<ll>pw(n+1,1);for(int i=0;i<n;i++)pw[i+1]=pw[i]*q;
 vector<int>pos(T,-1),w(n);vector<vector<int>>by(n*m+2);
 for(ll x=0;x<T;x++){ll y=x;int sz=0;for(int i=0;i<n;i++){w[i]=y%q+1;y/=q;sz+=__builtin_popcount(w[i]);}bool ok=false;
  for(int a=0;a<m&&!ok;a++)if(w[0]>>a&1){int S=1<<a;for(int i=1;i<n;i++){int R=0;for(int b=0;b<m;b++)if(w[i]>>b&1&&(S&~(1<<b)))R|=1<<b;S=R;}if(S&~(1<<pi[a]))ok=true;}
  if(ok){pos[x]=by[sz].size();by[sz].push_back(x);}}
 vector<ll>rk(n*m+2);vector<char>cl;
 for(int s=n*m;s>=n;s--){vector<char>nx(by[s-1].size(),0);typedef vector<pair<int,int>>V;vector<V>pv(by[s-1].size());ll r=0;
  for(size_t j=0;j<by[s].size();j++){if(!cl.empty()&&cl[j])continue;ll x=by[s][j],y=x;V col;int sg=1;
   for(int i=0;i<n;i++){int d=y%q+1;y/=q;for(int b=0;b<m;b++)if(d>>b&1){if(d&(d-1)){ll z=x-(ll)(1<<b)*pw[i];if(pos[z]>=0)col.push_back({pos[z],sg>0?1:(int)(P-1)});}sg=-sg;}}
   sort(col.begin(),col.end());
   while(!col.empty()&&!pv[col.back().first].empty()){V&b=pv[col.back().first],t;ll k=col.back().second;size_t i=0,h=0;while(i<col.size()||h<b.size()){if(h==b.size()||(i<col.size()&&col[i].first<b[h].first))t.push_back(col[i++]);else{ll z=(P-k*b[h].second%P)%P;if(i<col.size()&&col[i].first==b[h].first)z=(z+col[i++].second)%P;if(z)t.push_back({b[h].first,(int)z});h++;}}col.swap(t);}
   if(!col.empty()){ll i=pw_(col.back().second,P-2);for(auto&e:col)e.second=e.second*i%P;int l=col.back().first;pv[l]=col;nx[l]=1;r++;}}
  rk[s]=r;cl=nx;}
 printf("F_%lld n=%d m=%d pi=",P,n,m);for(int a:pi)printf("%d",a);printf(":");for(int s=n;s<=n*m;s++){ll b=(ll)by[s].size()-rk[s]-(s<n*m?rk[s+1]:0);if(b)printf(" H_%d=%lld",s-2,b);}puts("");fflush(stdout);}
