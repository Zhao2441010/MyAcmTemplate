#注意点
```
解释:
系数表示->FFT->点值表示->逆FFT->系数表示
点值表示下 加减相乘数乘除法 都表示多项式的对应操作


多项式需要考虑n和m,在处理时需要特判n<m的情况

快速傅里叶变换fft,有精度问题,要求系数小

快速数论变换ntt,需要模数是fft模数 p=c*2^k+1 k>=log2(N)+2 以3为原根

998244353/469762049/1004535809  (crt适用于1e9*1e9*1e6  (用128_t))
3489660929/3865470569/2281701377 (crt 1e12*1e12*1e7) 

MTT 系数<=1e14且模数1e9级别  常数较大

```

#FFT多项式乘法
```
//使用时注意ina,inb和对a,b的最高次幂的amx的初始化
//注意N的值要是2^(log2(amx+bmx)+1)+9
const double Pi=acos(-1.0);

struct comple{
    double x,y;
    comple (double xx=0,double yy=0){x=xx,y=yy;}
}a[N],b[N],c[N];
comple operator + (comple a,comple b){ return comple(a.x+b.x , a.y+b.y);}
comple operator - (comple a,comple b){ return comple(a.x-b.x , a.y-b.y);}
comple operator * (comple a,comple b){ return comple(a.x*b.x-a.y*b.y , a.x*b.y+a.y*b.x);}//不懂的看复数的运算那部分

int amx=0,bmx=0;
//从0到amx共amx+1项
int l=0,r[N];
int limit=1;
int ans[N];

void ina(){
    // cin>>amx;
    for(int i=0;i<=amx;i++){
        cin>>a[i].x;
    }
}
void inb(){
    // cin>>bmx;
    for(int i=0;i<=bmx;i++){
        cin>>b[i].x;
    }
}

void fft(comple*a,int type){
    //type  1 是fft
    //type -1 是逆fft

    for(int i=0;i<limit;i++){
        if(i<r[i])swap(a[i],a[r[i]]);
    }

    for(int mid=1;mid<limit;mid<<=1){
        comple wn(cos(Pi/mid),type*sin(Pi/mid));
        //单位根
        for(int ds=mid<<1,j=0;j<limit;j+=ds){
            comple w(1,0);
            for(int k=0;k<mid;k++,w=w*wn){
                //枚举左半边
                comple x=a[j+k],y=w*a[j+mid+k];
                //蝴蝶效应
                a[j+k]=x+y;
                a[j+mid+k]=x-y;
            }
        }
    }

}

void work(){
    while(limit<=amx+bmx){
        //多项式结果应该有0~amx+bmx共amx+bmx+1项
        limit<<=1;
        l++;
    }

    for(int i=0;i<limit;i++){
        r[i]=(r[i/2]/2|(i&1)<<(l-1));   
    }
    
    fft(a,1);
    fft(b,1);

    for(int i=0;i<=limit;i++){
        c[i]=a[i]*b[i];
    }

    fft(c,-1);

    //多项式最终的系数就是c[i].x/limit+0.5
    for(int i=0;i<=amx+bmx;i++){
        ans[i]=(int)(c[i].x/limit+0.5);
    }

}

void solve(){
//注意对ab的最高次amx初始化,数组a,b的初始化
//[0]存的是最高项的次数
//N必须是满足N是2^k并且N>=amx+bmx
//比如amx+bmx<=2e6,那么应该开2^21=2097152
    
    needcode

    limit=1;
    l=0;
    work();
    //最后答案在ans数组中
}
```

#指定模数NTT
```
NTT模数
998244353/469762049/1004535809  (crt适用于1e9*1e9*1e6  (用128_t))
3489660929/3865470569/2281701377 (crt 1e12*1e12*1e7) 
```

```
const int mod=998244353;
int G = 3, Gi = 332748118;
//G是原根   Gi是原根的逆元
//如果换模数,也要对应改变

int a[N],b[N],c[N];
int amx=0,bmx=0;
//从0到amx共amx+1项
int l=0,r[N];
int limit=1;
int ans[N];

int qp(int a,int b){
    int ans=1;
    while(b>0){
        if(b&1)ans=ans*a%mod;
        a=a*a%mod;
        b>>=1;
    }
    return ans;
}


void ntt(int*a,int type){
    //type  1 是fft
    //type -1 是逆fft

    for(int i=0;i<limit;i++){
        if(i<r[i])swap(a[i],a[r[i]]);
    }

    for(int mid = 1; mid < limit; mid <<= 1) {	
		int Wn = qp( type == 1 ? G : Gi , (mod - 1) / (mid << 1));
		for(int j = 0; j < limit; j += (mid << 1)) {
			int w = 1;
			for(int k = 0; k < mid; k++, w = (w * Wn) % mod) {
				 int x = a[j + k], y = w * a[j + k + mid] % mod;
				 a[j + k] = (x + y) % mod,
				 a[j + k + mid] = (x - y + mod) % mod;
			}
		}
	}
    

}

void work(){

    for(int i=0;i<=amx;i++){
        a[i]=(a[i]+mod)%mod;
    }
    for(int i=0;i<=bmx;i++){
        b[i]=(b[i]+mod)%mod;
    }

    while(limit<=amx+bmx){
        //多项式结果应该有0~amx+bmx共amx+bmx+1项
        limit<<=1;
        l++;
    }

    for(int i=0;i<limit;i++){
        r[i]=(r[i/2]/2|(i&1)<<(l-1));   
    }
    
    ntt(a,1);
    ntt(b,1);

    for(int i=0;i<=limit;i++){
        c[i]=a[i]*b[i]%mod;
    }

    ntt(c,-1);

    //多项式最终的系数就是c[i]*inv(limit)

    int inv=qp(limit,mod-2);
    for(int i=0;i<=limit;i++){
        ans[i]=c[i]*inv%mod;
    }
    

}

void solve(){
//注意对ab的最高次amx初始化,数组a,b的初始化
//[0]是最高项系数
//x^2 + 2x +1
// 1   2   1
    
    needcode

    limit=1;
    l=0;
    work();
    //最后答案在ans数组中
}

```

#多模数CRT合并的MTT
```
三模数 1e5*1e9*1e9=1e23

#include <bits/stdc++.h>
//#include <bits/extc++.h>
#define N 800005 

using namespace std;

namespace FNTT
{
	const long long modA=998244353,modB=1004535809,modC=469762049,G=3,M=1ll*modA*modB;
	long long mod;
	int rev[N];
	long long quick_pow(long long a,long long b,const long long mod)
	{
		int ret=1;
		while(b)
		{
			if(b&1)
				ret=1ll*ret*a%mod;
			a=1ll*a*a%mod;
			b>>=1;
		}
		return ret;
	}
	const long long MA=quick_pow(modB%modA,modA-2,modA),MB=quick_pow(modA%modB,modB-2,modB),MC=quick_pow(M%modC,modC-2,modC);
	long long slow_mul(long long a,long long b,const long long mod)
	{
		long long ret=0;
		while(b)
		{
			if(b&1)
				ret=(ret+a)%mod;
			a=(a<<1)%mod;
			b>>=1;
		}
		return ret;
	}
	void NTTinit(int &lim,int n)
	{
		lim=1;
		int l=-1;
		while(lim<=(n<<1))
		{
			lim<<=1;
			l++;
		}
		for(int i=0;i<lim;i++)	
			rev[i]=(rev[i>>1]>>1)|((i&1)<<l);
	}
	void NTT(int f[],int type,int lim,int mod)
	{
		for(int i=0;i<lim;i++)
			if(i<rev[i])
				swap(f[i],f[rev[i]]);
		for(int k=1;k<lim;k<<=1)
			for(int i=0,w=quick_pow(G,(mod-1)/(k<<1),mod);i<lim;i+=(k<<1))
				for(int j=0,prodw=1;j<k;j++,prodw=1ll*prodw*w%mod)
				{
					int x=f[i|j],y=1ll*f[i|j|k]*prodw%mod;
					f[i|j]=(x+y)%mod;
					f[i|j|k]=(x-y+mod)%mod;
				}
		if(type==-1)
		{
			int tmpinv=quick_pow(lim,mod-2,mod);
			f[0]=1ll*f[0]*tmpinv%mod;
			for(int i=1;i<=(lim>>1);i++)
			{
				f[i]=1ll*f[i]*tmpinv%mod;
				if(i!=lim-i)
					f[lim-i]=1ll*f[lim-i]*tmpinv%mod;
				swap(f[i],f[lim-i]);
			}
		}
	}
	long long CRT(int a,int b,int c)
	{
		long long A=(slow_mul(1ll*modB*a%M,MA,M)+slow_mul(1ll*modA*b%M,MB,M))%M;
		long long k=(c-A%modC+modC)%modC*1ll*MC%modC;
		return (1ll*k%mod*1ll*(M%mod)%mod+A%mod)%mod;
	}
	void mulNTT(const int f[],const int g[],int h[],int mod,int n,int lim)
	{
		static int a[N],b[N];
		memcpy(a,f,sizeof(int)*n);
		memcpy(b,g,sizeof(int)*n);
		memset(a+n,0,sizeof(int)*(lim-n));
		memset(b+n,0,sizeof(int)*(lim-n));
		NTT(a,1,lim,mod);
		NTT(b,1,lim,mod);
		for(int i=0;i<lim;i++)
			h[i]=1ll*a[i]*b[i]%mod;
		NTT(h,-1,lim,mod);
		memset(h+n,0,sizeof(int)*(lim-n));
	}
	void MTT(int f[],int g[],int h[],int n,int m)
	{
		int lim;
		NTTinit(lim,n+m);
		static int tmpa[N],tmpb[N],tmpc[N];
		mulNTT(f,g,tmpa,modA,n+m+1,lim);
		mulNTT(f,g,tmpb,modB,n+m+1,lim);
		mulNTT(f,g,tmpc,modC,n+m+1,lim);
		for(int i=0;i<=n+m;i++)
			h[i]=(CRT(tmpa[i],tmpb[i],tmpc[i])%mod+mod)%mod;
	}
}


1e36(__int128_t范围的)



using namespace FNTT;
int n,m;
int f[N],g[N],h[N];
signed main()
{
	scanf("%d%d%lld",&n,&m,&mod);
	for(int i=0;i<=n;i++)
		scanf("%d",&f[i]);
	for(int i=0;i<=m;i++)
		scanf("%d",&g[i]);
	MTT(f,g,h,n,m);
	for(int i=0;i<=n+m;i++)
		printf("%d ",h[i]);
	printf("\n");
	return 0;
}
```

#多项式求逆 
```
P(x)*Q(x)%(x^n)=1;系数对mod取余

#include <bits/stdc++.h>
using namespace std;

#define int long long

#define FOR(i,a,b) for(int i=(a),i##i=(b);i<=i##i;i++)
#define ROF(i,a,b) for(int i=(a),i##i=(b);i>=i##i;i--)

#define gc (p1==p2&&(p2=(p1=buf)+fread(buf,1,100000,stdin),p1==p2)?EOF:*p1++)
char buf[100000], *p1(buf), *p2(buf);
#define rd read()
inline int read() {
    int x = 0, f = 1;
    char ch = gc;
    while(!isdigit(ch)) {
        if(ch == '-') f = 0;
        ch = gc;
    }
    while(isdigit(ch)) {
        x = (x << 1) + (x << 3) + (ch ^ 48);
        ch = gc;
    }
    return f ? x : -x;
}

const int N = 3e5 + 1;
const int mod = 998244353, g = 3;

inline int ksm(int x, int y) {
    int ret = 1;
    for(; y; y >>= 1, x = x * x % mod)
        if(y & 1) ret = ret * x % mod;
    return ret;
}

int rev[N];

inline void NTT(int *a, int n, int typ) {
    for(int i = 0; i < n; i++) if(i < rev[i]) swap(a[i], a[rev[i]]);
    for(int i = 1; i < n; i <<= 1) {
        int gn = ksm(g, (mod - 1) / (i << 1));
        for(int j = 0, g0 = 1, x, y; j < n; j += (i << 1), g0 = 1) 
        for(int k = 0; k < i; k++, g0 = gn * g0 % mod) {
            x = a[j + k], y = a[i + j + k] * g0 % mod;
            a[j + k] = (x + y) % mod;
            a[i + j + k] = (x - y + mod) % mod;
        }
    }
    if(typ == 1) return ;
    int inv = ksm(n, mod - 2); reverse(a + 1, a + n);
    for(int i = 0; i < n; i++) a[i] = a[i] * inv % mod;
    return ;
}

void INV(int *b, int *a, int n) {
    if(n == 1) return b[0] = ksm(a[0], mod - 2), void();
    INV(b, a, (n + 1) >> 1);
    static int c[N];
    int len = 1, p = -1; while(len < (n << 1)) len <<= 1, p++;
    FOR(i, 1, len - 1) rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << p);
    copy(a, a + n, c), fill(c + n, c + len, 0);
    NTT(c, len, 1), NTT(b, len ,1);
    FOR(i, 0, len - 1) b[i] = (2 - b[i] * c[i] % mod + mod) % mod * b[i] % mod;
    NTT(b, len, 0), fill(b + n, b + len, 0);
    return ;
}

int a[N], b[N], n;

#undef int

inline void work() {
    n = rd;
    FOR(i, 0, n - 1) a[i] = rd;
    INV(b, a, n);
    FOR(i, 0, n - 1) cout << b[i] << ' ';
    return ;
}

int main() {
    work();
    return 0;
} 
```

#多项式取余
```
F(x)=Q(x)∗G(x)+R(x)

#include<bits/stdc++.h>
using namespace std;

typedef long long ll;

const int N = 524288;
const int mod = 998244353;
const int G = 3;
const int iG = (mod + 1) / G;

int qpow(int x,int y=mod-2){
	int res=1;
	for(;y;x=(ll)x*x%mod,y>>=1)
		if(y&1) res=(ll)res*x%mod;
	return res;
}


int sava[N],savb[N],sav[N];
int lim,pp[N];

void revlim(){
	for(int i=0;i<lim;i++)
		pp[i]=(pp[i>>1]>>1)|((i&1)*(lim>>1));
}

void up(int x){
	lim=1;
	while(lim<=x) lim<<=1;
}

void cle(int *f){
	for(int i=0;i<lim;i++) f[i]=0;
}

void NTT(int *f,int flag){

	for(int i=0;i<lim;i++)
		if(pp[i]<i) swap(f[pp[i]],f[i]);

	for(int i=2;i<=lim;i<<=1){

		int l=i>>1;
		int ch=qpow(flag==1?G:iG,(mod-1)/i);

		for(int j=0;j<lim;j+=i){

			int now=1;

			for(int k=j;k<j+l;k++){

				int pa=f[k];
				int pb=(ll)f[k+l]*now%mod;

				f[k]=(pa+pb)%mod;
				f[k+l]=(pa+mod-pb)%mod;

				now=(ll)now*ch%mod;
			}
		}
	}

	if(flag==-1){
		int inv_lim=qpow(lim);
		for(int i=0;i<lim;i++)
			f[i]=(ll)f[i]*inv_lim%mod;
	}
}

void inv(int *f,int *g,int len){

	if(len==1){
		g[0]=qpow(f[0]);
		return;
	}

	inv(f,g,(len+1)>>1);

	up(len<<1);

	cle(sav);
	copy(f,f+len,sav);

	revlim();

	NTT(sav,1);
	NTT(g,1);

	for(int i=0;i<lim;i++)
		g[i]=(ll)g[i]*(2LL+mod-(ll)g[i]*sav[i]%mod)%mod;

	NTT(g,-1);

	fill(g+len,g+lim,0);
}



void div_poly(int *f,int *g,int *ansa,int *ansb,int n,int m){

	up(n<<1);

	cle(sava);
	cle(savb);

	copy(g,g+m,sava);
	reverse(sava,sava+m);

	inv(sava,savb,n);

	up(n<<1);
	revlim();

	copy(f,f+n,sava);
	reverse(sava,sava+n);

	NTT(sava,1);
	NTT(savb,1);

	for(int i=0;i<lim;i++)
		ansa[i]=(ll)sava[i]*savb[i]%mod;

	NTT(ansa,-1);

	fill(ansa+n-m+1,ansa+lim,0);
	reverse(ansa,ansa+n-m+1);

	cle(sav);
	cle(sava);

	copy(ansa,ansa+n-m+1,sav);
	copy(g,g+m,sava);

	NTT(sav,1);
	NTT(sava,1);

	for(int i=0;i<lim;i++)
		sav[i]=(ll)sav[i]*sava[i]%mod;

	NTT(sav,-1);

	for(int i=0;i<m-1;i++)
		ansb[i]=(f[i]+mod-sav[i])%mod;
}

int n,m;
int f[N],g[N],ansa[N],ansb[N];

int main(){

	ios::sync_with_stdio(false);
	cin.tie(0);

	cin>>n>>m;

	n++;
	m++;

	for(int i=0;i<n;i++) cin>>f[i];
	for(int i=0;i<m;i++) cin>>g[i];

	div_poly(f,g,ansa,ansb,n,m);

	// Q(x)
	for(int i=0;i<=n-m;i++)
		cout<<ansa[i]<<" ";
	cout<<"\n";

	// R(x)
	for(int i=0;i<m-1;i++)
		cout<<ansb[i]<<" ";
	cout<<"\n";

	return 0;
}
```

#多项式多点求值
```
#include<cstdio>
#include<algorithm>
typedef long long LL;
const int md=998244353,N=262145;
//Poly begin
int rev[N],lim,g[20][N],M,vv;
inline void upd(int&a){a+=a>>31&md;}
inline int pow(int a,int b){
    int ret=1;
    for(;b;b>>=1,a=(LL)a*a%md)if(b&1)ret=(LL)ret*a%md;return ret;
}
inline void init(int n){
    int l=-1;
    for(lim=1;lim<n;lim<<=1)++l;M=l+1;
    for(int i=1;i<lim;++i)rev[i]=(rev[i>>1]>>1)|((i&1)<<l);vv=pow(lim,md-2);
}
void NTT(int*a,int f){
    for(int i=1;i<lim;++i)if(i<rev[i])std::swap(a[i],a[rev[i]]);
    for(int i=0;i<M;++i){
        const int*G=g[i],c=1<<i;
        for(int j=0;j<lim;j+=c<<1)
        for(int k=0;k<c;++k){
            const int x=a[j+k],y=a[j+k+c]*(LL)G[k]%md;
            upd(a[j+k]+=y-md),upd(a[j+k+c]=x-y);
        }
    }
    if(!f){
        for(int i=0;i<lim;++i)a[i]=(LL)a[i]*vv%md;
        std::reverse(a+1,a+lim);
    }
}
void INV(const int*a,int*B,int n){
    if(n==1){
        *B=pow(*a,md-2);
        return;
    }
    INV(a,B,n+1>>1);
    init(n<<1);
    static int A[N];
    for(int i=0;i<n;++i)A[i]=a[i];
    for(int i=n;i<lim;++i)A[i]=0;
    NTT(A,1),NTT(B,1);
    for(int i=0;i<lim;++i)B[i]=B[i]*(2-(LL)A[i]*B[i]%md+md)%md;
    NTT(B,0);
    for(int i=n;i<lim;++i)B[i]=0;
}
void REV(int*A,int n){std::reverse(A,A+n+1);}
void MOD(const int*a,const int*b,int*R,int n,int m){
    static int A[N],B[N],D[N];
    for(int i=0;i<n<<1;++i)D[i]=0;
    for(int i=0;i<=m;++i)B[i]=b[i];
    REV(B,m);
    for(int i=n-m+1;i<n<<1;++i)B[i]=0;
    INV(B,D,n-m+1);
    init(n-m+1<<1);
    for(int i=0;i<=n-m+1;++i)A[i]=a[n-i];
    for(int i=n-m+2;i<lim;++i)A[i]=0;
    NTT(A,1),NTT(D,1);
    for(int i=0;i<lim;++i)D[i]=(LL)D[i]*A[i]%md;
    NTT(D,0);
    REV(D,n-m);
    init(n+1<<1);
    for(int i=n-m+1;i<lim;++i)D[i]=0;
    for(int i=0;i<lim;++i)A[i]=B[i]=0;
    for(int i=0;i<=m;++i)B[i]=b[i];
    for(int i=0;i<=n;++i)A[i]=a[i];
    NTT(B,1),NTT(D,1);
    for(int i=0;i<lim;++i)B[i]=(LL)B[i]*D[i]%md;
    NTT(B,0);
    for(int i=0;i<m;++i)upd(R[i]=A[i]-B[i]);
}
//Poly end
int n,m,A[N],a[N],*P[N],len[N];
void solve(int l,int r,int o){
    if(l==r){
        len[o]=1;
        P[o]=new int[2];
        upd(P[o][0]=-a[l]),P[o][1]=1;
        return;
    }
    const int mid=l+r>>1,L=o<<1,R=L|1;
    solve(l,mid,L),solve(mid+1,r,R);
    len[o]=len[L]+len[R];
    P[o]=new int[len[o]+1];
    init(len[o]+1<<1);
    static int A[N],B[N];
    for(int i=len[L];~i;--i)A[i]=P[L][i];
    for(int i=len[L]+1;i<lim;++i)A[i]=0;
    for(int i=len[R];~i;--i)B[i]=P[R][i];
    for(int i=len[R]+1;i<lim;++i)B[i]=0;
    NTT(A,1),NTT(B,1);
    for(int i=0;i<lim;++i)A[i]=(LL)A[i]*B[i]%md;
    NTT(A,0);
    for(int i=len[o];~i;--i)P[o][i]=A[i];
}
void solve(int l,int r,int o,const int*A){
    if(l==r){printf("%d\n",*A);return;}
    const int mid=l+r>>1,L=o<<1,R=L|1;
    int B[len[o]+2<<1];
    MOD(A,P[L],B,len[o]-1,len[L]);
    solve(l,mid,L,B);
    MOD(A,P[R],B,len[o]-1,len[R]);
    solve(mid+1,r,R,B);
}
int main(){
    for(int i=0;i<19;++i){
        int*G=g[i];
        G[0]=1;
        const int gi=G[1]=pow(3,(md-1)/(1<<i+1));
        for(int j=2;j<1<<i;++j)G[j]=(LL)G[j-1]*gi%md;
    }
    scanf("%d%d",&n,&m);if(!m)return 0;

    //n个系数,m个待求

    for(int i=0;i<=n;++i)scanf("%d",A+i);

    for(int i=1;i<=m;++i)scanf("%d",a+i);

    solve(1,m,1);
    if(n>=m)MOD(A,P[1],A,n,m);
    solve(1,m,1,A);
    return 0;
}
```

#多项式快速插值
```
给定n+1对(xi,yi)求多项式的系数表示

//minamoto
#include<bits/stdc++.h>
#define R register
#define fp(i,a,b) for(R int i=(a),I=(b)+1;i<I;++i)
#define fd(i,a,b) for(R int i=(a),I=(b)-1;i>I;--i)
#define go(u) for(int i=head[u],v=e[i].v;i;i=e[i].nx,v=e[i].v)
using namespace std;
char buf[1<<21],*p1=buf,*p2=buf;
inline char getc(){return p1==p2&&(p2=(p1=buf)+fread(buf,1,1<<21,stdin),p1==p2)?EOF:*p1++;}
int read(){
    R int res,f=1;R char ch;
    while((ch=getc())>'9'||ch<'0')(ch=='-')&&(f=-1);
    for(res=ch-'0';(ch=getc())>='0'&&ch<='9';res=res*10+ch-'0');
    return res*f;
}
char sr[1<<21],z[20];int C=-1,Z=0;
inline void Ot(){fwrite(sr,1,C+1,stdout),C=-1;}
void print(R int x){
    if(C>1<<20)Ot();if(x<0)sr[++C]='-',x=-x;
    while(z[++Z]=x%10+48,x/=10);
    while(sr[++C]=z[Z],--Z);sr[++C]=' ';
}
const int N=(1<<18)+5,P=998244353;
inline int add(R int x,R int y){return x+y>=P?x+y-P:x+y;}
inline int dec(R int x,R int y){return x-y<0?x-y+P:x-y;}
inline int mul(R int x,R int y){return 1ll*x*y-1ll*x*y/P*P;}
int ksm(R int x,R int y){
	R int res=1;
	for(;y;y>>=1,x=mul(x,x))(y&1)?res=mul(res,x):0;
	return res;
}
int r[19][N],w[2][N],lg[N],inv[19];
void Pre(){
	fp(d,1,18){
		fp(i,1,(1<<d)-1)r[d][i]=(r[d][i>>1]>>1)|((i&1)<<(d-1));
		lg[1<<d]=d,inv[d]=ksm(1<<d,P-2);
	}
	for(R int t=(P-1)>>1,i=1,x,y;i<262144;i<<=1,t>>=1){
		x=ksm(3,t),y=ksm(332748118,t),w[0][i]=w[1][i]=1;
		fp(k,1,i-1)
			w[1][k+i]=mul(w[1][k+i-1],x),
			w[0][k+i]=mul(w[0][k+i-1],y);
	}
}
int lim,d,n,m;
inline void init(R int len){lim=1,d=0;while(lim<len)lim<<=1,++d;}
void NTT(int *A,int ty){
	fp(i,0,lim-1)if(i<r[d][i])swap(A[i],A[r[d][i]]);
	for(R int mid=1;mid<lim;mid<<=1)
		for(R int j=0,t;j<lim;j+=(mid<<1))
			fp(k,0,mid-1)
				A[j+k+mid]=dec(A[j+k],t=mul(w[ty][mid+k],A[j+k+mid])),
				A[j+k]=add(A[j+k],t);
	if(!ty)fp(i,0,lim-1)A[i]=mul(A[i],inv[d]);
}
void Inv(int *a,int *b,int len){
	if(len==1)return b[0]=ksm(a[0],P-2),void();
	Inv(a,b,len>>1),lim=(len<<1),d=lg[lim];
	static int A[N],B[N];
	fp(i,0,len-1)A[i]=a[i],B[i]=b[i];fp(i,len,lim-1)A[i]=B[i]=0;
	NTT(A,1),NTT(B,1);
	fp(i,0,lim-1)A[i]=mul(A[i],mul(B[i],B[i]));
	NTT(A,0);
	fp(i,0,len-1)b[i]=dec(add(b[i],b[i]),A[i]);
	fp(i,len,lim-1)b[i]=0;
}
struct node{
	node *lc,*rc;vector<int>vec;int deg;
	void Mod(const int *a,int *r,int n){
		static int A[N],B[N],D[N];
		int len=1;while(len<=n-deg)len<<=1;
		fp(i,0,n)A[i]=a[n-i];fp(i,0,deg)B[i]=vec[deg-i];
		fp(i,n-deg+1,len-1)B[i]=0;
		Inv(B,D,len);
		lim=(len<<1),d=lg[lim];
		fp(i,n-deg+1,lim-1)A[i]=D[i]=0;
		NTT(A,1),NTT(D,1);
		fp(i,0,lim-1)A[i]=mul(A[i],D[i]);
		NTT(A,0);
		reverse(A,A+n-deg+1);
		init(n+1);
		fp(i,n-deg+1,lim-1)A[i]=0;
		fp(i,0,deg)B[i]=vec[i];fp(i,deg+1,lim-1)B[i]=0;
		NTT(A,1),NTT(B,1);
		fp(i,0,lim-1)A[i]=mul(A[i],B[i]);
		NTT(A,0);
		fp(i,0,deg-1)r[i]=dec(a[i],A[i]);
	}
    void Mul(){
        static int A[N],B[N];deg=lc->deg+rc->deg,vec.resize(deg+1),init(deg+1);
        fp(i,0,lc->deg)A[i]=lc->vec[i];fp(i,lc->deg+1,lim-1)A[i]=0;
        fp(i,0,rc->deg)B[i]=rc->vec[i];fp(i,rc->deg+1,lim-1)B[i]=0;
        NTT(A,1),NTT(B,1);
        fp(i,0,lim-1)A[i]=mul(A[i],B[i]);
        NTT(A,0);
        fp(i,0,deg)vec[i]=A[i];
    }
}pool[N],*rt;
struct QAQ{
	QAQ *lc,*rc;vector<int>vec;int l,r;
	void Mul(node* p){
		static int A[N],B[N],C[N],D[N];
		int mid=(l+r)>>1;init(r-l+1+1);
		fp(i,0,mid-l+1)A[i]=lc->vec[i],C[i]=p->lc->vec[i];
		fp(i,mid-l+2,lim-1)A[i]=C[i]=0;
		fp(i,0,r-mid)B[i]=rc->vec[i],D[i]=p->rc->vec[i];
		fp(i,r-mid+1,lim-1)B[i]=D[i]=0;
		NTT(A,1),NTT(B,1),NTT(C,1),NTT(D,1);
		fp(i,0,lim-1)A[i]=add(mul(A[i],D[i]),mul(B[i],C[i]));
		NTT(A,0);vec.resize(r-l+2);
		fp(i,0,r-l+1)vec[i]=A[i];
	}
}o[N],*qwq;
int a[N],tot,cnt;
inline node* newnode(){return &pool[tot++];}
inline QAQ* newQAQ(){return &o[cnt++];}
void solve(node* &p,int l,int r){
	p=newnode();
	if(l==r)return p->deg=1,p->vec.resize(2),p->vec[0]=P-a[l],p->vec[1]=1,void();
	int mid=(l+r)>>1;
	solve(p->lc,l,mid),solve(p->rc,mid+1,r);
	p->Mul();
}
int b[25],f[N];
void calc(node* p,int l,int r,const int *A){
	if(r-l<=512){
		fp(i,l,r){
			int x=a[i],c1,c2,c3,c4,now=A[r-l];
			b[0]=1;fp(j,1,16)b[j]=mul(b[j-1],x);
			for(R int j=r-l-1;j-15>=0;j-=16){
				c1=(1ll*now*b[16]+1ll*A[j]*b[15]+1ll*A[j-1]*b[14]+1ll*A[j-2]*b[13])%P,
				c2=(1ll*A[j-3]*b[12]+1ll*A[j-4]*b[11]+1ll*A[j-5]*b[10]+1ll*A[j-6]*b[9])%P,
				c3=(1ll*A[j-7]*b[8]+1ll*A[j-8]*b[7]+1ll*A[j-9]*b[6]+1ll*A[j-10]*b[5])%P,
				c4=(1ll*A[j-11]*b[4]+1ll*A[j-12]*b[3]+1ll*A[j-13]*b[2]+1ll*A[j-14]*b[1])%P,
				now=(0ll+c1+c2+c3+c4+A[j-15])%P;
			}
			fd(j,(r-l)%16-1,0)now=(1ll*now*x+A[j])%P;
			f[i]=now;
		}
		return;
	}
	int mid=(l+r)>>1,b[p->deg+1];
	p->lc->Mod(A,b,p->deg-1),calc(p->lc,l,mid,b);
	p->rc->Mod(A,b,p->deg-1),calc(p->rc,mid+1,r,b);
}
int x[N],y[N],A[N];
void loli(QAQ* &qwq,node *p,int l,int r){
	qwq=newQAQ(),qwq->l=l,qwq->r=r;
	if(l==r)return qwq->vec.resize(2),qwq->vec[0]=mul(y[l],ksm(f[l],P-2)),qwq->vec[1]=0,void();
	int mid=(l+r)>>1;
	loli(qwq->lc,p->lc,l,mid),loli(qwq->rc,p->rc,mid+1,r);
	qwq->Mul(p);
}
int main(){
//	freopen("testdata.in","r",stdin);
	n=read(),Pre();
	fp(i,1,n)x[i]=a[i]=read(),y[i]=read();
	solve(rt,1,n);
	fp(i,1,n)A[i-1]=mul(rt->vec[i],i);A[n]=0;
	calc(rt,1,n,A);
	loli(qwq,rt,1,n);
	fp(i,0,n-1)print(qwq->vec[i]);
	return Ot(),0;
}

```