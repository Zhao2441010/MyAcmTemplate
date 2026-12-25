#滚动数组优化
```
dp的滚动优化方法,关键在于找到会被复用的部分
1.自身滚动
2.双数组交替滚动

0/1背包   <=j的会被多次复用且复用的必须是更新前的,所以j--即可自身滚动
完全背包  如果这个能放且放上最优,就放上,放上之后还能继续放,基于已更新去更新 j++

    int md=1;

    for(int i=1;i<=n;i++){
        for(int j=1;j<=m;j++){
            if(md==1){
                //上一轮是d2
                if(j>=a[i]){
                    d1[j]=max(d2[j],d2[j-a[i]]+b[i]);
                }else{
                    d1[j]=d2[j];
                }
            }else{
                //上一轮是d1
                if(j>=a[i]){
                    d2[j]=max(d1[j],d1[j-a[i]]+b[i]);
                }else{
                    d2[j]=d1[j];
                }
            }
        }
        md^=1;
        //md=1,d1存储结果,本轮结束md=0
        //md=0,d2存储结果,本轮结束md=1
    }

    if(md==0){
        //d1
        cout<<d1[m]<<endl;
    }else{
        //d2
        cout<<d2[m]<<endl;
    }
```

#背包DP
```
01不超重背包//不超重的最大价值
dp[i][j]前i种在重量j下最大价值

                         | dp[i-1][j]  第i件不放
状态转移方程  dp[i][j]=max| 
                         | dp[i-1][j-w]+val 放上去

    for(int i=1;i<=n;i++){
        for(int j=1;j<=weight;j++){
            if(w[i]<=j){
                a[i][j]=max(a[i-1][j],a[i-1][j-w[i]]+v[i]);
            }
            else{
                a[i][j]=a[i-1][j];
            }
        }
    }

滚动数组优化
    在dp中,每次需要用到上次的w<=现在j的  因为j-w[i]<=j
    所以,大于j的只需要更新一次
    小于j的会被后面的多次复用
    
    可以j--来实现自身滚动

    for(int i=1;i<=n;i++){
        for(int j=weight;j>=0;j--){
            if(w[i]<=j){
                a[j]=max(a[j],a[j-w[i]]+v[i]);
            }
            else{
                a[j]=a[j];
            }
        }
    }


    完全背包 基于已更新去更新 例如 0 0 0 6
             变成 2 0 0 6
                  2 4 0 6
                  2 4 6 8

             | dp[j]
    dp[j]=max|
             | dp[j-w]+val

    for(int i=1;i<=n;i++){
        for(int j=1;j<=weight;j++){
                if(j>=w[i])a[j]=max(a[j],a[j-w[i]]+v[i]);
            }
        }
    }
    
    
01最低重量背包//达到重量的最小代价
前i种在重量j下最小代价
                 |dp[i-1][j]       不用
    dp[i][j]=min |dp[i-1][j-w]+val 用上
                 |val              val>j

    for(int i=1;i<=n;i++){
        for(int j=1;j<=weight;j++){
            if(w[i]>=j){
                dp[i][j]=min(dp[i-1][j],v[i]);
            }else{
                dp[i][j]=min(dp[i-1][j],dp[i-1][j-w[i]]+v[i]);
            }
        }
    }
    完全背包
    for(int i=1;i<=n;i++){
        for(int j=1;j<=weight;j++){
            if(w[i]>=j)dp[j]=min(dp[j],v[i]);
            else{
                dp[j]=min(dp[j],dp[j-w[i]]+v[i]);
            }
        }
    }



分组背包,每组最多选1个

dp[i][j]  前i组重量j最大价值

             |dp[i-1][j]        不用本组
dp[i][j]=max |dp[i][j]          使用本组其他成员
             |dp[i-1][j-w]+val  使用这个

    for(int i=1;i<=n;i++){
        for(int j=1;j<=v;j++){
            dp[i][j]=max(dp[i][j],dp[i-1][j]);
            //使用本组其他成员或者不使用当前
            for(auto[wei,val]:a[i]){
                if(j>=wei){
                    dp[i][j]=max(dp[i][j],dp[i-1][j-wei]+val);
                }
            }
        }
    }

    for(int i=1;i<=n;i++){
        for(int j=v;j>=1;j--){
        //类似于背包dp,大状态更新需要小状态
            for(auto[wei,val]:a[i]){
                if(j>=wei){
                    dp[j]=max(dp[j],dp[j-wei]+val);
                }
            }
        }
    }

多重背包 第i件物品有mi个
二进制优化
    把m拆成 1 2 4 ...2^x k
    那么这些去组合可以表示1~m的任何数
    时间复杂度 nw∑logm
    int fist=1;
    while(num>=fist){
        a.push_back({val*fist,wei*fist});
        num-=fist;
        fist*=2;
    }
    if(num>0)a.push_back({val*num,wei*num});

    最优方法为单调栈 O(nwC)
```

#选k个子数组其和最大
```
dp[i][j][0]表示前i个,划分j个子区间,不选i的最大值
dp[i][j][1]                      选上i的
  
那么:
    dp[i][j][1]=max(dp[i-1][j][1]+a[i],dp[i-1][j-1][0]+a[i]);
        选上i,上一轮选了i-1,直接加上i   
              没选i-1,从j-1再单开

    dp[i][j][0]=max(dp[i-1][j][0],dp[i-1][j][1])
        不选i,直接从上一轮转移



        
    for(int i=1;i<=n;i++){
        for(int j=k;j>=1;j--){
            int p0j=dp[j][0],p1j=dp[j][1];
            int p0j_=dp[j-1][0],p1j_=dp[j-1][1];
            
            dp[j][0]=max(p0j,p1j);
            //dp[i][j][0]=max(dp[i-1][j][0],dp[i-1][j][1])
            
            dp[j][1]=max(p1j,p0j_)+a[i];
            //dp[i][j][1]=max(dp[i-1][j][1]+a[i],dp[i-1][j-1][0]+a[i]);
        }
    }

```

#最长递增子序列
```
int dd(vector<int>& a) {
    vector<int>tail(a.size()+1);
    tail[0]=-1e9;
    //单调不增换成1e9
    int mxtail=tail[0];
    int mxlen=0;
    for(auto t:a){
        if(t>mxtail){
            //修改>=可以实现单调不减
            tail[++mxlen]=t;
            mxtail=tail[mxlen];
        }else{
            int l=0,r=mxlen;
            int ans=0;
            while(l<=r){
                int mid=(l+r)/2;
                if(tail[mid]>t){
                    ans=mid;
                    r=mid-1;
                }else{
                    l=mid+1;
                }
            }
            int it=ans;
            tail[it]=t;
            if(it==mxlen)mxtail=tail[it];
        }
    }
    return mxlen;
}
```

#最长公共子序列
```
string LCS(const string& a, const string& b) {
    int n = a.size(), m = b.size();
    // dp[i][j] 表示 a[0..i-1] 与 b[0..j-1] 的 LCS 长度
    vector<vector<int>> dp(n + 1, vector<int>(m + 1, 0));

    // 1. 填表
    for (int i = 1; i <= n; ++i)
        for (int j = 1; j <= m; ++j)
            if (a[i - 1] == b[j - 1])
                dp[i][j] = dp[i - 1][j - 1] + 1;
            else
                dp[i][j] = max(dp[i - 1][j], dp[i][j - 1]);

    // 2. 回溯构造 LCS 字符串
    string res;
    for (int i = n, j = m; i && j; ) {
        if (a[i - 1] == b[j - 1]) {
            res.push_back(a[i - 1]);
            --i; --j;
        } else if (dp[i - 1][j] >= dp[i][j - 1])
            --i;
        else
            --j;
    }
    reverse(res.begin(), res.end());
    return res;
}
```

#矩阵快速幂加速递推
```
// int usedsize = + ;
struct Matrix {
	long long c[19][19];
} A,I;
Matrix operator*(const Matrix &x,const Matrix &y) {
	Matrix a;
	for(int i=1; i<=usedsize; i++){
		for(int j=1; j<=usedsize; j++){
            a.c[i][j]=0;
        }
    }
	for(int i=1; i<=usedsize; i++){
        for(int j=1; j<=usedsize; j++){
            for(int k=1; k<=usedsize; k++) {
				a.c[i][j]+=x.c[i][k]*y.c[k][j]%mod;
				a.c[i][j]%=mod;
			}
        }
    }	
	return a;
}

Matrix qp(Matrix a,int b){
    Matrix ans;
    for(int i=1;i<=usedsize;i++){
        for(int j=1;j<=usedsize;j++){
            if(i==j)ans.c[i][j]=1;
            else ans.c[i][j]=0;
        }
    }

    while(b>0){
        if(b&1)ans=ans*a;
        a=a*a;
        b>>=1;
    }
    return ans;
}


矩阵快速幂求递推
f1,f2...fk已知
那么fn,fn-1...fn-k+1=[fn-1,fn-2...fn-k ]  [矩阵A]

那么,我们可知fn,...fn-k+1= [fk,...f1][矩阵A]^(n-k)

比如斐波那契数列 f0=1,f1=1
fn,fn-1= f2,f1 |[1 , 1]|^(n-2)
               |[1 , 0]|


void solve(){
    int n;
    cin>>n;

    //[fn,fn-1]=[f1,f0][A]^(n-1)
    //Sum  c[i][1]*base[usedsize-i]

    //[fn,fn-1]=[f2,f1][A]^(n-2)
    //Sum  c[i][1]*base[usedsize-i+1]
    Matrix a=qp(A,n-1);

    int ans=0;
    for(int i=1;i<=usedsize;i++){
        ans=(ans+a.c[i][1]*base[usedsize-i])%mod;
    }
    cout<<ans<<endl;
}


signed main(){
ios::sync_with_stdio(0),cin.tie(0),cout.tie(0);
	
    A.c[1][1]=A.c[1][2]=A.c[2][1]=1;
    cin>>base[0]>>base[1];

    T
	
}
```
