// g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math enclose.cpp -o enclose
#include <cmath>
#include <fstream>
#include <string>
#include <limits>
#include <cstdio>
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;
double lo(double x){return nextafter(x,-INFINITY);}
double hi(double x){return nextafter(x, INFINITY);}
struct I{
    double a,b;
    I(double x=0):a(x),b(x){}
    I(double x,double y):a(x),b(y){assert(x<=y);}
};
I operator+(I x,I y){return {lo(x.a+y.a),hi(x.b+y.b)};}
I operator-(I x,I y){return {lo(x.a-y.b),hi(x.b-y.a)};}
I operator*(I x,I y){
    double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;
    return {lo(min({a,b,c,d})),hi(max({a,b,c,d}))};
}
struct Split{};
I inv(I x){if(x.a<=0) throw Split();return {lo(1/x.b),hi(1/x.a)};}
I operator/(I x,I y){return x*inv(y);}
I root(I x){return {lo(sqrt(x.a)),hi(sqrt(x.b))};}
double mag(I x){return max(abs(x.a),abs(x.b));}
struct T{
    I a[5];
    T(I x=0,int linear=0):a{x,I(linear),0,0,0}{}
    T(int n):T(I(n)){}
};
T operator+(T x,T y){for(int i=0;i<5;++i)x.a[i]=x.a[i]+y.a[i];return x;}
T operator-(T x,T y){for(int i=0;i<5;++i)x.a[i]=x.a[i]-y.a[i];return x;}
T operator*(T x,T y){
    T z;
    for(int i=0;i<5;++i) for(int j=0;j<=i;++j) z.a[i]=z.a[i]+x.a[j]*y.a[i-j];
    return z;
}
T operator/(T x,T y){
    T z;
    I h=inv(y.a[0]);
    for(int i=0;i<5;++i){
        I v=x.a[i];
        for(int j=1;j<=i;++j)v=v-y.a[j]*z.a[i-j];
        z.a[i]=v*h;
    }
    return z;
}
template<class A> A sq(A a){return a*a;}

constexpr int m=5, countTerms=(m+1)*(m+2)/2;
I coefficients[4][countTerms];
int idx(int j,int k){return j*(m+1)-j*(j-1)/2+k;}
void load(){
    ifstream file("profile.txt");
    for(int i=0;i<4;i++)for(int j=0;j<countTerms;j++){
        string t;
        file>>t;
        assert(!t.empty()&&t.size()<=10&&t[t.size()-8]=='.');
        t.erase(t.size()-8,1);
        I value=I(stoi(t))/I(10000000);
        if(i<2)assert(value.a>-.96);
        if(i==2)assert(value.a>.05);
        coefficients[i][j]=value;
    }
}
T scale(T x,I y){for(I& a:x.a)a=a*y;return x;}
I scale(I x,I y){return x*y;}
int fac(int n){return n>1 ? n*fac(n-1):1;}
template<class A> A func(A r,A u,bool coarse=false){
    A s=(I(13)-root(19))/30, fast=(I(13)+root(19))/30, z=fast/s;
    A X=(1-r)*sq((1-u*u)/(1+u*u)),Y=(1-r)*sq(2*u/(1+u*u));
    A power[3][m];
    A v[3]={r,X,Y};
    for(int i=0;i<3;i++){
        power[i][0]=1;
        for(int j=1;j<m;j++)power[i][j]=power[i][j-1]*v[i];
    }
    A a[4][3]={};
    for(int j=0;j<m;j++)for(int k=0;k<m-j;k++){
        int i=m-1-j-k;
        A B=scale(power[0][i]*power[1][j]*power[2][k],fac(m-1)/fac(i)/fac(j)/fac(k));
        for(int l=0;l<4;l++)for(int b=0;b<3;b++)
            a[l][b]=a[l][b]+scale(B,coefficients[l][idx(j+(b==1),k+(b==2))]);
    }
    A D[4],dx[4],dy[4];
    for(int i=0;i<4;i++){
        D[i]=r*a[i][0]+X*a[i][1]+Y*a[i][2];
        dx[i]=m*(a[i][1]-D[i]);
        dy[i]=m*(a[i][2]-D[i]);
    }
    A F=1+r*D[0],V=1+r*D[1],H=D[2],K=D[3];
    A G=2+D[0]+D[1]+2*X*(dx[0]-2*D[0])+2*Y*(dy[1]-2*D[1]);
    A L=2*(dy[0]-2*D[0]-dx[1]+2*D[1]);
    A J=2*(dx[2]-H)-z*(K+2*Y*(dy[3]-2*K));
    A N=K+2*X*(dx[3]-2*K)+2*z*(dy[2]-H);
    A d=X*F*F+r*H*H, e=V*V+X*r*K*K;
    A odd=2*X*r*sq((K*N-V*L)/e)+6*sq((V*N+X*r*K*L)/e);
    A jac=s/(1+u*u);
    if(coarse) return jac*(odd+6*(sq(G/H)+sq(J/F)));
    return jac*(odd+2*X*r*sq((F*G+H*J)/d)+6*sq((X*F*J-r*H*G)/d));
}
long long countBoxes=0;
I quad(double x,double y,double w,int depth){
    ++countBoxes;
    I X(x,x+w),Y(y,y+w),area=I(w)*w;
    try{
        if(depth>=4){
            I dx=func(T(X,1),T(Y)).a[4],dy=func(T(X),T(Y,1)).a[4];
            I e=(I(mag(dx))+I(mag(dy)))*area*area/180;
            if(e.b<.00015 || (depth>=9 && e.b*area.b<1e-10)){
                I midx=x+I(w/2),midy=y+I(w/2),r=I(w/2)/root(3);
                I q=(func(midx-r,midy-r)+func(midx+r,midy-r)+func(midx-r,midy+r)+func(midx+r,midy+r))/4;
                return (q+I(-e.b,e.b))*area;
            }
        }
    }catch(Split&){}
    if(depth>=18){
        I upper=func(X,Y,true);
        return I(0,upper.b)*area;
    }
    double h=w/2;
    return (quad(x,y,h,depth+1)+quad(x+h,y,h,depth+1))+
           (quad(x,y+h,h,depth+1)+quad(x+h,y+h,h,depth+1));
}
int main(){
    load();
    static_assert(numeric_limits<double>::is_iec559);
    I q=quad(0,0,1,0);
    printf("boxes %lld, enclosure [%.17g,%.17g], exact endpoints [%a,%a]\n",countBoxes,q.a,q.b,q.a,q.b);
    return !(q.b<10.6215 && q.b-q.a<.005 && q.a<10.621452 && q.b>10.621452);
}
