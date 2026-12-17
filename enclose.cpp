// g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math enclose.cpp -o enclose
#include <cmath>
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
I dec(int m){return I(m)/I(10000000);}
template<class A> A func(A r,A u,bool coarse=false){
    A a=dec(-3225185),d=dec(14347357),f=dec(6221077),g=dec(4665601);
    A c=dec(13440939),k=dec(4012992),m=dec(49728700),b=dec(-2184613),l=dec(-1873693);
    A i=dec(15043997),j=dec(-12935787);
    A s=(I(13)-root(19))/30, fast=(I(13)+root(19))/30;
    A X=(1-r)*sq((1-u*u)/(1+u*u)),Y=(1-r)*sq(2*u/(1+u*u)),h=X-Y;
    A U=a+f*h,D=d+g*h,F=1+r*(U+r*D),V=F+r*(i+r*j);
    A z0=1/(r+m*(X+k*Y)),z=r*z0,H=c*z0*(1+b*z+l*z*z);
    A G=2+(4*r-2)*U+i+(6*r-4)*D*r+j*r+2*h*r*(f+g*r)-2*Y*(2*i+3*j*r);
    A K=0-2*c*m*z0*z0*(1+2*b*z+3*l*z*z);
    A den=X*F*F+r*H*H;
    A odd=8*X*r*sq(((2*f-2*i)+(2*g-3*j)*r)/V)+6*sq(fast/s*k*K/V);
    A jac=s/(1+u*u);
    if(coarse) return jac*(odd+6*(sq(G/H)+sq(K/F)));
    return jac*(odd+2*X*r*sq((F*G+H*K)/den)+6*sq((X*F*K-r*H*G)/den));
}
long long countBoxes=0;
I quad(double x,double y,double w,int depth){
    ++countBoxes;
    I X(x,x+w),Y(y,y+w),area=I(w)*w;
    try{
        if(depth>=4){
            I dx=func(T(X,1),T(Y)).a[4],dy=func(T(X),T(Y,1)).a[4];
            I e=(I(mag(dx))+I(mag(dy)))*area*area/180;
            if(e.b<.00018 || (depth>=9 && e.b*area.b<1e-10)){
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
    static_assert(numeric_limits<double>::is_iec559);
    I q=quad(0,0,1,0);
    printf("boxes %lld, enclosure [%.17g,%.17g], exact endpoints [%a,%a]\n",countBoxes,q.a,q.b,q.a,q.b);
    return !(q.b<11.54 && q.b-q.a<.001 && q.a<11.5386713755 && q.b>11.5386713755);
}
