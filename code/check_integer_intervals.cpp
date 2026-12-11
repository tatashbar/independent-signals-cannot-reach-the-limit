// Integer interval enclosure of the maximum of the tight family (pure leg, tight hold, pure leg).
// check_integer_intervals.py performs the same computation line by line with Python integers;
// the saved output in outputs/ was produced by that Python version. This C++ file was not compiled here.
// Build: g++ -std=c++17 -O2 -Wall -Wextra check_integer_intervals.cpp -o check_integer_intervals
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error This certificate requires checked assertions. Do not define NDEBUG.
#endif
using i64=std::int64_t; using I128=__int128_t;
constexpr i64 Q=i64(1)<<50;
i64 fl(I128 x,I128 y){assert(y>0);auto a=x/y; if(x<0 && x%y) --a; assert(a>-(I128(1)<<62)&&a<(I128(1)<<62));return (i64)a;}
i64 ce(I128 x,I128 y){return -fl(-x,y);}
struct I {i64 l,h; I():l(0),h(0){} I(i64 l_,i64 h_):l(l_),h(h_){assert(l<=h && l>-(i64(1)<<61) && h<(i64(1)<<61));} static I rat(i64 a,i64 b=1){return {fl(I128(a)*Q,b),ce(I128(a)*Q,b)};}};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
I operator*(I a,I b){I128 x=I128(a.l)*b.l,y=I128(a.l)*b.h,z=I128(a.h)*b.l,w=I128(a.h)*b.h;return {fl(std::min({x,y,z,w}),Q),ce(std::max({x,y,z,w}),Q)};}
I operator/(I a,I b){assert(b.l>0);return a*I(fl(I128(Q)*Q,b.h),ce(I128(Q)*Q,b.l));}
// Use -2 sum_{k=0}^{12} z^(2k+1)/(2k+1), z=(1-t)/(1+t).
I log_unit_p(i64 t){assert(t>=3*Q/4&&t<=Q); I one=I::rat(1),z=(one-I(t,t))/(one+I(t,t)),z2=z*z,p=z,sum=z;for(int k=1;k<=12;++k){p=p*z2;sum=sum+p/I::rat(2*k+1);}
return I::rat(0)-I::rat(2)*sum-I(0,1);}
I log_unit(I a){return {log_unit_p(a.l).l,log_unit_p(a.h).h};}
// Taylor degree 22 at t/16; reconstruct exp(t) by four squarings.
I exp_p(i64 t){assert(t>=-16*Q&&t<=16*Q); I T=I(t,t)/I::rat(16),term=I::rat(1),sum=term;for(int k=1;k<=22;++k){term=term*T/I::rat(k);sum=sum+term;}sum=sum+I(-1,1);for(int k=0;k<4;++k)sum=sum*sum;return sum;}
I ex(I a){return {exp_p(a.l).l,exp_p(a.h).h};}
// First-order rectangular automatic differentiation.
struct D { I a, r, f; D(I x):a(x){} D(I x,I y,I z):a(x),r(y),f(z){} };
D operator+(D x,D y){return {x.a+y.a,x.r+y.r,x.f+y.f};}
D operator-(D x,D y){return {x.a-y.a,x.r-y.r,x.f-y.f};}
D operator*(D x,D y){return {x.a*y.a,x.r*y.a+x.a*y.r,x.f*y.a+x.a*y.f};}
D operator/(D x,D y){I p=x.a/y.a;return {p,(x.r-p*y.r)/y.a,(x.f-p*y.f)/y.a};}
D lg(D x){return {log_unit(x.a),x.r/x.a,x.f/x.a};}
D expd(D x){I z=ex(x.a);return {z,z*x.r,z*x.f};}
template<class T> struct O { T U,V,F,E,C; };
template <class T,class L,class X> O<T> eval(T R,T f,int i,int j,L logg,X expp){
    T a=I::rat(3,10),s=I::rat(0)-log_unit(I::rat(3,4)),one=I::rat(1),two=I::rat(2),three=I::rat(3),cap=I::rat(3,5);
    T u=i==0?a*f:a+two*a/R*(one-f);
    T v=i==1?a*f/R:a/R+two*a*(one-f);
    T t1=i==0?s+logg(f):s,t2=i==1?s+logg(f):s;
    T A=v/(two*u+v),B=u/(u+two*v),Lft=j==1?t1:t2;
    T E=j==1?(B/A)*Lft-t2:(A/B)*Lft-t1;
    T H=expp(three*(j==1?B:A)*Lft),g=expp(E);
    T U=H*(j==1?u+two*(one-g)*v:g*u),V=H*(j==0?v+two*(one-g)*u:g*v);
    return {U,V,one+R/(one+R)*(U+V),E,R*V-cap};
}
struct Box { I r,f; };
template<class T> I centered(T x,T m,I r,I f,i64 mr,i64 mf){return m.a+x.r*I(r.l-mr,r.h-mr)+x.f*I(f.l-mf,f.h-mf);}
int main(){
 auto L=[](I a){return log_unit(a);}; auto E=[](I a){return ex(a);}; auto LD=[](D a){return lg(a);};auto ED=[](D a){return expd(a);};
 I cap=I::rat(3,5),ub=I::rat(140434902,100000000),lb=I::rat(140434901,100000000);
 auto w=eval(I::rat(312882,100000),I::rat(83111124,100000000),0,1,L,E);
 assert(w.C.h<0&&w.U.h<cap.l&&w.E.h<0&&w.F.l>lb.h);
 std::cout<<"witness passes all exact outward tests\n";
 for(int i=0;i<2;++i)for(int j=0;j<2;++j){
  std::vector<Box> todo;
  for(i64 k=0;k<16;k++)for(i64 l=0;l<16;l++)todo.push_back({{Q+3*Q*k/16,Q+3*Q*(k+1)/16},{3*Q/4+Q*l/64,3*Q/4+Q*(l+1)/64}});
  i64 n=0,keep=0,maxn=0;
  while(!todo.empty()){
    auto b=todo.back();todo.pop_back();++n;maxn=std::max(maxn,(i64)todo.size());
    auto o=eval(b.r,b.f,i,j,L,E);
    if(o.U.l>cap.h||o.C.l>0||o.E.l>0||o.F.h<ub.l)continue;
    i64 mr=(b.r.l+b.r.h)/2,mf=(b.f.l+b.f.h)/2;
    auto mid=eval(D(I(mr,mr)),D(I(mf,mf)),i,j,LD,ED);
    auto d=eval(D(b.r,I::rat(1),I::rat(0)),D(b.f,I::rat(0),I::rat(1)),i,j,LD,ED);
    if(centered(d.C,mid.C,b.r,b.f,mr,mf).l>0 || centered(d.U,mid.U,b.r,b.f,mr,mf).l>cap.h || centered(d.E,mid.E,b.r,b.f,mr,mf).l>0) continue;
    if(centered(d.F,mid.F,b.r,b.f,mr,mf).h<ub.l)continue;
    D lam=I::rat(1,64);
    if(centered(d.F-lam*d.C,mid.F-lam*mid.C,b.r,b.f,mr,mf).h<ub.l)continue;
    ++keep;
    if(b.r.h-b.r.l>=12*(b.f.h-b.f.l)){
      assert(b.r.l<mr&&mr<b.r.h);
      todo.push_back({{b.r.l,mr},b.f});todo.push_back({{mr,b.r.h},b.f});
    } else {
      assert(b.f.l<mf&&mf<b.f.h);
      todo.push_back({b.r,{b.f.l,mf}});todo.push_back({b.r,{mf,b.f.h}});
    }
  }
  std::cout<<"topology "<<(i+1)<<(j+1)<<": "<<n<<" boxes, "<<keep<<" subdivisions, maximum frontier "<<maxn<<"\n";
 }
 std::cout<<"certified 1.40434901 < public supremum < 1.40434902\n";
}
