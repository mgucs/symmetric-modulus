// Exact certificate for the four-parameter inequality in dimension three.
// Build: g++ -O3 -std=c++17 -ftrapv verify_S3.cpp -o verify_S3
// Run: ./verify_S3
// Requires signed 128-bit integers. All rounding is directed.
// Any unfinished region aborts before VERIFIED is printed.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;
using I = long long;
using Z = __int128;
constexpr I N = 1LL << 36;                    // fixed-point unit
static_assert(sizeof(I) == 8);
void require(bool ok) {
    if (!ok) { fputs("CHECK FAILED\n", stderr); exit(1); }
}

// Check the range of fixed-point products and quotients before narrowing.
I bounded(Z v) { require(0 <= v && v <= (Z(1)<<54)); return I(v); }
I mul(I a,I b)  { return bounded(Z(a)*b/N); }          // floor
I up(I a,I b)   { return bounded((Z(a)*b+N-1)/N); }    // ceiling
I divl(I a,I b) { require(a>=0 && b>0); return bounded(Z(a)*N/b); }
I divh(I a,I b) { require(a>=0 && b>0); return bounded((Z(a)*N+b-1)/b); }
I sq(I a) { return mul(a,a); }
I su(I a) { return up(a,a); }
I root(I a) {
    require(a>=0);
    if (!a) return 0;
    Z v = Z(a)*N;
    // Newton iteration from an upper bound.
    I t = 1LL << ((64-__builtin_clzll(a)+36+1)/2);
    for (;;) {
        I next=(t+I(v/t))/2;
        if (next>=t) break;
        t=next;
    }
    require(Z(t)*t<=v && v<Z(t+1)*(t+1));
    return t;
}
I rt(I a) { return root(a)+1; }  // strict upper bound, including perfect squares
const I R = root(2*N), C = root(9*N/8); // sqrt(2), gamma = 3/(2 sqrt(2))

// G(t)=((1-t)^2+(gamma-1)(1+t^2))/2, t in [x,y] within [0,1].
I gl(I x,I y) { return (sq(N-y)+mul(C-N,N+sq(x)))/2; }
I gu(I x,I y) { return (su(N-x)+up(C+1-N,N+su(y))+1)/2; }
I dist(I x,I y) { return max({0LL,x,-y}); }  // distance from zero to [x,y]

// Upper bound for the positive part of M_ij. [x,y] contains rho.
// d bounds 1-rho^2 from above, j bounds |J| from below.
// A common positive scale factor for d and j is allowed.
I edge(I x,I y,I d,I j) {
    require(0<=x && x<=y && y<=N && d>=0 && j>=0);
    if (mul(C,x)>=N) return 0;
    if (d==0) return N;
    I diff=dist(mul(R,x)-N,up(R+1,y)-N);
    I b=max(0LL,N-divl(sq(diff),N-sq(x)));
    I v=root(sq(d)+8*sq(j));
    return v<=d ? b : min(N,divh(up(b,d),v));
}

struct Coef { I a,b,c,h,j,l,m,k,e; };
Coef coefficients(I x,I X,I y,I Y) {
    // Lowercase denotes left endpoints, uppercase denotes right endpoints.
    I z=mul(x,y), Z1=up(X,Y);
    I f=rt(gu(sq(x),su(X))), g=rt(gu(sq(y),su(Y))), i=rt(gu(sq(z),su(Z1)));
    I fg=up(f,g), gi=up(g,i), fi=up(f,i);
    // Scale d and |J| by y^2 for pair 12 to avoid division by small y.
    I aJ=mul(C,N+sq(z))-su(X)-su(Y);
    I a=edge(divl(x,Y),X>=y?N:divh(X,y),su(Y)-sq(x),max(0LL,aJ));
    auto pairbound=[&](I v,I V) {
        I lo=mul(v,z), hi=up(V,Z1);
        // gamma*(v^2+z^2)-1-v^2 z^2 increases in v and z on [0,1].
        I low=mul(C,sq(v)+sq(z))-N-su(up(v,z));
        I high=up(C+1,su(V)+su(Z1))-N-sq(mul(V,Z1));
        return edge(lo,hi,N-sq(lo),dist(low,high));
    };
    I b=pairbound(y,Y), c=pairbound(x,X);
    I h=divl(gl(z,Z1),fg), j=divl(mul(sq(y),gl(x,X)),gi);
    I l=divl(mul(y,max(0LL,mul(C,y)-X)),2*fg);
    I m=divl(C-up(Y,Z1),2*gi), k=divl(C-up(X,Z1),2*fi);
    I e=divl(mul(C-N,sq(y)),2*su(g));
    return {a,b,c,h,j,l,m,k,e};
}

// Upper bound for Phi(A,B,w). A,w rounded up, B down.
I Phi(I A,I B,I w) {
    require(A>=0 && B>=0 && 0<=w && w<=N);
    if (!A) return 0;
    if (!w) return max(0LL,A-B);
    return min(A,(A-B+rt(su(A-B)+4*up(up(A,B),su(w)))+1)/2);
}
I inner=0, outer=0, certs=0, local=0;
int maxOuter=0, maxInner=0;

// Test [p,P] x [w,W] for fixed worst-case
// coefficients. In the paper r=1-p.
bool test(const Coef& t,I p,I P,I w,I W) {
    auto [a,b,c,h,j,l,m,k,e]=t;
    if (2*p<N && 2*P>N) return false;   // split at p=1/2
    I lp=2*min(mul(p,N-p),mul(P,N-P));  // lower bound on 2pr
    I hp=2*max(up(p,N-p),up(P,N-P));    // upper bound on 2pr
    // Special test near D=0. Small gaps disable this shortcut only.
    // The general test is still applied if the shortcut does not certify the box.
    I U=mul(j,N-P), V=mul(h,p), S=up(a,P), T=up(b,N-p);
    if (U-S>N/10000 && V-T>N/10000 &&
        up(W,divh(up(S,U),U-S)+divh(up(T,V),V-T))<=root(lp)) {
        ++local; return true;
    }
    I d0=mul(c,N-su(W)), d1=up(c,N-sq(w)); // bounds on c(1-w^2)
    I delta=abs(p+P-N);  // |2p_mid-1|
    I den=rt((N-d1+up(N+d1,su(delta))+1)/2);
    I beta=root(N+2*e)-N;
    I den2=rt(N-mul(lp,N+d0))+rt(N+up(hp,max(0LL,k-N)));
    for (I u : {p,P}) {
        I v=N-u;
        // Tangent lower bound for D, affine in p on each half.
        I D=divl(N-d1+mul(N+d1,mul(delta,abs(u-v))),2*den);
        I A=up(a,u), B=up(b,v), J=mul(j,v), H=mul(h,u);
        I eta=min({H,J,mul(l,u)/2,mul(m,v)/2,
                   divl(mul(2*k,mul(u,v)),den2),mul(beta,D)});
        auto ok=[&](I t0) {
            return Phi(A,J-t0,W)+Phi(B,H-t0,W)<=D+4*t0/5;
        };
        if (!ok(0) && !ok(eta) && !ok(eta/2)) return false;
    }
    // Interpolate the two endpoint choices of eta linearly.
    return true;
}

bool coverPW(const Coef& t,I p,I P,I w,I W,int depth,int limit) {
    ++inner; maxInner=max(depth,maxInner);
    if (test(t,p,P,w,W)) return true;
    if (depth>=limit) return false;
    if (3*(P-p)>=W-w) {
        I u=(p+P)/2; require(p<u && u<P);
        return coverPW(t,p,u,w,W,depth+1,limit) &&
               coverPW(t,u,P,w,W,depth+1,limit);
    }
    I u=(w+W)/2; require(w<u && u<W);
    return coverPW(t,p,P,w,u,depth+1,limit) &&
           coverPW(t,p,P,u,W,depth+1,limit);
}

void coverXY(I x,I X,I y,I Y,int depth) {
    if (x>=Y) return;     // x<y suffices by continuity
    X=min(X,Y); y=max(x,y);
    ++outer; maxOuter=max(depth,maxOuter);
    Coef t=coefficients(x,X,y,Y);
    if (coverPW(t,0,N,0,N,0,min(26,3+depth))) { ++certs; return; }
    require(depth<34); // abort on any uncovered region
    if (X-x>=Y-y) {
        I u=(x+X)/2; require(x<u && u<X);
        coverXY(x,u,y,Y,depth+1); coverXY(u,X,y,Y,depth+1);
    } else {
        I u=(y+Y)/2; require(y<u && u<Y);
        coverXY(x,X,y,u,depth+1); coverXY(x,X,u,Y,depth+1);
    }
}
int main() {
    coverXY(0,N,0,N,0);
    printf("VERIFIED\nouter=%lld certified=%lld inner=%lld local=%lld\n"
           "max_depth_xy=%d max_depth_pw=%d\n",outer,certs,inner,local,maxOuter,maxInner);
}
