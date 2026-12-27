// Exact integer certificate for the compact quartic collision problem.
// Build with GNU C++20 and GMP, e.g.
// g++ -std=gnu++20 -O3 -Wall quartic_exact.cpp -lgmpxx -lgmp -o quartic_exact
// No floating point is used. See levels.tex for the proof of the tests.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions are required.
#endif

using namespace std;
using I=__int128;
using L=int64_t;
static_assert(sizeof(I)==16 && sizeof(int)==4 && ((-I(3))>>1)==-2);
using Key=tuple<int,int,int>;
constexpr int P=4608, NC=1024, NW=300, SIG=88, DEP=4;
constexpr int UNIT=1<<20, RAD=4096;
const char* slope="775177579016860915360574286601913016443101626899814347560083403770629156047606459847123296040310542433519";
struct Stat{L calls=0,room=0,pass=0,split=0;};
array<Stat,DEP+1> stats{};
array<mpz_class,NC> f;
array<int,NW+1> ebits,dbits;
array<int,81> omega;
inline int bits(const mpz_class &t){
    return t==0?0:int(mpz_sizeinbase(t.get_mpz_t(),2));
}
inline int p(int j,int q){ return (j*q+7)/8; }
inline I mag(I a){return a<0?-a:a;}
inline L sq(L a){return a*a;}

void init(){
    f[0]=mpz_class(1)<<P;
    f[1]=mpz_class(slope)<<(P-350);
    for(int j=0;j+2<NC;j++) f[j+2]=(f[j]*(2*j+1))/(4*(j+1)*(j+2));
    mpz_class u=mpz_class(1)<<(P-220),v=u,w;
    ebits[0]=ebits[1]=bits(u);
    for(int j=1;j<NW;j++){
        w=3+(u+(34*j)*v)/((2*j)*(2*j+1)*(2*j+2));
        ebits[j+1]=bits(w); u=v;v=w;
    }
    dbits[0]=1;
    for(int j=1;j<=NW;j++) dbits[j]=bit_width(unsigned(2*j*(2*j-1)));
    for(int q=0;q<=80;q++){
        mpz_class a=mpz_class(1)<<(q+128),b;
        mpz_root(b.get_mpz_t(),a.get_mpz_t(),8);
        omega[q]=int(b.get_ui());
    }
}
struct Raw {
    array<mpz_class,NW+1> x,y;
    array<int,NW+1> b;
    Raw(int a,int beta,int d){
        assert(sq(a)+sq(beta)<=(289LL<<(2*d)));
        auto D=1<<d;
        for(int j=NC-1;j>=0;j--){
            for(int m=0;m<2;m++){
                if(j<m) continue;
                mpz_class t=(a*x[m]-beta*y[m])>>d;
                y[m]=(beta*x[m]+a*y[m])>>d;
                x[m]=t+f[j]*(m?j:1);
            }
        }
        for(int j=1;j<NW;j++){
            int den=(2*j)*(2*j+1)*(2*j+2);
            x[j+1]=(((x[j-1]*D)+(a*x[j]-beta*y[j])*(2*j))>>d)/den;
            y[j+1]=(((y[j-1]*D)+(beta*x[j]+a*y[j])*(2*j))>>d)/den;
        }
        for(int j=0;j<=NW;j++) b[j]=max(bits(x[j]),bits(y[j]))+dbits[j];
    }
};
struct Point {
    I x=0,y=0;
    I lower()const{
        I u=mag(x),v=mag(y);
        return max(max(u,v),((u+v)*181)>>8)-RAD;
    }
    I upper()const{
        I u=mag(x),v=mag(y);
        return max(u,v)+((107*min(u,v)+255)>>8)+RAD;
    }
};
struct Step {int shift;array<Point,3> c;};
I extract(const mpz_class &val,int cut){
    assert(cut>0 && bits(val)<=cut+SIG+20);
    mpz_class v;
    mpz_tdiv_q_2exp(v.get_mpz_t(),val.get_mpz_t(),cut);
    I a=0;
    mpz_export(&a,nullptr,-1,sizeof(I),0,0,v.get_mpz_t());
    return val<0?-a:a;
}
struct Tape {
    vector<Step> poly;
    int bottom;
    Tape(const Raw &r,int q){
        int s=0;
        for(int j=0;j<=NW;j++) s=max(s,r.b[j]+p(j,q));
        s-=SIG;
        int N=20;
        for(int j=0;j<=NW;j++){
            if(r.b[j]+p(j,q)>s) N=max(N,j+2);
            assert(ebits[j]+dbits[j]+p(j,q)<=s);
        }
        while(sq(N)*65536<36LL*(omega[q]+1)) N++;
        assert(N<=NW);
        bottom=p(1,q);
        poly.resize(N+1);
        for(int j=0;j<=N;j++){
            int cut=s-p(j,q)-20;
            I x=extract(r.x[j],cut), y=extract(r.y[j],cut);
            poly[j].shift=p(j+1,q)-p(j,q);
            int h[3]={1,2*j,2*j*(2*j-1)};
            for(int k=0;k<3;k++){
                poly[j].c[k]={(x*h[k])>>20,(y*h[k])>>20};
            }
        }
    }
    array<Point,3> eval(int u,int v,int d)const{
        // tau=-w^2=(x+i*y)/2^(2d)
        int x=v*v-u*u,y=-2*u*v;
        array<Point,3> out{};
        for(int j=int(poly.size())-1;j>=0;j--){
            auto &z=poly[j];int e=z.shift+2*d;
            for(int m=0;m<(j?3:1);m++){
                I a=out[m].x,b=out[m].y;
                out[m].x=((x*a-y*b)>>e)+z.c[m].x;
                out[m].y=((y*a+x*b)>>e)+z.c[m].y;
            }
        }
        return out;
    }
};
struct Row{
    Raw r;
    map<int,Tape> tabs;
    Row(int a,int b,int d):r(a,b,d){}
};
map<Key,Row> rows;

// Matrix majorant for the normalized jet. The output bounds use scale 2^14.
struct Bound {L P0,B1,B2;};
inline L ceildiv(L n,L d){return (n+d-1)/d;}
Bound transport(int A,int W,int D){
    // A and W are upper bounds in units of 1/16.
    L m=2048LL*D;
    assert(91*(2*A+3*W+16)<=8*m && A<=272 && W<=432);
    L p0=0,p1=0,p2=UNIT,c0=0,c1=0,c2=UNIT;
    for(int j=1;j<=16;j++){
        L x=ceildiv(91*(A*p0+32*p1+16*p2),m*j);
        L y=ceildiv(91*(W*p0+32*p2),m*j);
        L z=ceildiv(91*((2*W+16)*p0+(2*A+W)*p1),m*j);
        c0+=(p0=x);c1+=(p1=y);c2+=(p2=z);
    }
    L tail=max(p0,max(p1,p2));
    if(c2+tail>=2*UNIT) return {0,0,0};
    return {(2*UNIT-c2-tail)/64,ceildiv(c0+tail,64),ceildiv(c1+tail,64)};
}
inline int root16(int n,int D){
    int l=0,r=512;
    while(r-l>1){
        int m=(l+r)>>1;
        if(sq(m*D)<256LL*n) l=m; else r=m;
    }
    assert(sq(r*D)>=256LL*n);
    return r;
}
inline bool valid_omega(int u,int v,int D){
    return sq(u-1)-sq(abs(v)+1)<=18*sq(D) &&
           sq(abs(v)-1)-sq(u+1)<=18*sq(D);
}
// Around the nonzero pair use the analytic contraction in levels.tex.
inline bool inside(int t,int k,int D){
    return 32*abs(10000*t-k*D)+320000<=10000*D;
}
void check(int a,int b,int u,int v,int d){
    assert(4<=d && d<=4+DEP);
    int D=1<<d;
    assert(abs(a)<16*D && b>0 && b<5*D && u>0 && u<19*D && (v&1) && abs(v)<19*D);
    auto &st=stats[d-4];
    st.calls++;
    if(50*(b-1)>201*D || !valid_omega(u,v,D)) return;
    // Half-line energy filters, after clearing denominators.
    L U=u-1,B=b+1,H=a+1,V=v+1;
    if(U>0){
        if(V<0 && 2*D*U*U<H*B*B) V=0;
        if(2*D*sq(U*U)>2*H*U*U*B*B+D*sq(B*B)+2*V*U*B*B*B) return;
    }
    int A=root16((abs(a)+1)*(abs(a)+1)+(b+1)*(b+1),D);
    int W=root16((u+1)*(u+1)+(abs(v)+1)*(abs(v)+1),D);
    if((1600LL*A+29LL*W*W)*W*W<986LL*65536) return;
    if(inside(a,38274,D) && inside(b,40057,D) && inside(u,12387,D) && inside(v,-4943,D)){
        st.room++;return;
    }
    auto [pp,B1,B2]=transport(A,W,D);
    if(pp>0){
        assert(pp<=16384 && B1<32768 && B2<32768);
        int t=(u*u+v*v)<<(16-2*d);
        int q=int(lower_bound(omega.begin(),omega.end(),t)-omega.begin());
        assert(q<=80);
        Row &R=rows.try_emplace(Key{a,b,d},a,b,d).first->second;
        auto &T=R.tabs.try_emplace(q,R.r,q).first->second;
        auto z=T.eval(u,v,d);
        for(auto x:z) assert(mag(x.x)<(I(1)<<98) && mag(x.y)<(I(1)<<98));
        I hh=z[2].upper();
        L wl=max(max(u,abs(v)),((u+abs(v))*181)>>8);
        if(z[0].lower()*pp*(1<<T.bottom)>hh*B1 ||
           z[1].lower()*pp*wl>hh*B2*D){
            st.pass++;return;
        }
    }
    if(d==4+DEP){
        fprintf(stderr,"UNRESOLVED: %d %d %d %d / %d\n",a,b,u,v,D);
        exit(2);
    }
    st.split++;
    for(int da:{-1,1})for(int db:{-1,1})for(int du:{-1,1})for(int dv:{-1,1})
        check(2*a+da,2*b+db,2*u+du,2*v+dv,d+1);
}
int main(){
    init();
    vector<pair<int,int>> starts;
    for(int i=0;i<146;i++)for(int j=-152;j<152;j++){
        int u=2*i+1,v=2*j+1;
        if(valid_omega(u,v,16)) starts.push_back({u,v});
    }
    printf("w squares %zu, a squares %d\n",starts.size(),192*33);fflush(stdout);
    for(int i=-64;i<128;i++){
        for(int j=0;j<33;j++){
            rows.clear();
            for(auto [u,v]:starts) check(2*i+1,2*j+1,u,v,4);
        }
        if((i+1)%32==0){
            printf("Re a <= %d: pass=%lld split=%lld\n",(i+1)/8,
                (long long)stats[0].pass,(long long)stats[0].split);
            fflush(stdout);
        }
    }
    puts("depth total energy-or-range contraction transport subdivided");
    for(int d=0;d<=DEP;d++){
        auto c=stats[d];
        if(c.calls) printf("%d %lld %lld %lld %lld %lld\n",d,(long long)c.calls,
           (long long)(c.calls-c.pass-c.room-c.split),(long long)c.room,(long long)c.pass,(long long)c.split);
    }
    puts("No unresolved boxes.");
    return 0;
}
