// Independent exact evaluation of all 301 stored terms at selected centers.
// Build in this directory using GNU C++20 and GMP as in the proof.
// The included main is renamed and never called.
#define main quartic_original_sweep
#include "quartic_exact.cpp"
#undef main
#include <iostream>
static mpz_class to_mpz(I u) {
    mpz_class t;
    I z = mag(u);
    mpz_import(t.get_mpz_t(),1,-1,sizeof(I),0,0,&z);
    return u<0?-t:t;
}
int main() {
    init();
    mpz_class maxrad=0;
    int total=0;
    for (int d:{4,6,8}) {
        int D=1<<d;
        for (int ia:{-7,1,4,9,15}) for (int ib:{1,4}) {
            Raw r(ia*D+1,ib*D-1,d);
            for (int iu:{1,2,4,7,11,15,18}) for (int sign:{-1,1}) {
                int u=iu*D-1, v=sign*(iu*D-1);
                int q=0;
                while(omega[q]<((u*u+v*v)<<(16-2*d)))++q;
                Tape tape(r,q);
                auto out=tape.eval(u,v,d);
                int s=0;
                for(int j=0;j<=NW;j++)s=max(s,r.b[j]+p(j,q));
                s-=SIG;
                int x=v*v-u*u,y=-2*u*v;
                for (int k=0;k<3;k++) {
                    mpz_class re=0,im=0,pr=1,pi=0;
                    int j0=(k!=0);
                    for(int j=j0;j<=NW;j++) {
                        int h=k==0?1:(k==1?2*j:2*j*(2*j-1));
                        re+=(h*(r.x[j]*pr-r.y[j]*pi))<<(2*d*(NW-j));
                        im+=(h*(r.x[j]*pi+r.y[j]*pr))<<(2*d*(NW-j));
                        mpz_class rnew=x*pr-y*pi;
                        pi=y*pr+x*pi; pr=rnew;
                    }
                    int qshift=s-p(j0,q)+2*d*(NW-j0);
                    re=(re>>qshift)-to_mpz(out[k].x);
                    im=(im>>qshift)-to_mpz(out[k].y);
                    mpz_class norm=abs(re)+abs(im);
                    if(norm>maxrad)maxrad=norm;
                    assert(norm<4096);
                    ++total;
                }
            }
        }
    }
    std::cout << "Compared " <<total<<" full sums, worst integer L1 discrepancy " <<maxrad<<"\n";
    return 0;
}

