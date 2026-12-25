// Independently enumerate small covers, including zero-price camera boundaries.
#include "cover.hpp"
#include <random>
#include <iostream>

int main() {
    std::mt19937 rng(217);
    for (int rep=0; rep<5000; ++rep) {
        const int n=1+rng()%3, m=1+rng()%3;
        std::vector<cover::Point> a(n), b(m);
        std::vector<double> ca(n), cb(m);
        for (auto sequence: {&a,&b})
            for (auto &p:*sequence) p={double(rng()%32),double(rng()%32)};
        for (auto prices: {&ca,&cb})
            for (auto &x:*prices) x=(rng()%9)/2.;
        const double fee=rep%3==0 ? 0 : rep%3==1 ? 2 : 10;
        cover::forkFee=rep%2 ? 2 : 0;
        double best=1e9;
        for (int mask=0; mask<(1<<(n*m)); ++mask) {
            int da[3]={}, db[3]={};
            double sum=0;
            for (int i=0;i<n;i++) for (int j=0;j<m;j++) if (mask & (1<<(m*i+j))) {
                sum+=std::hypot(a[i].x-b[j].x,a[i].y-b[j].y)/8;
                if (da[i]++) sum+=cover::forkFee;
                if (db[j]++) sum+=fee;
            }
            for (int i=0;i<n;i++) if (!da[i]) sum+=ca[i];
            for (int j=0;j<m;j++) if (!db[j]) sum+=cb[j];
            best=std::min(best,sum);
        }
        double cost=0, actual=0;
        int da[3]={}, db[3]={};
        for (auto e:cover::solve_with_boundaries(a,b,ca,cb,true,fee)) {
            cost+=e.cost;
            int i=e.a, j=e.b;
            if (i<0) actual+=cb[j];
            else if (j<0) actual+=ca[i];
            else actual+=std::hypot(a[i].x-b[j].x,a[i].y-b[j].y)/8;
            if (i>=0 && da[i]++) actual+=cover::forkFee;
            if (j>=0 && db[j]++) actual+=fee;
        }
        for (int i=0;i<n;i++) assert(da[i]);
        for (int j=0;j<m;j++) assert(db[j]);
        assert(std::abs(cost-best)<1e-8 && std::abs(actual-best)<1e-8);
    }
    std::cout<<"5000 covers passed\n";
}
