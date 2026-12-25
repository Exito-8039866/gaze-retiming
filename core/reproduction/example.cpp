// Read exactly one window: 26 world angles then 26 head angles in degrees.
#include "build_table.hpp"
int main(){
    Sample z{}; for(double &x:z.g) if(!(std::cin >> x))return 2;
    for(double &x:z.h) if(!(std::cin >> x))return 2;
    Cell cells[4]; coefficients(z,cells);
    Store store; store.reserve(1); constructWindow(cells,store);
    std::cout << std::setprecision(17);
    for(int k=0;k<4;k++) {
        auto r=store.ranges.at(k);
        for(int j=r.offset;j<r.offset+r.n;j++) {
            auto seg=store.spans.at(j);
            double u=(seg.a+seg.b)/2;
            std::cout<< k+u << " " << directR<false>(cells[k],u) << " " << previewR(store,k,u) << "\n";
        }
    }
}
