#include "grav2.cpp"
extern "C" double radial(double r, const double* table, double* phi){
    Vec a{};
    *phi=smooth({r,0,0,0,0,0},a,table);
    return a.x;
}
