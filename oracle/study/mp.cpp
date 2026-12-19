#include "mp.hpp"

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("expected problem name");
    MpFloat::setDefaultPrecision(160);
    const std::string name = argv[1];
    if (name != "top" && name != "duffing" && name != "lorenz")
        throw std::invalid_argument("unrecognized problem");
    const auto lorenz = name == "lorenz";
    const auto duffing = name == "duffing";
    const int count = duffing ? 320 : 512;
    const auto h = MpInterval(std::ldexp(1.0, lorenz ? -12 : -8));
    MpIVector x(duffing ? 4 : 3);
    MpIMap field(lorenz ? "par:b;var:x,y,z;fun:10*(y-x),28*x-y-x*z,x*y-b*z;"
                 : duffing ? "par:d,a,w;var:x,v,c,s;fun:v,x-x*x*x-d*v+a*c,-w*s,w*c;"
                           : "var:x,y,z;fun:-y*z,z*x,-x*y;");
    if (lorenz) {
        field.setParameter("b", MpInterval(8.) / 3.);
        x[0] = x[1] = x[2] = MpInterval(1.);
    } else if (duffing) {
        field.setParameter("d", MpInterval(1.) / 5.);
        field.setParameter("a", MpInterval(3.) / 10.);
        field.setParameter("w", MpInterval(6.) / 5.);
        x[0] = MpInterval(-1.);
        x[1] = x[2] = MpInterval(1.);
        x[3] = MpInterval(0.);
    } else {
        x[0] = x[2] = MpInterval(3.) / 5.;
        x[1] = MpInterval(-4.) / 5.;
    }
    integrate_mp(field, x, h, count, 9);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
