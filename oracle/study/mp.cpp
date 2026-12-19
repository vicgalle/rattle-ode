// A high precision CAPD baseline. Serialize each MPFR endpoint exactly.
#include "capd/capdlib.h"
#include "capd/mpcapdlib.h"
#include "capd/dynsys/MpStepControl.h"
#include "capd/dynsys/OdeSolver.hpp"
#include "capd/poincare/TimeMap.hpp"
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace capd;
using Clock = std::chrono::steady_clock;
using Solver = capd::dynsys::OdeSolver<MpIMap, capd::dynsys::MpLastTermsStepControl>;
using Flow = capd::poincare::TimeMap<Solver>;

// A copy retains the source precision. Extract the exact signed significand
// and base-two exponent, bypassing decimal text rounding.
struct Endpoint : MpFloat {
    explicit Endpoint(const MpFloat& value) : MpFloat(value) {}
    void write() const {
        if (!mpfr_number_p(mpfr_rep)) throw std::runtime_error("nonfinite endpoint");
        if (mpfr_zero_p(mpfr_rep)) {
            std::cout << " 0 0";
            return;
        }
        mpz_t z;
        mpz_init(z);
        auto power = mpfr_get_z_2exp(z, mpfr_rep);
        std::vector<char> buf(mpz_sizeinbase(z, 10) + 2);
        std::cout << ' ' << mpz_get_str(buf.data(), 10, z) << ' ' << power;
        mpz_clear(z);
    }
};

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
    for (int rep = -1; rep < 9; ++rep) {
        auto begin = Clock::now();
        Solver solver(field, 36);
        solver.setAbsoluteTolerance(MpFloat("1e-40"));
        solver.setRelativeTolerance(MpFloat("1e-40"));
        Flow map(solver);
        MpC0Rect2Set set(x);
        Flow::SolutionCurve curve{MpInterval(0.)};
        map(h * double(count), set, curve);
        std::vector<MpIVector> grid;
        grid.reserve(count + 1);
        for (int j = 0; j <= count; ++j) grid.push_back(curve(h * double(j)));
        auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - begin).count();
        if (rep < 0) {
            for (const auto& row : grid) {
                for (int i = 0; i < row.dimension(); ++i) {
                    std::cout << "interval";
                    Endpoint(row[i].leftBound()).write();
                    Endpoint(row[i].rightBound()).write();
                    std::cout << '\n';
                }
            }
        } else std::cout << "ns " << ns << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
