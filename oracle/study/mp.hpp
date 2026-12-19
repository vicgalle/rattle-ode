#pragma once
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

inline void integrate_mp(MpIMap& field, const MpIVector& x, const MpInterval& h, int count,
                         int repetitions) {
    for (int rep = -1; rep < repetitions; ++rep) {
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
}
