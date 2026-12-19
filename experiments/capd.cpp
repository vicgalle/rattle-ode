// Independent interval reference for the same real IVPs. Run with a
// CAPD build that uses directed rounding. No Python floats enter the IVP.
#include "capd/capdlib.h"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace capd;
using Clock = std::chrono::steady_clock;
constexpr int order = 20;

struct Problem {
    std::string formula;
    IVector start;
    int coordinate;
    int level;
};

Problem problem(const std::string& name) {
    if (name == "top") {
        IVector x(3);
        x[0] = x[2] = interval(3) / 5;
        x[1] = interval(-4) / 5;
        return {"var:x,y,z;fun:-y*z,z*x,-x*y;", x, 1, 0};
    }
    if (name == "lorenz") {
        IVector x(3);
        x[0] = x[1] = x[2] = 1;
        return {"par:beta;var:x,y,z;fun:10*(y-x),28*x-y-x*z,x*y-beta*z;", x, 1, 3};
    }
    if (name == "duffing") {
        IVector x(4);
        x[0] = -1;
        x[1] = x[2] = 1;
        x[3] = 0;
        return {"par:d,a,w;var:x,v,c,s;fun:v,x-x*x*x-d*v+a*c,-w*s,w*c;", x, 0, 0};
    }
    throw std::invalid_argument("unknown problem");
}

void bounds(const interval& x) {
    std::cout << ' ' << std::hexfloat << x.leftBound() << ' ' << x.rightBound();
}

long long elapsed(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}

int main(int argc, char** argv) try {
    if (argc != 4) throw std::invalid_argument("expected MODEL POWER STEPS");
    const std::string name = argv[1];
    const int k = std::stoi(argv[2]);
    const int count = std::stoi(argv[3]);
    if (k < 0 || k > 30 || count < 1) throw std::invalid_argument("invalid grid");
    const double h = std::ldexp(1.0, -k);
    const Problem p = problem(name);
    IMap field(p.formula);
    if (name == "lorenz") field.setParameter("beta", interval(8) / 3);
    if (name == "duffing") {
        field.setParameter("d", interval(1) / 5);
        field.setParameter("a", interval(3) / 10);
        field.setParameter("w", interval(6) / 5);
    }
    // The solver chooses its own steps. Only the output grid matches RK4.
    for (int rep = -1; rep < 9; ++rep) {
        auto begin = Clock::now();
        IOdeSolver solver(field, order);
        ITimeMap flow(solver);
        C0Rect2Set set(p.start);
        ITimeMap::SolutionCurve curve(0.);
        flow(h * count, set, curve);
        auto flow_ns = elapsed(begin);
        std::vector<IVector> grid;
        grid.reserve(count + 1);
        for (int j = 0; j <= count; ++j) grid.push_back(curve(h * j));
        auto grid_ns = elapsed(begin);
        // Separate integration to the first upward section crossing.
        begin = Clock::now();
        IOdeSolver event_solver(field, order);
        ICoordinateSection section(p.start.dimension(), p.coordinate, p.level);
        IPoincareMap crossing(event_solver, section, poincare::MinusPlus);
        C0Rect2Set initial(p.start);
        interval event;
        crossing(initial, event);
        auto event_ns = elapsed(begin);
        if (rep == -1) {
            for (int j = 0; j <= count; ++j) {
                std::cout << "state " << j;
                for (int i = 0; i < p.start.dimension(); ++i) bounds(grid[j][i]);
                std::cout << '\n';
            }
            std::cout << "event";
            bounds(event);
            std::cout << '\n';
        } else {
            std::cout << "ns " << flow_ns << ' ' << grid_ns << ' ' << event_ns << '\n';
        }
    }
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
