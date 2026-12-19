// The same CAPD-MP integration for the extended problem set. Read the
// polynomial in CAPD's notation, with an exact rational per coefficient.
#include "mp.hpp"

static MpInterval rational() {
    int a, b;
    if (!(std::cin >> a >> b) || b <= 0) throw std::invalid_argument("invalid exact coefficient");
    return MpInterval(double(a)) / MpInterval(double(b));
}

int main() try {
    int n, count, parameters;
    std::string formula;
    if (!(std::cin >> n >> count >> parameters >> formula) ||
        n <= 0 || count <= 0 || parameters < 0)
        throw std::invalid_argument("expected grid and polynomial");
    MpFloat::setDefaultPrecision(160);
    MpIMap field(formula);
    for (int i = 0; i < parameters; ++i)
        field.setParameter("p" + std::to_string(i), rational());
    const auto h = rational();
    MpIVector x(n);
    for (int i = 0; i < n; ++i) x[i] = rational();
    integrate_mp(field, x, h, count, 0);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
