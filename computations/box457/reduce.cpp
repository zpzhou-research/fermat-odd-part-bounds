// Short congruence check for x^4+y^5=z^7 with 682|x. No search over x.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z = std::int64_t;
constexpr Z m = 682, M = m*m*m*m;
constexpr Z Y = 60000000000LL, Zmax = 50000000;
static_assert(M == 216340335376LL && 2*Y < M);

Z power(Z a, int k, Z mod) {
    a = (a%mod + mod)%mod;
    Z value = 1;
    for (int j=0; j<k; ++j) value = value*a%mod;
    return value;
}

// Store the contribution to a CRT representative for each local fifth root.
struct Local {
    Z modulus;
    std::vector<std::array<Z,5>> roots;
    Local(Z p, int count): modulus(p*p*p*p), roots(modulus) {
        Z step = M/modulus, unit = step;
        while (unit%modulus != 1) unit += step;
        if (unit >= M) throw std::logic_error("CRT coefficient");
        std::vector<int> used(modulus);
        for (Z a=1; a<modulus; ++a) {
            if (a%p == 0) continue;
            Z key = power(a, 5, modulus);
            if (used[key] >= count) throw std::logic_error("excess roots");
            roots[key][used[key]++] = a*unit%M;
        }
        for (int n: used)
            if (n != 0 && n != count) throw std::logic_error("incomplete fibre");
    }
    const std::array<Z,5>& get(Z z) const {
        return roots[power(z, 7, modulus)];
    }
};

// Fourth powers contain their own negatives modulo each q = 1 (mod 8).
// For any other q retain both signs as well.
constexpr std::array<int,9> primes = {17, 41, 73, 89, 97, 113, 137, 193, 233};
bool possible[primes.size()][233][233];
void build_filter() {
    for (unsigned j=0; j<primes.size(); ++j) {
        int q = primes[j];
        bool good[233] = {};
        for (int r=0; r<q; ++r) {
            good[power(r,4,q)] = true;
            good[(q-power(r,4,q))%q] = true;
        }
        for (int z=0; z<q; ++z)
            for (int y=0; y<q; ++y)
                possible[j][z][y] = good[(power(z,7,q)-power(y,5,q)+q)%q];
    }
}

int main() {
    Local two(2,1), eleven(11,5), thirty_one(31,5);
    build_filter();
    Z classes=0, projected=0, in_box=0, passed=0;
    for (Z r=1; r<=m; ++r) {
        if (!two.get(r)[0] || !eleven.get(r)[0] || !thirty_one.get(r)[0]) continue;
        ++classes;
        for (Z z=r; z<=Zmax; z+=m) {
            ++projected;
            Z a = two.get(z)[0];
            const auto &us = eleven.get(z), &vs = thirty_one.get(z);
            if (!a || !us[0] || !vs[0]) throw std::logic_error("lost a lift");
            for (Z u: us) for (Z v: vs) {
                Z y=(a+u+v)%M;
                if (y > M/2) y-=M;
                if (y < -Y || y > Y) continue;
                ++in_box;
                // Independent Python comparison on the complete small projection.
                if (z <= 2046) std::cout << "sample " << z << ' ' << y << '\n';
                unsigned j=0;
                for (; j<primes.size(); ++j) {
                    int q=primes[j];
                    if (!possible[j][z%q][(y%q+q)%q]) break;
                }
                if (j == primes.size()) {
                    ++passed;
                    std::cout << "check " << z << ' ' << y << '\n';
                }
            }
        }
    }
    if (classes != 12) throw std::logic_error("wrong class count");
    std::cout << "totals " << classes << ' ' << projected << ' ' << in_box << ' ' << passed << '\n';
    return !std::cout;
}
