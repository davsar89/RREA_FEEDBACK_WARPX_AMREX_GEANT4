#include "rrea/RreaGaussLegendre8.H"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

double antiderivative(double x)
{
    // A deliberately nonuniform degree-14 field profile.  An eight-point
    // Gauss-Legendre rule integrates it exactly apart from roundoff.
    double sum = 0.0;
    double power = x;
    for (int degree = 0; degree <= 14; ++degree) {
        double const coefficient = (degree % 2 == 0 ? 1.0 : -0.375)
            * static_cast<double>(degree + 1);
        sum += coefficient * power / static_cast<double>(degree + 1);
        power *= x;
    }
    return sum;
}

double profile(double x)
{
    double sum = 0.0;
    double power = 1.0;
    for (int degree = 0; degree <= 14; ++degree) {
        double const coefficient = (degree % 2 == 0 ? 1.0 : -0.375)
            * static_cast<double>(degree + 1);
        sum += coefficient * power;
        power *= x;
    }
    return sum;
}

void require_close(double actual, double expected, char const* label)
{
    double const scale = std::max({1.0, std::abs(actual), std::abs(expected)});
    double const tolerance = 256.0 * std::numeric_limits<double>::epsilon() * scale;
    if (std::abs(actual - expected) > tolerance) {
        throw std::runtime_error(
            std::string(label) + " mismatch: actual=" + std::to_string(actual)
            + " expected=" + std::to_string(expected));
    }
}

}  // namespace

int main()
{
    try {
        double const begin = 0.17;
        double const split = 0.43;
        double const end = 0.91;
        std::vector<double> samples;
        double const whole = rrea::RreaGaussLegendre8Integrate<double>(
            begin,
            end,
            [&](double x) {
                samples.push_back(x);
                return profile(x);
            });
        double const expected = antiderivative(end) - antiderivative(begin);
        require_close(whole, expected, "degree-14 nonuniform profile");
        if (samples.size() != 8U) {
            throw std::runtime_error("Gauss-Legendre helper did not use exactly eight samples");
        }
        for (std::size_t i = 0; i < samples.size(); i += 2U) {
            if (!(samples[i] < samples[i + 1U])) {
                throw std::runtime_error("Gauss-Legendre sample order is not fixed -,+");
            }
        }

        double const pieces = rrea::RreaGaussLegendre8Integrate<double>(
            begin, split, profile)
            + rrea::RreaGaussLegendre8Integrate<double>(split, end, profile);
        require_close(pieces, expected, "piecewise clipped profile");
        if (rrea::RreaGaussLegendre8Integrate<double>(end, begin, profile) != 0.0) {
            throw std::runtime_error("empty/reversed interval did not return zero");
        }
    } catch (std::exception const& error) {
        std::cerr << "RREA Gauss-Legendre-8 smoke failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "RREA Gauss-Legendre-8 smoke passed\n";
    return 0;
}
