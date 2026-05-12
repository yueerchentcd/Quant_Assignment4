#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>

// Stores Monte Carlo price and standard error.
struct MCResult {
    double npv;
    double stderr;
};

// Standard normal cumulative distribution function.
double norm_cdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

// Monte Carlo pricing for arithmetic Asian call option.
MCResult asian_call_mc(
    std::size_t samples,
    double S0,
    double K,
    int days,
    double sigma,
    double r,
    std::uint64_t seed
) {
    // Fixed seed gives reproducible Monte Carlo results.
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    const double dt = 1.0 / 255.0;
    const double T = days * dt;
    const double drift = (r - 0.5 * sigma * sigma) * dt;
    const double diffusion = sigma * std::sqrt(dt);
    const double discount = std::exp(-r * T);

    double sum_payoff = 0.0;
    double sum_payoff_sq = 0.0;

    for (std::size_t i = 0; i < samples; ++i) {
        double S = S0;
        double sum_prices = S0;  // include initial spot in the average

        // Simulate one daily GBM path.
        for (int d = 1; d <= days; ++d) {
            double z = normal(rng);
            S *= std::exp(drift + diffusion * z);
            sum_prices += S;
        }

        // Arithmetic average Asian payoff.
        double average_price = sum_prices / static_cast<double>(days + 1);
        double payoff = std::max(average_price - K, 0.0);

        sum_payoff += payoff;
        sum_payoff_sq += payoff * payoff;
    }

    double mean = sum_payoff / static_cast<double>(samples);
    double second_moment = sum_payoff_sq / static_cast<double>(samples);
    double variance = std::max(second_moment - mean * mean, 0.0);

    // Discount expected payoff to today.
    double npv = discount * mean;
    double stderr = discount * std::sqrt(variance / static_cast<double>(samples));

    return {npv, stderr};
}

// Central finite-difference Delta using common random numbers.
double asian_delta(
    std::size_t samples,
    double S0,
    double K,
    int days,
    double sigma,
    double r,
    std::uint64_t seed
) {
    double h = 0.01 * S0;  // 1% spot bump

    double up = asian_call_mc(samples, S0 + h, K, days, sigma, r, seed).npv;
    double down = asian_call_mc(samples, S0 - h, K, days, sigma, r, seed).npv;

    return (up - down) / (2.0 * h);
}

// Central finite-difference Vega using common random numbers.
double asian_vega(
    std::size_t samples,
    double S0,
    double K,
    int days,
    double sigma,
    double r,
    std::uint64_t seed
) {
    double h = 0.001;  // 0.1 volatility point bump

    double up = asian_call_mc(samples, S0, K, days, sigma + h, r, seed).npv;
    double down = asian_call_mc(samples, S0, K, days, sigma - h, r, seed).npv;

    return (up - down) / (2.0 * h);
}

// Black-Scholes European call price.
double european_call_price(double S0, double K, int days, double sigma, double r) {
    double T = static_cast<double>(days) / 255.0;

    double d1 = (std::log(S0 / K) + (r + 0.5 * sigma * sigma) * T)
              / (sigma * std::sqrt(T));
    double d2 = d1 - sigma * std::sqrt(T);

    return S0 * norm_cdf(d1) - K * std::exp(-r * T) * norm_cdf(d2);
}

// Analytical Black-Scholes Delta.
double european_call_delta(double S0, double K, int days, double sigma, double r) {
    double T = static_cast<double>(days) / 255.0;

    double d1 = (std::log(S0 / K) + (r + 0.5 * sigma * sigma) * T)
              / (sigma * std::sqrt(T));

    return norm_cdf(d1);
}

int main(int argc, char* argv[]) {
    // Default assignment-style parameters.
    std::size_t samples = 1000000;
    double S0 = 100.0;
    double K = 103.0;
    int days = 255;
    double sigma = 0.10;
    double r = 0.01;
    std::uint64_t seed = 42;

    // Optional full input: samples S0 K days sigma r seed.
    if (argc == 8) {
        samples = static_cast<std::size_t>(std::stoull(argv[1]));
        S0 = std::stod(argv[2]);
        K = std::stod(argv[3]);
        days = std::stoi(argv[4]);
        sigma = std::stod(argv[5]);
        r = std::stod(argv[6]);
        seed = static_cast<std::uint64_t>(std::stoull(argv[7]));
    } else if (argc == 2) {
        samples = static_cast<std::size_t>(std::stoull(argv[1]));
    }

    MCResult asian = asian_call_mc(samples, S0, K, days, sigma, r, seed);
    double delta_asian = asian_delta(samples, S0, K, days, sigma, r, seed);
    double vega_asian = asian_vega(samples, S0, K, days, sigma, r, seed);

    double euro_price = european_call_price(S0, K, days, sigma, r);
    double euro_delta = european_call_delta(S0, K, days, sigma, r);

    std::cout << std::fixed << std::setprecision(8);

    std::cout << "Samples: " << samples << "\n";
    std::cout << "Seed: " << seed << "\n";
    std::cout << "S0: " << S0 << ", K: " << K
              << ", days: " << days << ", sigma: " << sigma
              << ", r: " << r << "\n\n";

    std::cout << "Asian Call Option\n";
    std::cout << "NPV   = " << asian.npv << "\n";
    std::cout << "SE    = " << asian.stderr << "\n";
    std::cout << "Delta = " << delta_asian << "\n";
    std::cout << "Vega  = " << vega_asian << "  per 1.0 volatility\n";
    std::cout << "Vega  = " << vega_asian * 0.01 << "  per 1 volatility point\n\n";

    std::cout << "European Call Option\n";
    std::cout << "NPV   = " << euro_price << "\n";
    std::cout << "Delta = " << euro_delta << "\n\n";

    std::cout << "Comparison\n";
    std::cout << "Asian NPV is lower because averaging reduces volatility.\n";
    std::cout << "Asian Delta is lower because averaging reduces spot sensitivity.\n";

    return 0;
}
