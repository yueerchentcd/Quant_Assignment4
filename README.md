# Asian Option Monte Carlo Pricer

This C++ program prices an arithmetic Asian call option using Monte Carlo simulation under geometric Brownian motion.

## Parameters

- Samples: 1000000
- Seed: 42
- S0: 100
- K: 103
- Days: 255
- sigma: 0.10
- r: 0.01

## Compilation

```bash
g++ -std=c++17 -O3 -Wall -Wextra asian.cpp -o asian
```

## Run

```bash
./asian 1000000 100 103 255 0.10 0.01 42
```

## Output

The program computes:

- Asian call NPV
- Asian call standard error
- Asian call Delta
- Asian call Vega
- European call NPV
- European call Delta

A fixed seed is used to make the Monte Carlo results reproducible.

The Asian option has lower NPV and Delta than the European option because the payoff depends on the arithmetic average price rather than only the terminal price.
