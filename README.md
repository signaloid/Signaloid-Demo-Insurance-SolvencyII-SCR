[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Insurance-SolvencyII-SCR#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Insurance-SolvencyII-SCR#gh-light-mode-only)

# Signaloid Demo: Solvency II SCR Calculation

Reference implementation of nested Monte Carlo simulation for calculating the Solvency Capital Requirement (SCR) of variable annuity portfolios with Guaranteed Minimum Accumulation Benefits (GMAB).

## Overview

This demonstration shows how to implement and speed up the nested stochastic simulations that the Solvency II regulatory framework requires, using Signaloid's distribution arithmetic.

### The challenge

Solvency II requires insurers to calculate the 99.5% Value-at-Risk (VaR) of their Basic Own Funds over a one-year horizon. For variable annuities with guarantees, this requires:

- **Outer loop**: Simulate scenarios of market evolution over one year under the real-world measure.
- **Inner loop**: For each scenario, value the liabilities using a large number of risk-neutral paths to maturity.

The traditional approach runs one inner Monte Carlo loop for every outer scenario.
This demo runs 256 outer scenarios.
In Monte Carlo mode, each outer scenario runs `-M` inner paths.
On the Signaloid platform, one distributional inner path replaces the inner Monte Carlo loop.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Insurance-SolvencyII-SCR.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using the GNU Scientific Library (GSL) to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw® compatibility shim in `submodules/compat`.

### Execution

Run in Monte Carlo mode with 50,000 inner paths per outer scenario:
```bash
./demo-native-mc -M 50000 -S 4
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the 256 outer scenario losses, which are the Monte Carlo samples of the loss distribution.
For a scalar output, `data.out` has the single output value.

## Command-line options

```
Example: Solvency II SCR Nested Stochastic Simulation - Signaloid version
Usage: Valid command-line arguments are:
	[-o, --output <Path to output CSV file : str>] (Specify the output file.)
	[-S, --select-output <output : int (Default: 5)>] (Compute 0-indexed output. Calculate all possible outputs if equal to 5.)
	[-M, --multiple-executions <Number of inner paths : int>] (Monte Carlo mode with this many inner risk-neutral paths per outer scenario. Also enables timing.)
	[-T, --time] (Timing mode: Times and prints the timing of the kernel execution.)
	[-v, --verbose] (Verbose mode: Prints extra information about demo execution.)
	[-j, --json] (Print output in JSON format.)
	[-h, --help] (Display this help message.)

Both modes run 256 outer real-world scenarios. In Monte Carlo mode the outer
scenario losses are the Monte Carlo samples of the loss distribution.
```

## Outputs

Use `-S` to select an output:

| `-S` | Output | Type |
|------|--------|------|
| 0 | SCR (99.5% VaR of the one-year loss) | Scalar |
| 1 | Expected Shortfall at 99.5% | Scalar |
| 2 | Initial liability per policy at t=0 | Scalar |
| 3 | Mean liability per policy at t=1 | Scalar |
| 4 | Loss distribution (NAV change over the outer scenarios) | Distribution |
| 5 | All outputs (default) | |

The outer scenarios are scalar samples from the demo's own seeded random number generator, so both modes see the same outer scenarios.
This makes outputs 0 to 3 scalars in both modes.
Output 4 is the empirical distribution of the per-scenario loss.
SCR and Expected Shortfall are a quantile and a tail mean of this distribution.

## Repository structure

```
.
├── README.md                           # This file
├── Makefile                            # Native Monte Carlo build (make local-build)
├── signaloid.yaml                      # Signaloid platform configuration
├── src/
│   ├── main.c                          # Entry point and output handling
│   ├── kernel.c                        # UxHw and Monte Carlo kernel entry points
│   ├── solvency2-outer.c               # Outer loop, VaR and Expected Shortfall
│   ├── solvency2-inner-uxhw.c          # UxHw inner loop (one distributional path)
│   ├── solvency2-inner-monte-carlo.c   # Monte Carlo inner loop (explicit paths)
│   ├── solvency2-liability.c           # GMAB contract and shared risk-neutral path
│   ├── solvency2-market.c              # Equity and Vasicek rate dynamics
│   ├── solvency2-random.c              # Seeded random number generator
│   ├── solvency2-config.h              # Model configuration
│   ├── utilities.c                     # Command-line parsing
│   └── config.mk                       # Source list for the Signaloid build
└── submodules/
    ├── common/                         # Command-line parsing and output routines
    └── compat/                         # UxHw compatibility layer for native builds
```

## Implementation details

### Nested simulation

The SCR calculation uses a two-level simulation:

1. **Outer loop** (real-world measure P):
   - Simulate market scenarios one year forward.
   - Each scenario has an equity return and a Vasicek interest rate path.

2. **Inner loop** (risk-neutral measure Q):
   - For each outer scenario, value the GMAB liability.
   - Project from t=1 to maturity (two years).
   - Calculate the option payoff: max(Guarantee - FundValue, 0).

3. **VaR extraction**:
   - Calculate the NAV change for each scenario.
   - Sort the changes and extract the 99.5th percentile, which is the SCR.

### Distribution-enabled inner loop

On the Signaloid platform, the inner loop uses a distributional increment instead of a loop over explicit paths:

```c
z = UxHwDoubleGaussDist(0.0, 1.0);
```

Arithmetic on `z` carries the whole distribution of the path, so one pass gives the distribution of the payoff.
The kernel then returns its mean with `UxHwDoubleNthMoment`.

### Option payoff handling

The GMAB is a put option: `max(K - S, 0)`.
In UxHw mode the payoff uses the UxHw support and mixture functions:
```c
double difference = guaranteeFloor - terminalFundValue;
double truncated = UxHwDoubleLimitDistributionSupport(difference, 0.0, DBL_MAX);
double strikeFraction = UxHwDoubleProbabilityGT(difference, 0.0);
payoff = UxHwDoubleMixture(truncated, 0.0, strikeFraction);
```
In Monte Carlo mode the payoff is `fmax(difference, 0.0)` for each path.

## Key parameters

Edit `src/solvency2-config.h`:

```c
kConfigOuterScenarios        = 256   // Real-world scenarios (one-year horizon)
kConfigTimeStepsPerYear      = 4     // Quarterly discretization
kConfigContractMaturityYears = 2     // GMAB maturity
kConfigVaRPercentileBps      = 9950  // 99.5% VaR (basis points)
```

The number of inner paths in Monte Carlo mode is set with `-M`.

## References

The source files cite these references by number.

1. European Commission, "Directive 2009/138/EC of the European Parliament and of the Council (Solvency II)," Official Journal of the European Union, 2009.
2. D. Bauer, D. Bergmann and A. Reuss, "Solvency II and Nested Simulations - a Least-Squares Monte Carlo Approach," Insurance: Mathematics and Economics, vol. 46, pp. 343-352, 2010.
3. M. B. Gordy and S. Juneja, "Nested Simulation in Portfolio Risk Measurement," Management Science, vol. 56, no. 10, pp. 1833-1848, 2010.
4. P. Glasserman, "Monte Carlo Methods in Financial Engineering," Springer, New York, 2003.
5. M. R. Hardy, "Investment Guarantees: Modeling and Risk Management for Equity-Linked Life Insurance," Wiley, 2003.
6. M. Broadie, Y. Du and C. C. Moallemi, "Efficient Risk Estimation via Nested Sequential Simulation," Operations Research, vol. 59, no. 4, pp. 827-840, 2011.
7. D. Blackman and S. Vigna, "Scrambled Linear Pseudorandom Number Generators," ACM Transactions on Mathematical Software, vol. 47, no. 4, Article 36, 2021.
8. G. E. P. Box and M. E. Muller, "A Note on the Generation of Random Normal Deviates," Annals of Mathematical Statistics, vol. 29, no. 2, pp. 610-611, 1958.
9. P. L'Ecuyer, "Random Number Generation," in Handbook of Computational Statistics, Springer, 2012, pp. 35-71.
10. D. E. Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms," 3rd ed., Addison-Wesley, 1997.
11. F. Black and M. Scholes, "The Pricing of Options and Corporate Liabilities," Journal of Political Economy, vol. 81, no. 3, pp. 637-654, 1973.
12. O. Vasicek, "An Equilibrium Characterization of the Term Structure," Journal of Financial Economics, vol. 5, pp. 177-188, 1977.
13. D. Brigo and F. Mercurio, "Interest Rate Models - Theory and Practice," 2nd ed., Springer, 2006.
14. J. M. Harrison and D. M. Kreps, "Martingales and Arbitrage in Multiperiod Securities Markets," Journal of Economic Theory, vol. 20, pp. 381-408, 1979.
15. J. M. Harrison and S. R. Pliska, "Martingales and Stochastic Integrals in the Theory of Continuous Trading," Stochastic Processes and their Applications, vol. 11, pp. 215-260, 1981.

## License

See [LICENSE](LICENSE).
