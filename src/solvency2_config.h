/*
 *	Copyright (c) 2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

/*
 *	solvency2_config.h
 *
 *	Configuration constants and type definitions for Solvency II
 *	nested stochastic simulation of variable annuity portfolios.
 *
 *	This header defines all numerical constants as enumeration values
 *	to eliminate magic numbers throughout the codebase, following
 *	best practices for maintainable scientific computing code.
 *
 *	References:
 *	[1] European Commission, "Directive 2009/138/EC of the European
 *	    Parliament and of the Council (Solvency II)," Official Journal
 *	    of the European Union, 2009.
 *	[2] Bauer, D., Bergmann, D., and Reuss, A., "Solvency II and Nested
 *	    Simulations - a Least-Squares Monte Carlo Approach," Insurance:
 *	    Mathematics and Economics, vol. 46, pp. 343-352, 2010.
 *	[3] Gordy, M.B. and Juneja, S., "Nested Simulation in Portfolio Risk
 *	    Measurement," Management Science, vol. 56, no. 10, pp. 1833-1848,
 *	    2010.
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003. (Chapters 4-7 on variance reduction
 *	    and simulation of stochastic processes)
 *	[5] Hardy, M.R., "Investment Guarantees: Modeling and Risk Management
 *	    for Equity-Linked Life Insurance," Wiley, 2003.
 *	[6] Broadie, M., Du, Y., and Moallemi, C.C., "Efficient Risk Estimation
 *	    via Nested Sequential Simulation," Operations Research, vol. 59,
 *	    no. 4, pp. 827-840, 2011.
 */

#ifndef SOLVENCY2_CONFIG_H
#define SOLVENCY2_CONFIG_H

#include <stddef.h>
#include <stdint.h>

/*
 *	Configuration enumeration for simulation parameters.
 *
 *	All magic numbers are centralised here following the principle of
 *	"single source of truth" for configuration values. This approach
 *	is recommended in McConnell, S., "Code Complete," 2nd ed.,
 *	Microsoft Press, 2004, Chapter 12.
 *
 *	The values chosen here represent a balance between computational
 *	tractability and statistical accuracy. Industry practice typically
 *	uses 1,000-10,000 outer scenarios and 1,000-10,000 inner paths
 *	per Bauer et al. [2] and Gordy and Juneja [3].
 */
typedef enum ConfigParams
{
	/*
	 *	Number of outer scenarios.
	 *	Per Glasserman [4], Section 2.3, the standard error of a Monte
	 *	Carlo estimator decreases as 1/sqrt(N). The number of inner
	 *	risk-neutral paths in Monte Carlo mode is set with -M.
	 */
	kConfigOuterScenarios           = 256,      /*	Real-world scenarios for 1-year projection	*/

	/*
	 *	Time discretisation parameters.
	 *	Monthly time steps are standard in actuarial practice per
	 *	Hardy [5], Chapter 8. The Solvency II framework requires
	 *	a one-year risk horizon per Article 101 of [1].
	 */
	kConfigTimeStepsPerYear         = 4,        /*	Quarterly discretisation (shrunk for fast MC)	*/
	kConfigProjectionYearsOuter     = 1,        /*	1-year SCR horizon per Solvency II [1]	*/
	kConfigContractMaturityYears    = 2,        /*	GMAB maturity (shrunk for fast MC)	*/

	/*
	 *	Portfolio parameters.
	 *	A single policy cell is used for demonstration; production
	 *	systems would aggregate across thousands of cells per [2].
	 */
	kConfigNumPolicies              = 100,      /*	Policies in the model point	*/

	/*
	 *	Random number generator seed.
	 *	Fixed seed ensures reproducibility per Knuth, D.E., "The Art
	 *	of Computer Programming, Vol. 2: Seminumerical Algorithms,"
	 *	3rd ed., Addison-Wesley, 1997, Section 3.6.
	 */
	kConfigRngSeed                  = 42,

	/*
	 *	Percentile for VaR calculation.
	 *	Solvency II requires 99.5% VaR per Article 101 of [1].
	 *	Stored as basis points (9950 = 99.50%) to avoid floating
	 *	point in enum.
	 */
	kConfigVaRPercentileBps         = 9950,

	/*
	 *	Scaling factors for fixed-point representation of rates.
	 *	Using basis points (1/10000) allows integer storage of
	 *	typical financial rates.
	 */
	kConfigBasisPointScale          = 10000,

	/*
	 *	Market model parameters (in basis points).
	 *	These values are calibrated to historical equity and
	 *	interest rate data, following the methodology in
	 *	Brigo, D. and Mercurio, F., "Interest Rate Models -
	 *	Theory and Practice," 2nd ed., Springer, 2006.
	 */
	kConfigEquityDriftRealBps       = 700,      /*	7% real-world equity drift	*/
	kConfigEquityDriftRiskNeutBps   = 300,      /*	3% risk-neutral drift (= risk-free rate)	*/
	kConfigEquityVolBps             = 2000,     /*	20% equity volatility	*/
	kConfigRiskFreeRateBps          = 300,      /*	3% risk-free rate	*/

	/*
	 *	Vasicek interest rate model parameters (basis points).
	 *	Per Vasicek, O., "An Equilibrium Characterization of the
	 *	Term Structure," Journal of Financial Economics, vol. 5,
	 *	pp. 177-188, 1977.
	 */
	kConfigVasicekMeanReversionBps  = 1500,     /*	Mean reversion speed 0.15	*/
	kConfigVasicekLongTermRateBps   = 400,      /*	Long-term mean 4%	*/
	kConfigVasicekVolBps            = 100,      /*	Interest rate volatility 1%	*/

	/*
	 *	Contract parameters.
	 *	Initial premium and guarantee floor for GMAB products,
	 *	typical values per Hardy [5], Chapter 3.
	 */
	kConfigInitialPremiumUnits      = 100000,   /*	GBP 100,000 initial premium	*/
	kConfigGuaranteeFloorPct        = 100       /*	100% of premium guaranteed	*/
} ConfigParams;

/*
 *	Structure to hold a single random variate.
 *	Using double precision as recommended in Press, W.H. et al.,
 *	"Numerical Recipes in C," 3rd ed., Cambridge University Press,
 *	2007, Chapter 7.
 */
typedef struct RandomState
{
	uint64_t state[4];      /*	xoshiro256** state, per Blackman and Vigna [7]	*/
} RandomState;

/*
 *	Market state at a given time point.
 *	Represents the joint state of equity and interest rate processes.
 */
typedef struct MarketState
{
	double  equityLevel;        /*	Current equity index level	*/
	double  shortRate;          /*	Current instantaneous short rate	*/
	double  time;               /*	Current time in years	*/
} MarketState;

/*
 *	Variable annuity contract specification.
 *	Models a Guaranteed Minimum Accumulation Benefit (GMAB) as
 *	described in Hardy [5], Chapter 3, and Bauer et al. [2].
 */
typedef struct Contract
{
	double  initialPremium;     /*	Premium paid at inception	*/
	double  guaranteeFloor;     /*	Minimum guaranteed payout	*/
	double  maturityTime;       /*	Time to maturity in years	*/
	size_t  numPolicies;        /*	Number of policies in cell	*/
} Contract;

/*
 *	Model parameters structure.
 *	Consolidates all calibrated parameters for the simulation.
 */
typedef struct ModelParams
{
	/*	Equity process parameters (real-world measure P)	*/
	double  equityDriftReal;
	double  equityVol;

	/*	Equity process parameters (risk-neutral measure Q)	*/
	double  equityDriftRiskNeutral;

	/*	Vasicek short rate parameters	*/
	double  vasicekKappa;       /*	Mean reversion speed	*/
	double  vasicekTheta;       /*	Long-term mean	*/
	double  vasicekSigma;       /*	Volatility	*/

	/*	Time discretisation	*/
	double  dt;                 /*	Time step size	*/
	size_t  stepsPerYear;

	/*	Initial conditions	*/
	double  initialEquity;
	double  initialShortRate;
} ModelParams;

/*
 *	Results structure for SCR calculation.
 *	Contains the full distribution of Net Asset Value changes
 *	required for VaR estimation per Solvency II [1].
 */
typedef struct SCRResults
{
	double *    navChanges;     /*	Array of NAV changes over scenarios	*/
	size_t      numScenarios;
	double      meanNAVChange;
	double      varNAVChange;       /*	Variance of NAV changes	*/
	double      scr;                /*	Solvency Capital Requirement (99.5% VaR)	*/
	double      expectedShortfall;  /*	Conditional VaR for comparison	*/

	/*	Inner loop results (liability values)	*/
	double      initialLiabilityPerPolicy;  /*	t=0 liability from inner loop	*/
	double      initialTotalLiability;      /*	Total portfolio liability at t=0	*/
	double      initialTotalAssets;         /*	Total assets at t=0	*/
	double      initialNAV;                 /*	NAV at t=0	*/
	double      meanLiabilityT1PerPolicy;   /*	Mean liability at t=1 across scenarios	*/
	double      meanTotalLiabilityT1;       /*	Mean total liability at t=1	*/
} SCRResults;

/*
 *	Function prototypes are declared in their respective headers.
 *	This file contains only type definitions and constants.
 */

#endif /* SOLVENCY2_CONFIG_H */
