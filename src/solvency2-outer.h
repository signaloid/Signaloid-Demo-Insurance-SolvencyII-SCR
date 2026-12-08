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
 *	solvency2-outer.h
 *
 *	Solvency Capital Requirement (SCR) calculation.
 *
 *	This module implements the OUTER LOOP of the nested stochastic
 *	simulation, which projects the balance sheet one year forward
 *	under real-world scenarios to determine the distribution of
 *	Net Asset Value (NAV) changes.
 *
 *	The SCR is defined in Solvency II [1] as the 99.5% Value-at-Risk
 *	of the Basic Own Funds over a one-year period:
 *
 *	    SCR = VaR_{99.5%}(BOF_0 - BOF_1)
 *
 *	Where:
 *	- BOF_0 is the current Basic Own Funds (Assets - Liabilities)
 *	- BOF_1 is the Basic Own Funds at the one-year horizon
 *	- VaR_{99.5%} is the 99.5th percentile (1-in-200 year loss)
 *
 *	The nested structure arises because:
 *	1. We simulate N_outer scenarios for real-world evolution
 *	2. At each scenario, we must revalue liabilities using N_inner
 *	   risk-neutral simulations
 *
 *	This creates N_outer * N_inner total paths, which is the
 *	computational bottleneck addressed by Signaloid's technology.
 *
 *	References:
 *	[1] European Commission, "Directive 2009/138/EC (Solvency II),"
 *	    Official Journal of the European Union, 2009.
 *	[2] Bauer, D., Bergmann, D., and Reuss, A., "Solvency II and Nested
 *	    Simulations - a Least-Squares Monte Carlo Approach," Insurance:
 *	    Mathematics and Economics, vol. 46, pp. 343-352, 2010.
 *	[3] Gordy, M.B. and Juneja, S., "Nested Simulation in Portfolio Risk
 *	    Measurement," Management Science, vol. 56, no. 10, pp. 1833-1848,
 *	    2010.
 *	[19] McNeil, A.J., Frey, R., and Embrechts, P., "Quantitative Risk
 *	     Management: Concepts, Techniques and Tools," Princeton
 *	     University Press, 2005. (Chapter 2 on risk measures)
 *	[20] Artzner, P., Delbaen, F., Eber, J.M., and Heath, D., "Coherent
 *	     Measures of Risk," Mathematical Finance, vol. 9, no. 3,
 *	     pp. 203-228, 1999.
 */

#ifndef SOLVENCY2_SCR_H
#define SOLVENCY2_SCR_H

#include "solvency2-config.h"
#include "solvency2-random.h"
#include "solvency2-market.h"
#include "solvency2-liability.h"

/*
 *	Inner-loop liability valuation: the fair value per policy of the
 *	GMAB at the valuation date of `currentState`. The UxHw and Monte
 *	Carlo kernels each pass their own. `numInnerPaths` is the number of
 *	Monte Carlo inner paths; the UxHw valuation does not use it.
 */
typedef double (* LiabilityValuation)(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              numInnerPaths);

/*
 *	Allocate memory for SCR results structure.
 *
 *	Creates storage for the NAV change distribution across all
 *	outer scenarios. Memory must be freed with scrFreeResults().
 *
 *	Parameters:
 *	    results         Pointer to SCRResults structure
 *	    numScenarios    Number of outer scenarios
 *
 *	Exits via fatal() on allocation failure.
 */
void
scrAllocResults(SCRResults * results, size_t numScenarios);

/*
 *	Free memory allocated for SCR results.
 *
 *	Parameters:
 *	    results    Pointer to SCRResults structure to free
 */
void
scrFreeResults(SCRResults * results);

/*
 *	Calculate the initial balance sheet.
 *
 *	Computes the Net Asset Value at time zero:
 *	    NAV_0 = Assets_0 - Liabilities_0
 *
 *	Assets are assumed to equal the total premiums collected.
 *	Liabilities are valued with the inner loop `valueLiability` at time zero.
 *
 *	Stores detailed breakdown in results structure:
 *	- initialLiabilityPerPolicy
 *	- initialTotalLiability
 *	- initialTotalAssets
 *	- initialNAV
 *
 *	Parameters:
 *	    contract        Contract specification
 *	    params          Model parameters
 *	    valueLiability    Inner-loop liability valuation of the selected mode
 *	    numInnerPaths     Number of inner paths in Monte Carlo mode
 *	    results           Output: stores initial balance sheet values
 */
void
scrInitialNAV(
	const Contract *    contract,
	const ModelParams * params,
	LiabilityValuation  valueLiability,
	size_t              numInnerPaths,
	SCRResults *        results);

/*
 *	Run the full nested stochastic simulation for SCR.
 *
 *	This is the main computational routine that implements the
 *	"stochastic-on-stochastic" approach mandated by Solvency II.
 *
 *	The outer loop is the same in both modes. The inner loop is:
 *	- Monte Carlo mode: numInnerPaths explicit risk-neutral paths
 *	- UxHw mode: one distributional risk-neutral path
 *
 *	Algorithm:
 *	1. Calculate initial NAV at t=0
 *	2. For each outer scenario i = 1, ..., N_outer:
 *	    a. Project market state 1 year under P measure
 *	    b. Value liabilities at t=1 using the inner loop
 *	    c. Calculate NAV at t=1: Assets_1 - Liabilities_1
 *	    d. Record NAV change: NAV_0 - NAV_1
 *	3. Sort NAV changes to build empirical distribution
 *	4. Extract 99.5th percentile as SCR
 *
 *	Total computational complexity:
 *	    O(N_outer * [T_outer/dt + N_inner * T_remaining/dt])
 *
 *	For typical values (N_outer=1000, N_inner=1000, T=10 years,
 *	monthly steps), this is approximately 10^9 operations.
 *
 *	Parameters:
 *	    contract            Contract specification
 *	    params              Model parameters
 *	    rng                 Random number generator for the outer scenarios
 *	    numOuterScenarios   Number of outer scenarios to simulate
 *	    valueLiability      Inner-loop liability valuation of the selected mode
 *	    numInnerPaths       Number of inner paths in Monte Carlo mode
 *	    results             Output: SCR results structure
 */
void
scrCalculate(
	const Contract *    contract,
	const ModelParams * params,
	RandomState *       rng,
	size_t              numOuterScenarios,
	LiabilityValuation  valueLiability,
	size_t              numInnerPaths,
	SCRResults *        results);

/*
 *	Extract Value-at-Risk from the NAV change distribution.
 *
 *	VaR is the alpha-quantile of the loss distribution. For
 *	Solvency II, alpha = 99.5%, meaning we find the loss level
 *	that is exceeded only 0.5% of the time (1-in-200 years).
 *
 *	The empirical VaR is computed by sorting the NAV changes
 *	and taking the appropriate order statistic. For N scenarios,
 *	the (1-alpha) quantile corresponds to position N*(1-alpha).
 *
 *	Per McNeil et al. [19], Chapter 2, VaR has limitations as a
 *	risk measure (not subadditive), but it remains the regulatory
 *	standard under Solvency II [1].
 *
 *	Parameters:
 *	    results         SCR results with NAV change distribution
 *	    confidenceLevel Confidence level (e.g., 0.995 for 99.5%)
 *
 *	Returns:
 *	    Value-at-Risk at the specified confidence level
 */
double
scrExtractVaR(SCRResults * results, double confidenceLevel);

/*
 *	Calculate Expected Shortfall (Conditional VaR).
 *
 *	Expected Shortfall (ES), also known as Conditional VaR or
 *	Average VaR, is the expected loss given that VaR is exceeded:
 *
 *	    ES_alpha = E[L | L > VaR_alpha]
 *
 *	ES is a coherent risk measure per Artzner et al. [20], unlike
 *	VaR. It is used in Basel III/IV for banking regulation and may
 *	be adopted in future Solvency II revisions.
 *
 *	Parameters:
 *	    results         SCR results with NAV change distribution
 *	    confidenceLevel Confidence level
 *
 *	Returns:
 *	    Expected Shortfall at the specified confidence level
 */
double
scrExpectedShortfall(SCRResults * results, double confidenceLevel);

#endif /* SOLVENCY2_SCR_H */
