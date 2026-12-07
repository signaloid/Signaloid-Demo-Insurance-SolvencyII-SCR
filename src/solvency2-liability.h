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
 *	solvency2-liability.h
 *
 *	Liability valuation for variable annuities with guarantees.
 *
 *	This module holds the parts of the inner loop of the nested
 *	stochastic simulation that the UxHw and Monte Carlo modes share:
 *	the contract set-up and the risk-neutral path simulation for
 *	Guaranteed Minimum Accumulation Benefits (GMAB). The mode-specific
 *	valuations are in solvency2-inner-uxhw.h and solvency2-inner-monte-carlo.h.
 *
 *	A GMAB guarantees that the policyholder receives at least their
 *	initial premium at maturity, regardless of fund performance.
 *	The liability to the insurer is the expected shortfall between
 *	the guarantee and the fund value, discounted to present value.
 *
 *	Mathematically, the liability at time t is:
 *
 *	    L(t) = E^Q[ D(t,T) * max(G - S_T, 0) | F_t ]
 *
 *	Where:
 *	- E^Q denotes expectation under risk-neutral measure
 *	- D(t,T) is the discount factor from t to maturity T
 *	- G is the guarantee amount
 *	- S_T is the fund value at maturity
 *	- F_t is the information available at time t
 *
 *	This is equivalent to pricing a European put option on the
 *	fund with strike equal to the guarantee.
 *
 *	References:
 *	[5] Hardy, M.R., "Investment Guarantees: Modeling and Risk Management
 *	    for Equity-Linked Life Insurance," Wiley, 2003.
 *	[16] Boyle, P.P. and Hardy, M.R., "Guaranteed Annuity Options,"
 *	     ASTIN Bulletin, vol. 33, no. 2, pp. 125-152, 2003.
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003. (Chapter 4 on option pricing)
 *	[2] Bauer, D., Bergmann, D., and Reuss, A., "Solvency II and Nested
 *	    Simulations - a Least-Squares Monte Carlo Approach," Insurance:
 *	    Mathematics and Economics, vol. 46, pp. 343-352, 2010.
 *	[17] Milevsky, M.A. and Posner, S.E., "The Titanic Option: Valuation
 *	     of the Guaranteed Minimum Death Benefit in Variable Annuities
 *	     and Mutual Funds," Journal of Risk and Insurance, vol. 68,
 *	     no. 1, pp. 93-128, 2001.
 */

#ifndef SOLVENCY2_LIABILITY_H
#define SOLVENCY2_LIABILITY_H

#include "solvency2-config.h"
#include "solvency2-market.h"

/*
 *	Initialise a GMAB contract with default parameters.
 *
 *	Sets up a standard GMAB contract where the guarantee equals
 *	the initial premium (100% return of premium). This is the
 *	most common GMAB structure per Hardy [5], Chapter 3.
 *
 *	Parameters:
 *	    contract    Pointer to Contract structure to initialise
 */
void
liabilityInitContract(Contract * contract);

/*
 *	Intrinsic value of the GMAB, max(G - fund value, 0), for a
 *	valuation date at or past maturity.
 *
 *	Parameters:
 *	    contract        Contract specification
 *	    currentState    Current market state (equity level)
 *
 *	Returns:
 *	    Intrinsic value per policy
 */
double
liabilityIntrinsicValue(const Contract * contract, const MarketState * currentState);

/*
 *	Number of time steps from the valuation date to maturity.
 *
 *	Parameters:
 *	    contract        Contract specification
 *	    currentState    Current market state (valuation time)
 *	    params          Model parameters (steps per year)
 *
 *	Returns:
 *	    0 when the valuation date is at or past maturity, and at
 *	    least 1 otherwise
 */
size_t
liabilityStepsToMaturity(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params);

/*
 *	Simulate one risk-neutral path of the fund from the valuation
 *	date to maturity, with a constant short rate taken from the
 *	current state.
 *
 *	The equity increment uses UxHwDoubleGaussDist(0.0, 1.0). In UxHw
 *	mode this is a distributional value, so the result carries the
 *	full distribution over inner paths. In Monte Carlo mode the
 *	compatibility layer returns a single sample, so the result is
 *	one path.
 *
 *	Parameters:
 *	    contract            Contract specification
 *	    currentState        Current market state (equity level, rate)
 *	    params              Model parameters
 *	    stepsToMaturity     Number of time steps to maturity (> 0)
 *	    cumulativeDiscount  Output: discount factor to maturity
 *
 *	Returns:
 *	    The GMAB shortfall `guaranteeFloor - terminalFundValue`
 */
double
liabilitySimulateRiskNeutralShortfall(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              stepsToMaturity,
	double *            cumulativeDiscount);

/*
 *	Calculate total portfolio liability.
 *
 *	Multiplies the per-policy liability by the number of policies
 *	in the portfolio. In a more sophisticated model, this would
 *	account for policyholder heterogeneity, mortality, lapses, etc.
 *
 *	Parameters:
 *	    perPolicyLiability    Liability value per policy
 *	    numPolicies           Number of policies in portfolio
 *
 *	Returns:
 *	    Total portfolio liability
 */
double
liabilityTotalPortfolio(double perPolicyLiability, size_t numPolicies);

#endif /* SOLVENCY2_LIABILITY_H */
