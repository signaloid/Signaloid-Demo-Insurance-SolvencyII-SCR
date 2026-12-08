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
 *	solvency2-inner-uxhw.c
 *
 *	UxHw inner loop of the nested stochastic simulation.
 *
 *	References:
 *	[5] Hardy, M.R., "Investment Guarantees: Modeling and Risk Management
 *	    for Equity-Linked Life Insurance," Wiley, 2003.
 */

#include <float.h>
#include <uxhw.h>
#include "solvency2-inner-uxhw.h"

/*
 *	Value GMAB liability (INNER LOOP), UxHw mode.
 *
 *	A single distributional path replaces the inner Monte Carlo
 *	loop. The payoff max(guarantee - fund, 0) is formed with the
 *	UxHw support and mixture functions so that the distribution is
 *	handled correctly through the max() nonlinearity. The expected
 *	value (first moment) of the discounted payoff is returned as a
 *	scalar to the outer loop.
 */
double
liabilityValueGMABUxHw(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params)
{
	size_t  stepsToMaturity;
	double  cumulativeDiscount;
	double  difference;
	double  truncated;
	double  strikeFraction;
	double  payoff;

	stepsToMaturity = liabilityStepsToMaturity(contract, currentState, params);

	if (stepsToMaturity == 0)
	{
		return liabilityIntrinsicValue(contract, currentState);
	}

	difference = liabilitySimulateRiskNeutralShortfall(
		contract, currentState, params,
		stepsToMaturity, &cumulativeDiscount
	);
	truncated       = UxHwDoubleLimitDistributionSupport(difference, 0.0, DBL_MAX);
	strikeFraction  = UxHwDoubleProbabilityGT(difference, 0.0);
	payoff          = UxHwDoubleMixture(truncated, 0.0, strikeFraction);

	return UxHwDoubleNthMoment(cumulativeDiscount * payoff, 1);
}
