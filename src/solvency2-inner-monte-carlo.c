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
 *	solvency2-inner-monte-carlo.c
 *
 *	Monte Carlo inner loop of the nested stochastic simulation.
 *
 *	References:
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003.
 */

#include <math.h>
#include "solvency2-inner-monte-carlo.h"

/*
 *	Value GMAB liability (INNER LOOP), Monte Carlo mode.
 *
 *	Runs `numInnerPaths` independent risk-neutral paths and returns
 *	the sample mean of the discounted payoff max(guarantee - fund, 0).
 *
 *	Variance reduction techniques could be applied (but are not implemented):
 *	- Antithetic variates: Glasserman [4], Section 4.2
 *	- Control variates: Glasserman [4], Section 4.1
 *	- Importance sampling: Glasserman [4], Chapter 5
 */
double
liabilityValueGMABMonteCarlo(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              numInnerPaths)
{
	size_t  stepsToMaturity;
	size_t  path;
	double  liabilityValue;

	stepsToMaturity = liabilityStepsToMaturity(contract, currentState, params);

	if (stepsToMaturity == 0)
	{
		return liabilityIntrinsicValue(contract, currentState);
	}

	liabilityValue = 0.0;

	for (path = 0; path < numInnerPaths; path++)
	{
		double  cumulativeDiscount;
		double  difference;

		difference = liabilitySimulateRiskNeutralShortfall(
			contract, currentState, params,
			stepsToMaturity, &cumulativeDiscount
		);
		liabilityValue += cumulativeDiscount * fmax(difference, 0.0);
	}

	return liabilityValue / (double) numInnerPaths;
}
