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
 *	solvency2-inner-uxhw.h
 *
 *	UxHw inner loop of the nested stochastic simulation: GMAB
 *	liability valuation with one distributional risk-neutral path.
 */

#ifndef SOLVENCY2_UXHW_H
#define SOLVENCY2_UXHW_H

#include "solvency2-liability.h"

/*
 *	Value a GMAB liability in UxHw mode.
 *
 *	This is the INNER LOOP of the nested stochastic simulation.
 *	A single distributional risk-neutral path replaces the inner
 *	Monte Carlo loop:
 *	1. Simulate the equity path under Q with UxHwDoubleGaussDist
 *	2. Compute the payoff max(G - S_T, 0) with the UxHw mixture
 *	3. Discount the payoff to the valuation date
 *	4. Return the mean of the payoff distribution
 *
 *	Parameters:
 *	    contract        Contract specification
 *	    currentState    Current market state (equity level, rate)
 *	    params          Model parameters
 *
 *	Returns:
 *	    Fair value of GMAB liability per policy
 */
double
liabilityValueGMABUxHw(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params);

#endif /* SOLVENCY2_UXHW_H */
