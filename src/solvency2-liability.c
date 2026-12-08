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
 *	solvency2-liability.c
 *
 *	GMAB contract set-up and the risk-neutral path simulation that the
 *	UxHw and Monte Carlo inner loops share. The inner loops themselves
 *	are in solvency2-inner-uxhw.c and solvency2-inner-monte-carlo.c.
 *
 *	References:
 *	[5] Hardy, M.R., "Investment Guarantees: Modeling and Risk Management
 *	    for Equity-Linked Life Insurance," Wiley, 2003.
 */

#include "solvency2-liability.h"
#include <math.h>
#include <uxhw.h>

/*
 *	Initialise GMAB contract with configuration values.
 */
void
liabilityInitContract(Contract * contract)
{
	/*
	 *	Initial premium from configuration.
	 *	This is the amount the policyholder paid at inception.
	 */
	contract->initialPremium = (double) kConfigInitialPremiumUnits;

	/*
	 *	Guarantee floor.
	 *	For a standard GMAB, the guarantee equals the initial
	 *	premium (100% return of premium). More aggressive products
	 *	might guarantee 105% or higher. Per Hardy [5], Section 3.2.
	 */
	contract->guaranteeFloor = contract->initialPremium
	                           * (double) kConfigGuaranteeFloorPct / 100.0;

	/*
	 *	Maturity from configuration.
	 *	Typical GMAB maturities range from 5 to 15 years.
	 */
	contract->maturityTime = (double) kConfigContractMaturityYears;

	/*
	 *	Number of policies in the model point.
	 */
	contract->numPolicies = (size_t) kConfigNumPolicies;
}

/*
 *	Intrinsic value of the GMAB when the valuation date is at or past
 *	maturity: max(guarantee - fund value, 0).
 */
double
liabilityIntrinsicValue(const Contract * contract, const MarketState * currentState)
{
	double  fundValue   = contract->initialPremium * currentState->equityLevel;
	double  intrinsic   = contract->guaranteeFloor - fundValue;

	return (intrinsic > 0.0) ? intrinsic : 0.0;
}

/*
 *	Number of time steps from the valuation date to maturity.
 *	Returns 0 when the valuation date is at or past maturity,
 *	and at least 1 otherwise.
 */
size_t
liabilityStepsToMaturity(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params)
{
	double  timeToMaturity;
	size_t  stepsToMaturity;

	timeToMaturity = contract->maturityTime - currentState->time;

	if (timeToMaturity <= 0.0)
	{
		return 0;
	}

	stepsToMaturity = (size_t) (timeToMaturity * (double) params->stepsPerYear + 0.5);

	if (stepsToMaturity == 0)
	{
		stepsToMaturity = 1;
	}

	return stepsToMaturity;
}

/*
 *	Simulate one risk-neutral path of the fund from the valuation
 *	date to maturity, using a constant short rate taken from the
 *	current state.
 *
 *	The equity increment uses UxHwDoubleGaussDist(0.0, 1.0). In
 *	UxHw mode this is a distributional value, so the result carries
 *	the full distribution over inner paths. In Monte Carlo mode the
 *	compat layer returns a single sample, so the result is one path.
 *
 *	Returns the GMAB shortfall `guaranteeFloor - terminalFundValue`
 *	and stores the discount factor to maturity in
 *	`cumulativeDiscount`.
 */
double
liabilitySimulateRiskNeutralShortfall(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              stepsToMaturity,
	double *            cumulativeDiscount)
{
	double  equityLevel;
	double  shortRate;
	double  drift;
	double  zEquity;
	double  logReturn;
	size_t  step;

	equityLevel         = currentState->equityLevel;
	shortRate           = currentState->shortRate;
	drift               = params->equityDriftRiskNeutral;
	*cumulativeDiscount = 1.0;

	for (step = 0; step < stepsToMaturity; step++)
	{
		*cumulativeDiscount *= exp(-shortRate * params->dt);

		zEquity     = UxHwDoubleGaussDist(0.0, 1.0);
		logReturn   = (drift - 0.5 * params->equityVol * params->equityVol) * params->dt
		              + params->equityVol * sqrt(params->dt) * zEquity;
		equityLevel *= exp(logReturn);
	}

	return contract->guaranteeFloor - contract->initialPremium * equityLevel;
}

/*
 *	Calculate total portfolio liability.
 *
 *	In production, this would account for:
 *	- Multiple product types (GMDB, GMWB, GMIB, etc.)
 *	- Policyholder heterogeneity (age, gender, policy size)
 *	- Mortality and lapse decrements
 *	- Fee structures
 *
 *	See Hardy [5], Chapter 7, for a complete treatment.
 */
double
liabilityTotalPortfolio(double perPolicyLiability, size_t numPolicies)
{
	return perPolicyLiability * (double) numPolicies;
}
