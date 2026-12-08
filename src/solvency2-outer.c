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
 *	solvency2-outer.c
 *
 *	Implementation of Solvency Capital Requirement calculation.
 *
 *	This file contains the OUTER LOOP of the nested stochastic
 *	simulation and the VaR extraction routines.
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
 *	     University Press, 2005.
 */

#include "solvency2-outer.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "common.h"

/*
 *	Comparison function for qsort.
 *	Sorts doubles in ascending order for VaR extraction.
 */
static int
compareDoubles(const void * a, const void * b)
{
	double  da;
	double  db;

	da  = *(const double *) a;
	db  = *(const double *) b;

	if (da < db)
	{
		return -1;
	}

	if (da > db)
	{
		return 1;
	}

	return 0;
}

/*
 *	Allocate memory for SCR results.
 */
void
scrAllocResults(SCRResults * results, size_t numScenarios)
{
	results->navChanges = (double *) checkedMalloc(numScenarios * sizeof(double), __FILE__, __LINE__);

	results->numScenarios       = numScenarios;
	results->meanNAVChange      = 0.0;
	results->varNAVChange       = 0.0;
	results->scr                = 0.0;
	results->expectedShortfall  = 0.0;
}

/*
 *	Free SCR results memory.
 */
void
scrFreeResults(SCRResults * results)
{
	if (results->navChanges != NULL)
	{
		free(results->navChanges);
		results->navChanges = NULL;
	}
	results->numScenarios = 0;
}

/*
 *	Calculate initial balance sheet value.
 *
 *	At time zero, we have:
 *	- Assets = Total premiums collected
 *	- Liabilities = Fair value of GMAB guarantees
 *	- NAV = Assets - Liabilities (Basic Own Funds)
 *
 *	The initial liability valuation uses the inner loop `valueLiability`
 *	at t=0 with full maturity.
 */
void
scrInitialNAV(
	const Contract *    contract,
	const ModelParams * params,
	LiabilityValuation  valueLiability,
	size_t              numInnerPaths,
	SCRResults *        results)
{
	MarketState initialState;
	double      perPolicyLiability;
	double      totalLiability;
	double      totalAssets;
	double      initialNAV;

	/*
	 *	Initialise market at t=0.
	 */
	marketInitState(&initialState, params);

	/*
	 *	Value liability with the inner loop of the selected mode.
	 *	At t=0, the full maturity remains.
	 */
	perPolicyLiability = valueLiability(
		contract, &initialState, params,
		numInnerPaths
	);

	totalLiability = liabilityTotalPortfolio(
		perPolicyLiability,
		contract->numPolicies
	);

	/*
	 *	Assets equal total premiums (assuming premiums invested in
	 *	the equity fund with no fees for simplicity).
	 */
	totalAssets = contract->initialPremium * (double) contract->numPolicies;

	/*
	 *	NAV = Assets - Liabilities
	 *	This is the Basic Own Funds at t=0.
	 */
	initialNAV = totalAssets - totalLiability;

	/*
	 *	Store detailed breakdown in results.
	 */
	results->initialLiabilityPerPolicy  = perPolicyLiability;
	results->initialTotalLiability      = totalLiability;
	results->initialTotalAssets         = totalAssets;
	results->initialNAV                 = initialNAV;
}

/*
 *	Main SCR calculation using nested stochastic simulation.
 *
 *	This implements the complete "stochastic-on-stochastic"
 *	methodology required by Solvency II [1] Article 101.
 *
 *	The outer loop is the same in both modes. Only the inner
 *	liability valuation, `valueLiability`, differs.
 */
void
scrCalculate(
	const Contract *    contract,
	const ModelParams * params,
	RandomState *       rng,
	size_t              numOuterScenarios,
	LiabilityValuation  valueLiability,
	size_t              numInnerPaths,
	SCRResults *        results)
{
	double  sumNAVChanges;
	double  sumSquaredNAVChanges;
	double  sumLiabilitiesT1;
	size_t  stepsOneYear;
	size_t  scenario;

	/*
	 *	Allocate results array.
	 */
	scrAllocResults(results, numOuterScenarios);

	/*
	 *	Calculate initial balance sheet.
	 *	This is the reference point for measuring NAV changes.
	 */
	scrInitialNAV(contract, params, valueLiability, numInnerPaths, results);

	/*
	 *	Number of time steps for one-year projection.
	 */
	stepsOneYear = (size_t) kConfigProjectionYearsOuter * params->stepsPerYear;

	sumNAVChanges           = 0.0;
	sumSquaredNAVChanges    = 0.0;
	sumLiabilitiesT1        = 0.0;

	/*
	 *	==========================================================
	 *	MONTE CARLO ITERATION: Outer loop for real-world scenarios
	 *
	 *	This is the OUTER LOOP of the nested stochastic simulation.
	 *	Each iteration projects the economy one year forward under
	 *	the real-world measure P, then revalues liabilities using
	 *	the inner Monte Carlo loop.
	 *
	 *	Total outer loop iterations: N_outer (typically 1000-10000)
	 *	Each iteration contains N_inner inner loop iterations.
	 *
	 *	Reference: Bauer et al. [2], Section 2.
	 *	==========================================================
	 */
	for (scenario = 0; scenario < numOuterScenarios; scenario++)
	{
		MarketState scenarioState;
		double      projectedEquity;
		double      scenarioAssets;
		double      perPolicyLiability;
		double      scenarioLiability;
		double      scenarioNAV;
		double      navChange;

		/*
		 *	Initialise scenario at t=0.
		 */
		marketInitState(&scenarioState, params);

		/*
		 *	Project market one year forward under P measure.
		 *	This gives us the real-world distribution of market
		 *	states at the one-year SCR horizon.
		 */
		(void) marketProject(
			&scenarioState, params, rng,
			stepsOneYear, kMeasureRealWorld
		);

		/*
		 *	Calculate asset value at t=1.
		 *	Assets grow with the equity return (ignoring fees).
		 */
		projectedEquity = scenarioState.equityLevel;
		scenarioAssets  = contract->initialPremium
		                  * (double) contract->numPolicies
		                  * projectedEquity;

		/*
		 *	=======================================================
		 *	NESTED INNER LOOP: Liability valuation at t=1
		 *
		 *	At this point in the outer loop, we call the inner
		 *	loop to value liabilities under the risk-neutral
		 *	measure. This is where the nested structure arises.
		 *
		 *	valueLiability() is the inner loop of the selected
		 *	mode (UxHw or Monte Carlo).
		 *	=======================================================
		 */
		perPolicyLiability = valueLiability(
			contract, &scenarioState, params,
			numInnerPaths
		);

		scenarioLiability = liabilityTotalPortfolio(
			perPolicyLiability,
			contract->numPolicies
		);

		/*
		 *	Calculate NAV at t=1.
		 */
		scenarioNAV = scenarioAssets - scenarioLiability;

		/*
		 *	Calculate NAV change (loss is positive).
		 *	The SCR is based on the distribution of this quantity.
		 *	We use (initial - final) so that losses are positive,
		 *	which is the convention for VaR calculation.
		 */
		navChange = results->initialNAV - scenarioNAV;

		/*
		 *	Store result.
		 */
		results->navChanges[scenario] = navChange;

		/*
		 *	Accumulate statistics.
		 */
		sumNAVChanges           += navChange;
		sumSquaredNAVChanges    += navChange * navChange;
		sumLiabilitiesT1        += perPolicyLiability;
	}

	/*
	 *	==========================================================
	 *	END OUTER LOOP
	 *	==========================================================
	 */

	/*
	 *	Calculate summary statistics.
	 */
	results->meanNAVChange  = sumNAVChanges / (double) results->numScenarios;
	results->varNAVChange   = sumSquaredNAVChanges / (double) results->numScenarios
	                          - results->meanNAVChange * results->meanNAVChange;

	/*
	 *	Calculate mean liability at t=1.
	 */
	results->meanLiabilityT1PerPolicy   = sumLiabilitiesT1 / (double) results->numScenarios;
	results->meanTotalLiabilityT1       = results->meanLiabilityT1PerPolicy * (double) contract->numPolicies;

	/*
	 *	Extract VaR (SCR) at 99.5% confidence.
	 *
	 *	Both UxHw and Monte Carlo modes use the same approach:
	 *	- Run the outer scenarios (scalar values from custom RNG)
	 *	- Each scenario produces a scalar NAV change (inner loop returns mean)
	 *	- Sort the scalar NAV changes and extract empirical quantile
	 *
	 *	The only difference is HOW the NAV changes are computed:
	 *	- Monte Carlo mode: Inner loop uses explicit Monte Carlo paths
	 *	- UxHw mode: Inner loop uses one distributional path
	 */
	results->scr = scrExtractVaR(
		results,
		(double) kConfigVaRPercentileBps / (double) kConfigBasisPointScale
	);

	/*
	 *	Calculate Expected Shortfall for comparison.
	 */
	results->expectedShortfall = scrExpectedShortfall(
		results,
		(double) kConfigVaRPercentileBps / (double) kConfigBasisPointScale
	);
}

/*
 *	Extract Value-at-Risk from the empirical distribution.
 *
 *	VaR at confidence level alpha is the smallest value v such that:
 *	    P(L <= v) >= alpha
 *
 *	For the empirical distribution with N scenarios, this corresponds
 *	to the ceiling(N * alpha)-th order statistic.
 *
 *	Per McNeil et al. [19], Section 2.2.2, the empirical VaR is a
 *	consistent estimator of the true VaR as N -> infinity.
 */
double
scrExtractVaR(SCRResults * results, double confidenceLevel)
{
	double *    sortedChanges;
	size_t      varIndex;
	double      var;

	/*
	 *	Create a sorted copy of the NAV changes.
	 *	We sort in ascending order, so the 99.5th percentile is
	 *	near the end of the sorted array.
	 */
	sortedChanges = (double *) checkedMalloc(results->numScenarios * sizeof(double), __FILE__, __LINE__);

	memcpy(
		sortedChanges, results->navChanges,
		results->numScenarios * sizeof(double)
	);

	/*
	 *	Sort using quicksort.
	 *	The C standard library qsort has average complexity O(N log N).
	 */
	qsort(sortedChanges, results->numScenarios, sizeof(double), compareDoubles);

	/*
	 *	Find the index corresponding to the confidence level.
	 *
	 *	For 99.5% VaR with 1000 scenarios:
	 *	    index = ceil(1000 * 0.995) - 1 = 995 - 1 = 994
	 *
	 *	This is the 995th largest loss (0-indexed as 994).
	 */
	varIndex = (size_t) ceil((double) results->numScenarios * confidenceLevel) - 1;

	if (varIndex >= results->numScenarios)
	{
		varIndex = results->numScenarios - 1;
	}

	var = sortedChanges[varIndex];

	free(sortedChanges);

	return var;
}

/*
 *	Calculate Expected Shortfall (Conditional VaR).
 *
 *	ES is the average of all losses exceeding VaR:
 *
 *	    ES = (1 / (1-alpha)) * integral_alpha^1 VaR_u du
 *
 *	For the empirical distribution, this is:
 *
 *	    ES = mean of all losses >= VaR
 *
 *	Per Artzner et al. [20], ES is a coherent risk measure, meaning
 *	it satisfies subadditivity (unlike VaR). This makes it more
 *	suitable for risk aggregation.
 */
double
scrExpectedShortfall(SCRResults * results, double confidenceLevel)
{
	double *    sortedChanges;
	size_t      varIndex;
	size_t      numTailScenarios;
	double      sumTailLosses;
	double      es;
	size_t      i;

	/*
	 *	Sort the NAV changes.
	 */
	sortedChanges = (double *) checkedMalloc(results->numScenarios * sizeof(double), __FILE__, __LINE__);

	memcpy(
		sortedChanges, results->navChanges,
		results->numScenarios * sizeof(double)
	);
	qsort(sortedChanges, results->numScenarios, sizeof(double), compareDoubles);

	/*
	 *	Find the VaR index.
	 */
	varIndex = (size_t) ceil((double) results->numScenarios * confidenceLevel) - 1;

	if (varIndex >= results->numScenarios)
	{
		varIndex = results->numScenarios - 1;
	}

	/*
	 *	Average all losses from VaR index to the end.
	 */
	numTailScenarios    = results->numScenarios - varIndex;
	sumTailLosses       = 0.0;

	for (i = varIndex; i < results->numScenarios; i++)
	{
		sumTailLosses += sortedChanges[i];
	}

	es = sumTailLosses / (double) numTailScenarios;

	free(sortedChanges);

	return es;
}
