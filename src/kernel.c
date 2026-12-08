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

#include <stdio.h>
#include <math.h>
#include <uxhw.h>
#include "kernel.h"
#include "solvency2-config.h"
#include "solvency2-random.h"
#include "solvency2-market.h"
#include "solvency2-liability.h"
#include "solvency2-outer.h"
#include "solvency2-inner-uxhw.h"
#include "solvency2-inner-monte-carlo.h"
#include "common.h"

/*
 *	Inner-loop valuations in the `LiabilityValuation` form that
 *	`scrCalculate()` takes.
 */
static double
valueLiabilityUxHw(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              numInnerPaths)
{
	(void) numInnerPaths;

	return liabilityValueGMABUxHw(contract, currentState, params);
}

static double
valueLiabilityMonteCarlo(
	const Contract *    contract,
	const MarketState * currentState,
	const ModelParams * params,
	size_t              numInnerPaths)
{
	return liabilityValueGMABMonteCarlo(contract, currentState, params, numInnerPaths);
}

/*
 *	Run the nested simulation with the inner loop `valueLiability` and
 *	fill the scalar outputs. The caller fills the loss distribution
 *	output and must free `results` with `scrFreeResults()`.
 */
static void
runNestedSimulation(
	const KernelParameters *    parameters,
	LiabilityValuation          valueLiability,
	double *                    outputVariables,
	SCRResults *                results)
{
	ModelParams params;
	Contract    contract;
	RandomState rng;

	marketInitParams(&params);
	liabilityInitContract(&contract);

	/*
	 *	The outer scenarios are scalar samples from the demo's own seeded
	 *	RNG in both modes, so both modes see the same outer scenarios.
	 */
	randomInit(&rng, (uint64_t) kConfigRngSeed);

	scrCalculate(
		&contract,
		&params,
		&rng,
		(size_t) kConfigOuterScenarios,
		valueLiability,
		parameters->numberOfInnerPaths,
		results
	);

	if (parameters->isVerbose)
	{
		printf("Initial total liability: %.2f\n", results->initialTotalLiability);
		printf("Initial total assets: %.2f\n", results->initialTotalAssets);
		printf("Initial NAV: %.2f\n", results->initialNAV);
		printf("Mean total liability at t=1: %.2f\n", results->meanTotalLiabilityT1);
		printf("NAV change mean: %.2f\n", results->meanNAVChange);
		printf("NAV change std dev: %.2f\n", sqrt(results->varNAVChange));
		printf("\n");
	}

	outputVariables[kOutputVariableIndexSCR]                        = results->scr;
	outputVariables[kOutputVariableIndexExpectedShortfall]          = results->expectedShortfall;
	outputVariables[kOutputVariableIndexInitialLiabilityPerPolicy]  = results->initialLiabilityPerPolicy;
	outputVariables[kOutputVariableIndexMeanLiabilityT1PerPolicy]   = results->meanLiabilityT1PerPolicy;

	return;
}

/*
 *	Value of the selected output, or the SCR when all outputs are selected.
 */
static double
selectedOutput(size_t outputSelect, double * outputVariables)
{
	if (outputSelect == kOutputVariableIndexMax)
	{
		return outputVariables[kOutputVariableIndexSCR];
	}

	return outputVariables[outputSelect];
}

double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	SCRResults results;

	if (parameters->isVerbose)
	{
		printf("Running in UxHw mode...\n");
		printf("  Outer scenarios: %d\n", kConfigOuterScenarios);
		printf("  Inner paths: 1 (distributional)\n");
		printf("\n");
	}

	runNestedSimulation(parameters, valueLiabilityUxHw, outputVariables, &results);

	/*
	 *	The Solvency II object of interest is the loss distribution itself:
	 *	the empirical law over the outer real-world scenarios of the
	 *	per-scenario loss g(E_Q[X|S]). SCR and ES are quantile and
	 *	tail-mean functionals of it. `UxHwDoubleDistFromSamples` packs the
	 *	per-scenario losses into one distributional value, so it can be
	 *	traced and compared against the Monte Carlo loss samples.
	 */
	outputVariables[kOutputVariableIndexLossDistribution] =
		UxHwDoubleDistFromSamples(results.navChanges, results.numScenarios);

	scrFreeResults(&results);

	monteCarloOutputSamples[0] = selectedOutput(outputSelect, outputVariables);

	return monteCarloOutputSamples[0];
}

double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	SCRResults results;

	if (parameters->isVerbose)
	{
		printf("Running in Monte Carlo mode...\n");
		printf("  Outer scenarios: %d\n", kConfigOuterScenarios);
		printf("  Inner paths: %zu\n", parameters->numberOfInnerPaths);
		printf("\n");
	}

	runNestedSimulation(parameters, valueLiabilityMonteCarlo, outputVariables, &results);

	/*
	 *	The outer scenario losses are the Monte Carlo samples of the loss
	 *	distribution. The loss distribution output is their mean.
	 */
	for (size_t ii = 0; ii < results.numScenarios; ii++)
	{
		monteCarloOutputSamples[ii] = results.navChanges[ii];
	}

	outputVariables[kOutputVariableIndexLossDistribution] =
		calculateMeanAndVarianceOfDoubleSamples(results.navChanges, results.numScenarios).mean;

	scrFreeResults(&results);

	/*
	 *	A scalar output has a single Monte Carlo sample: its own value.
	 */
	if ((outputSelect != kOutputVariableIndexMax)
	    && (outputSelect != kOutputVariableIndexLossDistribution))
	{
		monteCarloOutputSamples[0] = outputVariables[outputSelect];
	}

	return selectedOutput(outputSelect, outputVariables);
}
