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
 *	main.c
 *
 *	Entry point for Solvency II nested stochastic simulation.
 *
 *	This program demonstrates the computational challenge of
 *	calculating the Solvency Capital Requirement (SCR) for a
 *	portfolio of variable annuities with Guaranteed Minimum
 *	Accumulation Benefits (GMAB).
 *
 *	Supports two execution modes:
 *	- UxHw: one distributional inner path per outer scenario
 *	- Monte Carlo (-M flag): explicit inner paths per outer scenario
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
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stdbool.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"
#include "common.h"

int
main(int argc, char *  argv[])
{
	CommandLineArguments        arguments;
	double *                    monteCarloOutputSamples = NULL;
	clock_t                     start = 0;
	clock_t                     end;
	clock_t                     cpuTimeInClockTicks = 0;
	double                      outputVariables[kOutputVariableIndexMax] = { 0 };
	const char *                applicationDescription = "Solvency II SCR";
	const char *                outputVariableNames[kOutputVariableIndexMax] = {
		[kOutputVariableIndexSCR]                       = "SCR (99.5% VaR)",
		[kOutputVariableIndexExpectedShortfall]         = "Expected Shortfall",
		[kOutputVariableIndexInitialLiabilityPerPolicy] = "Initial Liability (per policy)",
		[kOutputVariableIndexMeanLiabilityT1PerPolicy]  = "Mean Liability at t=1 (per policy)",
		[kOutputVariableIndexLossDistribution]          = "Loss Distribution (NAV change)",
	};
	kOutputVariableTypeIndex    outputVariableTypes[kOutputVariableIndexMax] = {
		[kOutputVariableIndexSCR]                       = kOutputVariableTypeScalar,
		[kOutputVariableIndexExpectedShortfall]         = kOutputVariableTypeScalar,
		[kOutputVariableIndexInitialLiabilityPerPolicy] = kOutputVariableTypeScalar,
		[kOutputVariableIndexMeanLiabilityT1PerPolicy]  = kOutputVariableTypeScalar,
		[kOutputVariableIndexLossDistribution]          = kOutputVariableTypeDistribution,
	};

	/*
	 *	Get command-line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments))
	{
		return kCommonConstantReturnTypeError;
	}

	/*
	 *	In Monte Carlo mode, `numberOfMonteCarloIterations` is the number of
	 *	outer scenarios, which hold the samples of the loss distribution.
	 */
	monteCarloOutputSamples =
		(double *) checkedMalloc(
			arguments.common.numberOfMonteCarloIterations * sizeof(double),
			__FILE__,
			__LINE__
		);

	const bool isScalarOutputSelected = isSelectedOutputScalar(&arguments.common, outputVariableTypes, kOutputVariableIndexMax);

	/*
	 *	Start timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			outputVariables,
			monteCarloOutputSamples
		);
	}
	else
	{
		calculateOutputUxHw(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			outputVariables,
			monteCarloOutputSamples
		);
	}

	/*
	 *	Stop timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end                 = clock();
		cpuTimeInClockTicks = end - start;
	}

	/*
	 *	Print json outputs if in JSON output mode.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutput(
			&arguments.common,
			monteCarloOutputSamples,
			outputVariables,
			outputVariableNames,
			kOutputVariableIndexMax,
			applicationDescription,
			outputVariableTypes
		);
	}
	else
	{
		printHumanConsumableOutput(
			&arguments.common,
			kOutputVariableIndexMax,
			outputVariables,
			outputVariableNames,
			outputVariableNames,
			monteCarloOutputSamples,
			outputVariableTypes
		);
	}

	/*
	 *	Print timing result.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %" SignaloidParticleModifier "lf seconds\n", ((double) cpuTimeInClockTicks) / CLOCKS_PER_SEC);
	}

	/*
	 *	Write output data.
	 */
	if (arguments.common.isWriteToFileEnabled)
	{
		if (writeOutputDoubleDistributionsToCSV(
				arguments.common.outputFilePath,
				outputVariables,
				outputVariableNames,
				kOutputVariableIndexMax
		))
		{
			free(monteCarloOutputSamples);

			return kCommonConstantReturnTypeError;
		}
	}

	/*
	 *	Save Monte carlo outputs in an output file.
	 *	Free dynamically-allocated memory.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			((uint64_t) cpuTimeInClockTicks) * 1000000 / CLOCKS_PER_SEC,
			isScalarOutputSelected ? 1 : arguments.common.numberOfMonteCarloIterations
		);
	}
	free(monteCarloOutputSamples);

	return 0;
}
