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

#pragma once

#include <stdbool.h>
#include <stdlib.h>

typedef enum
{
	kOutputVariableIndexSCR                         = 0,
	kOutputVariableIndexExpectedShortfall           = 1,
	kOutputVariableIndexInitialLiabilityPerPolicy   = 2,
	kOutputVariableIndexMeanLiabilityT1PerPolicy    = 3,
	kOutputVariableIndexLossDistribution            = 4,
	kOutputVariableIndexMax,
} OutputVariableIndex;

/**
 *	@brief	Simulation parameters consumed by the kernels. The command-line
 *		parser populates it directly, so the kernels do not depend on the
 *		command-line handling.
 */
typedef struct
{
	/*	inner risk-neutral paths per outer scenario (Monte Carlo mode, `-M`)	*/
	size_t  numberOfInnerPaths;
	/*	print extra information about the simulation (`-v`)	*/
	bool    isVerbose;
} KernelParameters;

/**
 *	@brief	UxHw-mode calculation kernel. Runs the nested simulation with one
 *		distributional inner path per outer scenario, then fills all
 *		outputs. The loss distribution output is built from the outer
 *		scenario losses with `UxHwDoubleDistFromSamples`.
 *
 *	@param	parameters		: The simulation parameters.
 *	@param	outputSelect		: Which output to compute, or `kOutputVariableIndexMax` for all.
 *	@param	outputVariables		: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Single-element array for the selected output.
 *	@return	double			: Returns the value of the selected output (or the SCR when all outputs are selected).
 */
double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Monte Carlo calculation kernel. Runs the nested simulation with
 *		`parameters->numberOfInnerPaths` explicit inner paths per outer
 *		scenario, then fills all outputs. The outer scenario losses are the
 *		Monte Carlo samples of the loss distribution and are written into
 *		`monteCarloOutputSamples`. The loss distribution output is set to
 *		their mean. When a scalar output is selected, its value is written
 *		into `monteCarloOutputSamples[0]` instead.
 *
 *	@param	parameters		: The simulation parameters.
 *	@param	outputSelect		: Which output to compute, or `kOutputVariableIndexMax` for all.
 *	@param	outputVariables		: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Array of `kConfigOuterScenarios` doubles, filled with samples.
 *	@return	double			: Returns the value of the selected output (or the SCR when all outputs are selected).
 */
double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);
