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
 *	solvency2_random.h
 *
 *	Random number generation for Monte Carlo simulation.
 *
 *	This module implements the xoshiro256** pseudo-random number
 *	generator and the Box-Muller transform for generating standard
 *	normal variates required in the simulation of geometric Brownian
 *	motion and Vasicek interest rate processes.
 *
 *	References:
 *	[7] Blackman, D. and Vigna, S., "Scrambled Linear Pseudorandom
 *	    Number Generators," ACM Transactions on Mathematical Software,
 *	    vol. 47, no. 4, Article 36, 2021.
 *	[8] Box, G.E.P. and Muller, M.E., "A Note on the Generation of
 *	    Random Normal Deviates," Annals of Mathematical Statistics,
 *	    vol. 29, no. 2, pp. 610-611, 1958.
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003. (Chapter 2 on random number generation)
 *	[9] L'Ecuyer, P., "Random Number Generation," in Handbook of
 *	    Computational Statistics, Springer, 2012, pp. 35-71.
 */

#ifndef SOLVENCY2_RANDOM_H
#define SOLVENCY2_RANDOM_H

#include "solvency2_config.h"

/*
 *	Initialise the random number generator state.
 *
 *	Uses the SplitMix64 algorithm to expand a single seed into
 *	the full 256-bit state required by xoshiro256**, following
 *	the recommendation in Blackman and Vigna [7], Section 4.
 *
 *	Parameters:
 *	    rng     Pointer to RandomState structure to initialise
 *	    seed    64-bit seed value
 */
void
randomInit(RandomState * rng, uint64_t seed);

/*
 *	Generate a uniform random number in [0, 1).
 *
 *	Uses the xoshiro256** algorithm which has a period of 2^256 - 1
 *	and passes all tests in the BigCrush suite per [7].
 *
 *	Parameters:
 *	    rng     Pointer to RandomState structure
 *
 *	Returns:
 *	    Uniform random variate in [0, 1)
 */
double
randomUniform(RandomState * rng);

/*
 *	Generate a standard normal random variate.
 *
 *	Implements the Box-Muller transform [8] which converts two
 *	uniform random variates U1, U2 into two independent standard
 *	normal variates via:
 *
 *	    Z1 = sqrt(-2 * ln(U1)) * cos(2 * pi * U2)
 *	    Z2 = sqrt(-2 * ln(U1)) * sin(2 * pi * U2)
 *
 *	This implementation caches the second variate for efficiency,
 *	as recommended in Glasserman [4], Section 2.2.
 *
 *	Parameters:
 *	    rng     Pointer to RandomState structure
 *
 *	Returns:
 *	    Standard normal variate N(0, 1)
 */
double
randomNormal(RandomState * rng);

#endif /* SOLVENCY2_RANDOM_H */
