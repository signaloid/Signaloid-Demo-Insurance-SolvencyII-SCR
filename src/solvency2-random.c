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
 *	solvency2-random.c
 *
 *	Implementation of random number generation routines.
 *
 *	References:
 *	[7] Blackman, D. and Vigna, S., "Scrambled Linear Pseudorandom
 *	    Number Generators," ACM Transactions on Mathematical Software,
 *	    vol. 47, no. 4, Article 36, 2021.
 *	[8] Box, G.E.P. and Muller, M.E., "A Note on the Generation of
 *	    Random Normal Deviates," Annals of Mathematical Statistics,
 *	    vol. 29, no. 2, pp. 610-611, 1958.
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003.
 *	[10] Knuth, D.E., "The Art of Computer Programming, Vol. 2:
 *	     Seminumerical Algorithms," 3rd ed., Addison-Wesley, 1997.
 */

#include "solvency2-random.h"
#include <math.h>

/*
 *	Module-level state for Box-Muller caching.
 *	The Box-Muller transform produces two normal variates per
 *	invocation; we cache one for the next call per [4], Section 2.2.
 */
static double   gCachedNormal       = 0.0;
static int      gHasCachedNormal    = 0;

/*
 *	Rotate left operation for xoshiro256**.
 *	This is a standard bit manipulation primitive used in modern
 *	PRNGs, per Blackman and Vigna [7], Algorithm 1.
 */
static inline uint64_t
rotl(const uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

/*
 *	SplitMix64 for seed expansion.
 *
 *	Expands a 64-bit seed into multiple 64-bit values for
 *	initialising the xoshiro256** state. This follows the
 *	recommendation in [7], Section 4, to avoid correlations
 *	when seeding from a single value.
 *
 *	The algorithm is from Steele, G.L., Lea, D., and Flood, C.H.,
 *	"Fast Splittable Pseudorandom Number Generators," OOPSLA 2014.
 */
static uint64_t
splitmix64(uint64_t * state)
{
	uint64_t z;

	z   = (*state += 0x9e3779b97f4a7c15ULL);
	z   = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
	z   = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;

	return z ^ (z >> 31);
}

/*
 *	Initialise the xoshiro256** state from a seed.
 *
 *	Per Blackman and Vigna [7], the state should not be all zeros,
 *	and using SplitMix64 to expand the seed ensures good distribution
 *	of initial state bits.
 */
void
randomInit(RandomState * rng, uint64_t seed)
{
	uint64_t seedState;

	seedState = seed;

	/*
	 *	Expand the seed into four 64-bit state words using SplitMix64.
	 *	This ensures the initial state has good statistical properties
	 *	even from simple seeds like 0, 1, 2, etc.
	 */
	rng->state[0]   = splitmix64(&seedState);
	rng->state[1]   = splitmix64(&seedState);
	rng->state[2]   = splitmix64(&seedState);
	rng->state[3]   = splitmix64(&seedState);

	/*
	 *	Reset the Box-Muller cache when reinitialising.
	 *	This ensures reproducibility when reseeding.
	 */
	gHasCachedNormal = 0;
}

/*
 *	Generate a uniform random number using xoshiro256**.
 *
 *	The xoshiro256** generator has the following properties per [7]:
 *	- Period: 2^256 - 1
 *	- Passes BigCrush and PractRand test suites
 *	- Fast: approximately 1 cycle per byte on modern CPUs
 *
 *	The "**" variant applies a scrambler to improve output quality
 *	for the high bits, which is important when converting to
 *	floating point.
 */
double
randomUniform(RandomState * rng)
{
	uint64_t *  s;
	uint64_t    result;
	uint64_t    t;

	s = rng->state;

	/*
	 *	The xoshiro256** output function.
	 *	Multiplies state[1] * 5, rotates, and multiplies by 9.
	 *	This scrambles the bits to improve statistical quality.
	 */
	result = rotl(s[1] * 5, 7) * 9;

	/*
	 *	State update using a linear transformation.
	 *	This is the "xoshiro" part: XOR, shift, rotate operations
	 *	that advance the state while maintaining the full period.
	 */
	t = s[1] << 17;

	s[2]    ^= s[0];
	s[3]    ^= s[1];
	s[1]    ^= s[2];
	s[0]    ^= s[3];

	s[2]    ^= t;
	s[3]    = rotl(s[3], 45);

	/*
	 *	Convert to double in [0, 1).
	 *	Uses the standard technique of taking the high 53 bits
	 *	(the precision of IEEE 754 double) and dividing by 2^53.
	 *	Per Glasserman [4], Section 2.1.
	 */
	return (double) (result >> 11) * 0x1.0p-53;
}

/*
 *	Generate a standard normal variate using Box-Muller.
 *
 *	The Box-Muller transform [8] is exact (no approximation error)
 *	and produces truly independent normal variates. Given U1, U2
 *	uniform on (0, 1), the transform produces:
 *
 *	    Z1 = sqrt(-2 * ln(U1)) * cos(2 * pi * U2)
 *	    Z2 = sqrt(-2 * ln(U1)) * sin(2 * pi * U2)
 *
 *	Both Z1 and Z2 are independent N(0, 1) variates. We cache Z2
 *	for the next call to improve efficiency by 50%.
 *
 *	Alternative methods include:
 *	- Ziggurat algorithm (faster but approximate), per Marsaglia
 *	  and Tsang, "The Ziggurat Method for Generating Random
 *	  Variables," J. Stat. Software, 2000.
 *	- Inverse CDF (requires error function), per Moro, "The Full
 *	  Monte," Risk, 1995.
 *
 *	We use Box-Muller for its simplicity and exactness per
 *	Glasserman [4], Section 2.2.
 */
double
randomNormal(RandomState * rng)
{
	double  u1;
	double  u2;
	double  radius;
	double  theta;
	double  z1;
	double  z2;

	/*
	 *	Return cached value if available.
	 *	This doubles the efficiency of Box-Muller.
	 */
	if (gHasCachedNormal)
	{
		gHasCachedNormal = 0;

		return gCachedNormal;
	}

	/*
	 *	Generate two uniform variates.
	 *	We must ensure u1 > 0 to avoid log(0) = -infinity.
	 *	Using 1 - U instead of U, as recommended in [4], ensures
	 *	we never get exactly 0.
	 */
	do
	{
		u1 = randomUniform(rng);
	} while (u1 == 0.0);

	u2 = randomUniform(rng);

	/*
	 *	Apply the Box-Muller transform.
	 *	The mathematical derivation follows from the change of
	 *	variables formula and the properties of the bivariate
	 *	normal distribution, per [8] and [4].
	 */
	radius  = sqrt(-2.0 * log(u1));
	theta   = 2.0 * M_PI * u2;

	z1  = radius * cos(theta);
	z2  = radius * sin(theta);

	/*
	 *	Cache z2 for the next call.
	 */
	gCachedNormal       = z2;
	gHasCachedNormal    = 1;

	return z1;
}
