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
 *	solvency2_market.c
 *
 *	Implementation of market dynamics simulation.
 *
 *	References:
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003.
 *	[11] Black, F. and Scholes, M., "The Pricing of Options and
 *	     Corporate Liabilities," Journal of Political Economy,
 *	     vol. 81, no. 3, pp. 637-654, 1973.
 *	[12] Vasicek, O., "An Equilibrium Characterization of the Term
 *	     Structure," Journal of Financial Economics, vol. 5,
 *	     pp. 177-188, 1977.
 *	[13] Brigo, D. and Mercurio, F., "Interest Rate Models - Theory
 *	     and Practice," 2nd ed., Springer, 2006.
 */

#include "solvency2_market.h"
#include <math.h>

/*
 *	Helper function to convert basis points to decimal.
 *
 *	Financial convention represents rates in basis points (bps)
 *	where 100 bps = 1% = 0.01. This is standard market practice
 *	per Hull, J.C., "Options, Futures, and Other Derivatives,"
 *	10th ed., Pearson, 2017.
 */
static inline double
bpsToDecimal(int bps)
{
	return (double) bps / (double) kConfigBasisPointScale;
}

/*
 *	Initialise model parameters from configuration enum.
 *
 *	Converts all integer basis point values to floating-point
 *	for use in the simulation. This separation of configuration
 *	from computation follows software engineering best practices
 *	per McConnell, "Code Complete," 2nd ed., 2004.
 */
void
marketInitParams(ModelParams * params)
{
	/*
	 *	Equity process parameters.
	 *
	 *	The drift under the real-world measure P reflects the
	 *	expected return on equities, historically around 7-10%
	 *	per Siegel, J.J., "Stocks for the Long Run," 5th ed.,
	 *	McGraw-Hill, 2014.
	 *
	 *	Under the risk-neutral measure Q, the drift equals the
	 *	risk-free rate by the fundamental theorem of asset
	 *	pricing [14, 15].
	 */
	params->equityDriftReal         = bpsToDecimal(kConfigEquityDriftRealBps);
	params->equityVol               = bpsToDecimal(kConfigEquityVolBps);
	params->equityDriftRiskNeutral  = bpsToDecimal(kConfigEquityDriftRiskNeutBps);

	/*
	 *	Vasicek short rate parameters.
	 *
	 *	The mean reversion speed kappa typically ranges from
	 *	0.1 to 0.5 in empirical studies per Brigo and Mercurio
	 *	[13], Chapter 4. Higher kappa means faster reversion to
	 *	the long-term mean theta.
	 */
	params->vasicekKappa    = bpsToDecimal(kConfigVasicekMeanReversionBps);
	params->vasicekTheta    = bpsToDecimal(kConfigVasicekLongTermRateBps);
	params->vasicekSigma    = bpsToDecimal(kConfigVasicekVolBps);

	/*
	 *	Time discretisation.
	 *
	 *	Monthly time steps (dt = 1/12) are standard in actuarial
	 *	practice. Per Hardy [5], Chapter 8, this balances accuracy
	 *	against computational cost. Finer discretisation would
	 *	improve accuracy but increase runtime proportionally.
	 */
	params->stepsPerYear    = (size_t) kConfigTimeStepsPerYear;
	params->dt              = 1.0 / (double) kConfigTimeStepsPerYear;

	/*
	 *	Initial conditions.
	 *
	 *	Equity is normalised to 1.0 without loss of generality.
	 *	All values are expressed relative to this initial level.
	 */
	params->initialEquity       = 1.0;
	params->initialShortRate    = bpsToDecimal(kConfigRiskFreeRateBps);
}

/*
 *	Initialise market state at time zero.
 */
void
marketInitState(MarketState * state, const ModelParams * params)
{
	state->equityLevel  = params->initialEquity;
	state->shortRate    = params->initialShortRate;
	state->time         = 0.0;
}

/*
 *	Simulate one time step of equity under GBM.
 *
 *	The exact solution of the GBM SDE is:
 *
 *	    S_t = S_0 * exp((mu - 0.5*sigma^2)*t + sigma*W_t)
 *
 *	For a discrete time step, this becomes:
 *
 *	    S_{t+dt} = S_t * exp((mu - 0.5*sigma^2)*dt + sigma*sqrt(dt)*Z)
 *
 *	where Z ~ N(0, 1). This log-Euler scheme is exact for GBM
 *	(not an approximation) per Glasserman [4], Section 3.2.
 *
 *	The -0.5*sigma^2 term is the Ito correction arising from the
 *	chain rule for stochastic calculus (Ito's lemma). Omitting it
 *	would introduce a systematic bias.
 */
void
marketStepEquity(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	MeasureType         measure)
{
	double  drift;
	double  z;
	double  logReturn;

	/*
	 *	Select drift based on measure.
	 *
	 *	Under P: drift = mu (real-world expected return)
	 *	Under Q: drift = r (risk-free rate)
	 *
	 *	This is the Girsanov transform that changes measure from
	 *	P to Q. See Glasserman [4], Section 5.2, or Shreve, S.E.,
	 *	"Stochastic Calculus for Finance II," Springer, 2004.
	 */
	if (measure == kMeasureRealWorld)
	{
		drift = params->equityDriftReal;
	}
	else
	{
		drift = params->equityDriftRiskNeutral;
	}

	/*
	 *	Generate standard normal variate for the Wiener increment.
	 *	Uses custom RNG because the outer loop needs independent scalar samples.
	 *	UxHw would return distributions in Signaloid mode, not independent samples.
	 */
	z = randomNormal(rng);

	/*
	 *	Compute log-return with Ito correction.
	 *
	 *	The formula drift - 0.5*sigma^2 is the "drift correction"
	 *	required when working with log prices. This ensures the
	 *	expectation E[S_t] = S_0 * exp(drift * t) is satisfied.
	 */
	logReturn = (drift - 0.5 * params->equityVol * params->equityVol) * params->dt
	            + params->equityVol * sqrt(params->dt) * z;

	/*
	 *	Update equity level.
	 *	Using exp() guarantees positivity of the equity level.
	 */
	state->equityLevel *= exp(logReturn);
}

/*
 *	Simulate one time step of Vasicek short rate.
 *
 *	The Vasicek model [12] is the simplest mean-reverting interest
 *	rate model. The SDE is:
 *
 *	    dr = kappa * (theta - r) * dt + sigma * dW
 *
 *	The Euler-Maruyama discretisation is:
 *
 *	    r_{t+dt} = r_t + kappa*(theta - r_t)*dt + sigma*sqrt(dt)*Z
 *
 *	Unlike GBM, this is an approximation because the Vasicek SDE
 *	has an exact solution (an Ornstein-Uhlenbeck process) that
 *	could be simulated directly. However, the Euler scheme is
 *	sufficiently accurate for typical time steps and is simpler
 *	to implement. See Brigo and Mercurio [13], Section 4.2.
 *
 *	Note: The Vasicek model allows negative rates. While this was
 *	historically seen as a defect, the post-2010 negative rate
 *	environment in Europe and Japan has made this feature relevant.
 */
void
marketStepRate(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng)
{
	double  z;
	double  meanReversion;
	double  diffusion;

	/*
	 *	Generate standard normal variate.
	 *	Uses custom RNG because the outer loop needs independent scalar samples.
	 */
	z = randomNormal(rng);

	/*
	 *	Mean reversion component: kappa * (theta - r) * dt
	 *	This pulls the rate toward theta at speed kappa.
	 */
	meanReversion = params->vasicekKappa
	                * (params->vasicekTheta - state->shortRate)
	                * params->dt;

	/*
	 *	Diffusion component: sigma * sqrt(dt) * Z
	 *	This adds random fluctuations to the rate.
	 */
	diffusion = params->vasicekSigma * sqrt(params->dt) * z;

	/*
	 *	Update short rate.
	 */
	state->shortRate += meanReversion + diffusion;
}

/*
 *	Simulate one complete time step (equity + rate).
 *
 *	In this implementation, equity and rate shocks are independent.
 *	This is a simplification; in reality, there is often negative
 *	correlation between equity returns and interest rate changes
 *	(the "flight to quality" effect). Correlation could be added
 *	using a Cholesky decomposition per Glasserman [4], Section 2.3.
 */
void
marketStep(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	MeasureType         measure)
{
	/*
	 *	Step equity first.
	 */
	marketStepEquity(state, params, rng, measure);

	/*
	 *	Step interest rate.
	 *	The Vasicek model is the same under both measures in this
	 *	simplified setup. A more sophisticated model would have
	 *	different parameters under P and Q (market price of risk).
	 */
	marketStepRate(state, params, rng);

	/*
	 *	Advance time.
	 */
	state->time += params->dt;
}

/*
 *	Calculate discount factor for a single period.
 *
 *	The discount factor D(t, t+dt) represents the present value
 *	of £1 received at time t+dt. For continuous compounding:
 *
 *	    D = exp(-r * dt)
 *
 *	This is the standard relationship per Hull, "Options, Futures,
 *	and Other Derivatives," Chapter 4.
 */
double
marketDiscountFactor(double rate, double dt)
{
	return exp(-rate * dt);
}

/*
 *	Project market state forward by multiple steps.
 *
 *	This is the core simulation routine used in both:
 *	- Outer loop: Project 1 year under P measure
 *	- Inner loop: Project remaining maturity under Q measure
 *
 *	Returns the cumulative discount factor, computed as the product
 *	of single-period discount factors. This represents the present
 *	value of £1 received at the end of the projection.
 */
double
marketProject(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	size_t              numSteps,
	MeasureType         measure)
{
	double  cumulativeDiscount;
	size_t  step;

	cumulativeDiscount = 1.0;

	/*
	 *	==========================================================
	 *	MONTE CARLO ITERATION: Market projection loop
	 *
	 *	This loop simulates the joint evolution of equity and
	 *	interest rates over numSteps time periods. Each iteration
	 *	advances the state by dt and accumulates the discount factor.
	 *
	 *	Computational complexity: O(numSteps) per path
	 *	==========================================================
	 */
	for (step = 0; step < numSteps; step++)
	{
		/*
		 *	Accumulate discount factor before stepping.
		 *	We use the rate at the start of each period,
		 *	which is consistent with left-point Riemann sum
		 *	integration of the short rate.
		 */
		cumulativeDiscount *= marketDiscountFactor(state->shortRate, params->dt);

		/*
		 *	Advance market state by one time step.
		 */
		marketStep(state, params, rng, measure);
	}

	return cumulativeDiscount;
}
