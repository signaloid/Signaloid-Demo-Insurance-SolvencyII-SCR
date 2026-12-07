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
 *	solvency2-market.h
 *
 *	Market model for equity and interest rate dynamics.
 *
 *	This module implements:
 *	1. Geometric Brownian Motion (GBM) for equity prices under both
 *	   the real-world measure P (outer loop) and risk-neutral measure
 *	   Q (inner loop).
 *	2. The Vasicek model for short-term interest rates.
 *
 *	The distinction between P and Q measures is fundamental to nested
 *	stochastic simulation for Solvency II. The outer loop projects
 *	scenarios under P to capture real-world risk, while the inner
 *	loop prices liabilities under Q per risk-neutral valuation theory.
 *
 *	References:
 *	[4] Glasserman, P., "Monte Carlo Methods in Financial Engineering,"
 *	    Springer, New York, 2003. (Chapters 3-4 on GBM simulation)
 *	[5] Hardy, M.R., "Investment Guarantees: Modeling and Risk Management
 *	    for Equity-Linked Life Insurance," Wiley, 2003.
 *	[11] Black, F. and Scholes, M., "The Pricing of Options and
 *	     Corporate Liabilities," Journal of Political Economy,
 *	     vol. 81, no. 3, pp. 637-654, 1973.
 *	[12] Vasicek, O., "An Equilibrium Characterization of the Term
 *	     Structure," Journal of Financial Economics, vol. 5,
 *	     pp. 177-188, 1977.
 *	[13] Brigo, D. and Mercurio, F., "Interest Rate Models - Theory
 *	     and Practice," 2nd ed., Springer, 2006.
 *	[14] Harrison, J.M. and Kreps, D.M., "Martingales and Arbitrage
 *	     in Multiperiod Securities Markets," Journal of Economic
 *	     Theory, vol. 20, pp. 381-408, 1979.
 *	[15] Harrison, J.M. and Pliska, S.R., "Martingales and Stochastic
 *	     Integrals in the Theory of Continuous Trading," Stochastic
 *	     Processes and their Applications, vol. 11, pp. 215-260, 1981.
 */

#ifndef SOLVENCY2_MARKET_H
#define SOLVENCY2_MARKET_H

#include "solvency2-config.h"
#include "solvency2-random.h"

/*
 *	Measure type enumeration.
 *
 *	The fundamental theorem of asset pricing [14, 15] establishes
 *	that in complete markets:
 *	- P measure: Real-world probabilities, used for risk assessment
 *	- Q measure: Risk-neutral probabilities, used for pricing
 *
 *	Under Q, all assets grow at the risk-free rate on average,
 *	which is essential for no-arbitrage pricing of derivatives.
 */
typedef enum MeasureType
{
	kMeasureRealWorld,      /*	P measure for outer loop projection	*/
	kMeasureRiskNeutral     /*	Q measure for inner loop pricing	*/
} MeasureType;

/*
 *	Initialise model parameters from configuration.
 *
 *	Converts the integer basis point values from the configuration
 *	enum into floating-point parameters for simulation.
 *
 *	Parameters:
 *	    params    Pointer to ModelParams structure to initialise
 */
void
marketInitParams(ModelParams * params);

/*
 *	Initialise the market state at time zero.
 *
 *	Sets the equity level to 1.0 (normalised index) and the short
 *	rate to its initial value. This normalisation is standard in
 *	actuarial practice per Hardy [5], Chapter 4.
 *
 *	Parameters:
 *	    state     Pointer to MarketState structure to initialise
 *	    params    Model parameters
 */
void
marketInitState(MarketState * state, const ModelParams * params);

/*
 *	Simulate one time step of equity dynamics.
 *
 *	Implements the Euler-Maruyama discretisation of geometric
 *	Brownian motion. Under the specified measure:
 *
 *	P measure:  dS = mu * S * dt + sigma * S * dW
 *	Q measure:  dS = r * S * dt + sigma * S * dW
 *
 *	Where:
 *	- S is the equity price
 *	- mu is the real-world drift
 *	- r is the risk-free rate
 *	- sigma is the volatility
 *	- dW is a Wiener increment
 *
 *	We use the log-Euler scheme for improved accuracy:
 *	    log(S_{t+dt}) = log(S_t) + (drift - 0.5*sigma^2)*dt + sigma*sqrt(dt)*Z
 *
 *	This avoids negative prices and is exact for GBM, per
 *	Glasserman [4], Section 3.2.
 *
 *	Parameters:
 *	    state     Current market state (updated in place)
 *	    params    Model parameters
 *	    rng       Random number generator
 *	    measure   P or Q measure selection
 */
void
marketStepEquity(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	MeasureType         measure);

/*
 *	Simulate one time step of Vasicek short rate.
 *
 *	The Vasicek model [12] is a mean-reverting Ornstein-Uhlenbeck
 *	process for the short rate:
 *
 *	    dr = kappa * (theta - r) * dt + sigma_r * dW
 *
 *	Where:
 *	- r is the instantaneous short rate
 *	- kappa is the mean reversion speed
 *	- theta is the long-term mean rate
 *	- sigma_r is the rate volatility
 *
 *	The Euler discretisation is:
 *	    r_{t+dt} = r_t + kappa*(theta - r_t)*dt + sigma_r*sqrt(dt)*Z
 *
 *	Note: Vasicek allows negative rates, which was once considered
 *	a drawback but is now accepted given real-world negative rate
 *	environments. See Brigo and Mercurio [13], Chapter 4.
 *
 *	Parameters:
 *	    state     Current market state (updated in place)
 *	    params    Model parameters
 *	    rng       Random number generator
 */
void
marketStepRate(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng);

/*
 *	Simulate one complete time step of the market (equity + rate).
 *
 *	Advances both the equity and interest rate processes by one
 *	time step. In this implementation, we assume independence
 *	between equity and rate innovations. For a more sophisticated
 *	model, correlation could be introduced using Cholesky
 *	decomposition per Glasserman [4], Section 2.3.
 *
 *	Parameters:
 *	    state     Current market state (updated in place)
 *	    params    Model parameters
 *	    rng       Random number generator
 *	    measure   P or Q measure for equity dynamics
 */
void
marketStep(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	MeasureType         measure);

/*
 *	Calculate the discount factor from time t1 to t2.
 *
 *	For the Vasicek model, the bond price P(t, T) has an analytical
 *	formula given by Vasicek [12] and detailed in Brigo and
 *	Mercurio [13], Section 4.2. However, for simplicity in this
 *	implementation, we use numerical integration of the simulated
 *	short rate path.
 *
 *	For a single time step with constant rate r:
 *	    Discount factor = exp(-r * dt)
 *
 *	Parameters:
 *	    rate      Short rate over the period
 *	    dt        Time period length
 *
 *	Returns:
 *	    Discount factor in (0, 1]
 */
double
marketDiscountFactor(double rate, double dt);

/*
 *	Project market state forward by multiple time steps.
 *
 *	Simulates the market from the current state for the specified
 *	number of steps. This is the core simulation routine used in
 *	both outer and inner loops.
 *
 *	Parameters:
 *	    state       Initial market state (updated to final state)
 *	    params      Model parameters
 *	    rng         Random number generator
 *	    numSteps    Number of time steps to simulate
 *	    measure     P or Q measure for equity dynamics
 *
 *	Returns:
 *	    Cumulative discount factor over the simulation period
 */
double
marketProject(
	MarketState *       state,
	const ModelParams * params,
	RandomState *       rng,
	size_t              numSteps,
	MeasureType         measure);

#endif /* SOLVENCY2_MARKET_H */
