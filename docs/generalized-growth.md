# Generalized Growth Model

## Background

Just like the [exponential growth model](exponential-growth.md) and the [logistic growth model](logistic-growth.md), the generalized growth model is one of the *phenomenological models* for epidemics. In contrast to *mechanistic models* that aim to directly represent mechanisms of infection and spread (e.g., the [SIR model](https://en.wikipedia.org/wiki/Compartmental_models_(epidemiology)#The_SIR_model) and its extensions), phenomenological models of infection waves are statistical models that depict the growth of new infections (e.g., daily or weekly) or cumulative infections over time. A phenomenological model for epidemic modeling has the advantage of being less "data-hungry" and requiring no assumptions about the epidemiological parameters of the infectious disease whose wave is being studied[<a href="#ref-1">1</a>][<a href="#ref-2">2</a>][<a href="#ref-3">3</a>].

The generalized growth model was developed by Viboud et al.[<a href="#ref-4">4</a>] as an alternative to the [exponential growth model](exponential-growth.md) when analyzing the *initial* phase of an epidemic, and explicitly to compare growth rates across subregions of a country. It is based on a power function with [new infections](infections-indicators.md#new-infections-and-cumulative-infections) (e.g., daily, weekly) as the dependent variable. However, the independent variable is not time but [cumulative infections](infections-indicators.md#new-infections-and-cumulative-infections). The underlying idea is that this modeling approach can represent both exponential and sub-exponential growth of infections using the same mathematical formalization; in this context, the growth is described by a growth rate and a correction factor, typically called the "deceleration of growth" parameter[<a href="#ref-2">2</a>][<a href="#ref-4">4</a>]. The empirical parameterization of a single generalized growth model requires a [time series](infections-data.md#time-series-data) of [new infections](infections-indicators.md#new-infections-and-cumulative-infections) for the area under study; consequently, comparing generalized growth model parameters across multiple countries or regions requires [panel data](infections-data.md#panel-data) on new infections.

## Mathematical formulation

The generalized growth function for infections over time is formalized as[<a href="#ref-2">2</a>][<a href="#ref-4">4</a>]:

$$\frac{dC}{dt} = N_t = r \cdot C_t^p$$

where $$N_t$$ is the number of [new infections](infections-indicators.md#new-infections-and-cumulative-infections) at time point $$t$$, $$C_t$$ is the number of [cumulative infections](infections-indicators.md#new-infections-and-cumulative-infections) at $$t$$, $$t$$ is the time counter, and $$r$$ and $$p$$ are empirical parameters, with $$r$$ being the growth rate per time unit (e.g., day, week) and $$p$$ being the "deceleration of growth" parameter.

If $$p = 1$$, then there is no deceleration, and the equation shown above describes exponential growth with a growth rate of $$r$$. If $$p = 0$$, the equation describes linear growth with constant incidence. Intermediate values of $$p$$ between 0 and 1 describe sub-exponential growth[<a href="#ref-2">2</a>][<a href="#ref-4">4</a>]. 

## Empirical parametrization

The generalized growth model may be estimated using [Nonlinear Least Squares](https://en.wikipedia.org/wiki/Non-linear_least_squares), given empirical data on new infections (e.g., per day or per week). As an *intrinsically linear model*, the power function (which is the generalized growth model) may be linearized and estimated using [Ordinary Least Squares](https://en.wikipedia.org/wiki/Ordinary_least_squares)[<a href="#ref-4">4</a>][<a href="#ref-5">5</a>]:

$$\log{N_t} = \log{\hat{r}} + \hat{p} \cdot \log{C_t} + \log{\epsilon_t}$$

where $$\hat{r}$$ and $$\hat{p}$$ are the empirical estimates of $$r$$ and $$p$$, and $$\log{\epsilon_t}$$ is the additive stochastic disturbance term with respect to time point $$t$$.

This linearization requires that every individual empirical value $$N_t$$ is greater than 0. If values ​​of 0 occur in a time series of infections, all values may be [increased by a constant](data-manipulation.md#handling-zeros-with-log1p-transformation) (e.g., 1), though this will alter the estimate. Values ​​less than 0 (i.e., negative infections) are not possible, provided the input data are correct.

## Further notes

The developers of the model have carried out extensive empirical parameterizations for various outbreaks of widely differing infectious diseases (e.g., Ebola, smallpox, measles, foot-and-mouth disease). They have demonstrated that, even in their initial phase, most outbreaks cannot be meaningfully represented by an [exponential growth model](exponential-growth.md)[<a href="#ref-4">4</a>]. A detailed comparison of various phenomenological models - including, among others, the generalized growth model - can be found in Liyanage et al.[<a href="#ref-6">6</a>].

## References

<a id="ref-1"></a>
[1] Chowell G, Simonsen L, Viboud C, Yang K (2014) 
Is West Africa Approaching a Catastrophic Phase or is the 2014 Ebola Epidemic Slowing Down? Different Models Yield Different Answers for Liberia. 
*PLoS currents* 6. [10.1371/currents.outbreaks.b4690859d91684da963dc40e00f3da81](https://dx.doi.org/10.1371/currents.outbreaks.b4690859d91684da963dc40e00f3da81)

<a id="ref-2"></a>
[2] Chowell G, Sattenspiel L, Bansal S, Viboud C (2016) 
Mathematical models to characterize early epidemic growth: A review. 
*Physics of Life Reviews* 18, 66-97. [10.1016/j.plrev.2016.07.005](https://doi.org/10.1016/j.plrev.2016.07.005)

<a id="ref-3"></a>
[3] Wieland T (2020) 
Flatten the Curve! Modeling SARS-CoV-2/COVID-19 Growth in Germany at the County Level. 
*REGION* 7(2), 43–83. [10.18335/region.v7i2.324](https://doi.org/10.18335/region.v7i2.324)

<a id="ref-4"></a>
[4] Viboud C, Simonsen L, Chowell G (2016)
A generalized-growth model to characterize the early ascending phase of infectious disease outbreaks.
*Epidemics* 16, 25-35. [10.1016/j.epidem.2016.01.002](http://dx.doi.org/10.1016/j.epidem.2016.01.002)

<a id="ref-5"></a>
[5] Rawlings JO, Pantula SG, Dickey DA (1998)
*Applied Regression Analysis: A Research Tool. Second Edition*.
New York: Springer.
[10.1007/b98890](https://doi.org/10.1007/b98890)

<a id="ref-6"></a>
[6] Liyanage YR, Chowell G, Pogudin G, Tuncer N (2025) 
Structural and Practical Identifiability of Phenomenological Growth Models for Epidemic Forecasting. 
*Viruses* 17(4), 496. [10.3390/v17040496](https://doi.org/10.3390/v17040496)