# spatiotemporal-Rt

Estimating the effective reproduction number is crucial for understanding and managing
infectious disease outbreaks. For vector-borne diseases like dengue, transmission depends on
environmental and spatial conditions: temperature affects the extrinsic incubation period in
mosquitoes, altering transmission timing, while spatial proximity can lead to clusters of
transmission. We integrated a temperature-dependent (TD) generation time (GT) distribution and
a spatial decay function weighting transmission likelihood by distance into the Wallinga & Teunis
estimation framework. Simulations compared scenarios where the true generation time for
spatially adjusted disease cases were TD or temperature independent (TI), versus their
corresponding model assumptions. Daily reproduction numbers (𝑅𝑡) estimated were evaluated via
percent error against true values. We found error to be predominantly driven by variance rather
than bias, indicating that stochastic uncertainty in infector assignment was the primary driver of
inaccuracies rather than systematic model miscalibration. Assuming a spatial weighting function
assigning higher probabilities of transmission to geographically close infector-infectee pairs
(Gaussian spatial decay) percent errors measuring deviation between estimated and true 𝑅𝑡
outperformed those of alternative spatial kernels. Application to dengue case data in Singapore showed that spatially adjusted models
produced more variable 𝑅𝑡 trajectories than time-series smoothing approaches, with Gaussian
decay yielding more stable estimates than exponential decay and the TD model producing modest
refinements, suggesting that explicitly modeling spatial heterogeneity and TD transmission
dynamics increases responsiveness to even fluctuations in case counts. Our framework is robust
across climates, shown by simulations using a broader temperature range, and suggests a useful
application in retrospective analyses.

Files:

The core function C++ file computes the individual reproduction number within a set of 10,000 cases within one year of time. Temperature dependence can be removed in either the ground-truth simulations or in the inference equations by removing the temperature term, T, from the corresponding likelihood functions. All other scenarios can also be incorporated, including: misspecifying the generation time distribution, removing temperature dependence or spatial adjustment, changing the maximum distance cutoff or maximum generation time between consecutive cases, and adding human mobility.

The 1_Rt_setup.R file sets up all necessary initial values. 2_Rt_params.R defines all necessary parameters, and 3_Rt_run.R runs the core C++ file for each desired set(s) of scenarios.
