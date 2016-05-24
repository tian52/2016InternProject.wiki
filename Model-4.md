1. [Objective](Model-4#objective)
2. [Note](Model-4#note)
3. [Model Description](Model-4#model-description)
4. [Input data](Model-4#input-data)
5. [Results](Model-4#results)
6. [Code](Model-4#code)
7. [Simulation](Model-4#simulation)
    * [Simulate data](Model-4#simulate-data)
    * [Bayesian Method](Model-4#detect-proteins-with-differential-expression-levels-under-a-bayesian-framework)
    * [T-test(not adjusted)](Model-4#detect-proteins-with-differential-expression-levels-by-t-test)
    * [Simulation results](Model-4#simulation-results)
    * [Simulation code](Model-4#simulation-code)

# Objective
Multiple proteins, two groups. Find the posterior distribution of the difference in means for each protein with varying sigma to shrink the variance estimates. Conceptually, shrinkage of variance, is similar to moderated t-test using `limma` package.

# Note
This model assumes independent varying sigma for different proteins, and shrink the variance estimates.

# Model Description
To build the hierarchical model for multiple proteins of two groups and shrink the variance estimates to find the posterior distribution of the difference in group means for each protein, with varying independent sigma for different proteins, we consider a simple linear regression model([Tex](https://github.com/tian52/2016InternProject/blob/master/Model4/Model4.tex))([pdf](https://github.com/tian52/2016InternProject/blob/master/Model4/Model4.pdf)). The data are metric values, modeled as coming from a normal distribution that has mean parameters 

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function3.png" width="130"> 

and precision parameter

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function4.png" width="120">

where we shrink the variance estimates by:

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function5.png" width="180">

Note that the intercept in this model is set to 0. The priors on the slope parameters are normal distributed, and the prior on the precision is uniform, as shown in the figure below.

![](https://github.com/tian52/2016InternProject/blob/master/Model4/Model%20-%20multiple%20proteins_two%20groups%20-%20shrink%20sigma.png)
The model is:
```
modelstring <- "
model {
    # Model
    for (i in 1:Ntotal) {
        for (j in 1:Mtotal) {
            mu[i, j] <- b[i]*x[j];
            y[i,j] ~ dnorm(mu[i,j], tau[i])
        }
    }
    for(i in 1:Ntotal){
        sigma[i] ~ dunif(min(p[i],q[i]), max(p[i],q[i]));
        tau[i] <- pow( sigma[i] , -2 );
    }
    # Priors
    for(i in 1:Ntotal){
        b[i] ~ dnorm( 0.0 , 1e-12 );
        p[i] ~ dunif(0,9.99);
        q[i] ~ dunif(0,10);
    }
}
```

Under this model, the MCMC samples and related diagnostics (autocorrelation,  Gelman-Rubin criterion) are plotted as below. Note that only one plot is shown as the sample for autocorrelation.

# Input Data
Two groups of protein data (in this case we simulated two groups from the same distribution, thus should be no difference) are simulated for each protein (10 in the example) independently under Normal(0, 1) distribution. The mean of each row (represents the mean of one protein) is then subtracted from the data points within that row to be sure that the data set is centered around 0.

The code to simulate data is:
```r
#-- THE DATA.
#-------------------------------------------------------
# let's generate iTRAQ-like dataset
nProt = 10
nPerExp = 4
itraq = t(replicate( nProt, rnorm( nPerExp*2 ) ))
itraq = itraq - rowMeans(itraq)
```

# Results

MCMC samples:
![MCMC samples](https://github.com/tian52/2016InternProject/blob/master/Model4/MCMC-Model4.png)

Autocorrelation:
![Autocorrelation](https://github.com/tian52/2016InternProject/blob/master/Model4/autocorr_model4.png)

Gelman-Rubin criterion:
![Gelman-Rubin criterion](https://github.com/tian52/2016InternProject/blob/master/Model4/gelman_modle4_1.png)
![](https://github.com/tian52/2016InternProject/blob/master/Model4/gelman_modle4_2.png)

# Code
The source code of this model and execution can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model4/banova_multiple_testing_mdim_YT4.R)