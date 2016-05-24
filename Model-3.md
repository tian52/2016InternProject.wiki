1. [Objective](Model-3#objective)
2. [Note](Model-3#note)
3. [Model Description](Model-3#model-description)
4. [Input data](Model-3#input-data)
5. [Results](Model-3#results)
6. [Code](Model-3#code)
7. [Simulation](Model-3#simulation)
    * [Simulate data](Model-3#simulate-data)
    * [Bayesian Method](Model-3#detect-proteins-with-differential-expression-levels-under-a-bayesian-framework)
    * [T-test(not adjusted)](Model-3#detect-proteins-with-differential-expression-levels-by-t-test)
    * [Simulation results](Model-3#simulation-results)
    * [Simulation code](Model-3#simulation-code)

# Objective
Multiple proteins, two groups. Find the posterior distribution of the difference in means for each protein.

# Note
This model assumes independent sigma for different proteins.

# Model Description
To build the hierarchical model for multiple proteins of two groups and to find the posterior distribution of the difference in group means for each protein, with varying independent sigma for different proteins, we consider a simple linear regression model([Tex](https://github.com/tian52/2016InternProject/blob/master/Model3/Model3.tex))([pdf](https://github.com/tian52/2016InternProject/blob/master/Model3/Model3.pdf)). The data are metric values, modeled as coming from a normal distribution that has mean parameters 

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function3.png" width="130"> 

and precision parameter

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function4.png" width="120">.

Note that the intercept in this model is set to 0. The priors on the slope parameters are normal distributed, and the prior on the precision is uniform, as shown in the figure below.

![](https://github.com/tian52/2016InternProject/blob/master/Model3/Model%20-%20multiple%20proteins_two%20groups%20-%20varying%20sigma.png)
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
    # Priors
    for(i in 1:Ntotal){
        b[i] ~ dnorm( 0.0 , 1e-12 );
        sigma[i] ~ dunif(0,10);
        tau[i] <- pow( sigma[i] , -2 );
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
![MCMC samples](https://github.com/tian52/2016InternProject/blob/master/Model3/MCMC_model3.png)

Autocorrelation:
![Autocorrelation](https://github.com/tian52/2016InternProject/blob/master/Model3/autocorr_model3.png)

Gelman-Rubin criterion:
![Gelman-Rubin criterion](https://github.com/tian52/2016InternProject/blob/master/Model3/gelman_modle3_1.png)
![](https://github.com/tian52/2016InternProject/blob/master/Model3/gelman_modle3_2.png)

# Code
The source code of this model and execution can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model3/banova_multiple_testing_mdim_YT3.R)