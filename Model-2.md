1. [Objective](Model-2#objective)
2. [Note](Model-2#note)
3. [Model Description](Model-2#model-description)
4. [Input data](Model-2#input-data)
5. [Results](Model-2#results)
6. [Code](Model-2#code)
7. [Simulation](Model-2#simulation)

# Objective
Multiple proteins, two groups. Find the posterior distribution of the difference in means for each protein.

# Note
This model represents ultimate shrinking of variances since there is only one sigma for all proteins.

# Model Description
To build the hierarchical model for multiple proteins of two groups and to find the posterior distribution of the difference in group means for each protein, we consider a simple linear regression model([Tex](https://github.com/tian52/2016InternProject/blob/master/Model2/Model2.tex))([pdf](https://github.com/tian52/2016InternProject/blob/master/Model2/Model2.pdf)). The data are metric values, modeled as coming from a normal distribution that has mean parameters 

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function3.png" width="130"> 

and precision parameter

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function2.png" width="120">.

Note that the intercept in this model is set to 0. The priors on the slope parameters are normal distributed, and the prior on the precision is uniform, as shown in the figure below.

![](https://github.com/tian52/2016InternProject/blob/master/Model2/Model%20-%20multiple%20proteins_two%20groups.png)
The model is:
```
model {
    # Model
    for (i in 1:Ntotal) {
        for (j in 1:Mtotal) {
            mu[i, j] <- b[i]*x[j];
            y[i,j] ~ dnorm(mu[i,j], tau)
        }
    }
    # Priors
    tau <- pow( sigma , -2 );
    sigma ~ dunif(0,10);
    for(i in 1:Ntotal){
        b[i] ~ dnorm( 0.0 , 1e-12 )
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
![MCMC samples](https://github.com/tian52/2016InternProject/blob/master/Model2/MCMC_model2.png)

Autocorrelation:
![Autocorrelation](https://github.com/tian52/2016InternProject/blob/master/Model2/autocorr_model2.png)

Gelman-Rubin criterion:
![Gelman-Rubin criterion](https://github.com/tian52/2016InternProject/blob/master/Model2/gelman_modle2_1.png)
![](https://github.com/tian52/2016InternProject/blob/master/Model2/gelman_model2_2.png)

# Code
The source code of this model and execution can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model2/banova_multiple_testing_mdim_YT2.R)