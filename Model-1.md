# Objective
One protein, two groups. Find the posterior distribution of the difference in means.

# Model Description
To find the posterior distribution of the difference in group means with one protein of two groups, we consider a simple hierarchical model([Tex](https://github.com/tian52/2016InternProject/blob/master/Model1/Model1.tex))([pdf](https://github.com/tian52/2016InternProject/blob/master/Model1/Model1.pdf)). The proteomics data are modeled as coming from a normal distribution that has mean parameters  
<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function1.png" width="130">  
and precision parameter

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/function2.png" width="120">. 

Note that the intercept in this model is set to 0. The priors on the slope parameters are normal distributed, and the prior on the precision is uniform, as shown in the figure below.

![](https://github.com/tian52/2016InternProject/blob/master/Model1/Model%20-%20one%20protein_two%20groups.png)
The model is:
```
model {
   for ( i in 1:Ntotal ) {
      y[i] ~ dnorm( mu[i] , tau )
      mu[i] <- b*x[i]
   }
   tau <- pow( sigma , -2 )
   sigma ~ dunif(0,10) # the standard deviation
   b ~ dnorm( 0.0 , 1e-12 )  # flat prior on b
}
```
Under this model, the MCMC samples and related diagnostics (autocorrelation,  Gelman-Rubin criterion) are plotted as below. Note that only one plot is shown as the sample for autocorrelation.

# Input Data
Two groups of protein data are simulated under Normal(0, 1) and Normal(1, 1) distributions, respectively. The mean of all simulated data is then subtracted from each simulated data point to be sure that the data set is centered around 0.

The code to simulate data is:
```r
#-- THE DATA.
npercell = 20 # 4 # 8 # 100
x = c( rep(1, npercell), rep(-1, npercell))
y = c(rnorm( npercell, 0, 1), rnorm( npercell, 1, 1))
y = y - mean(y) # zero center to be sure that b0 == 0
```

# Results

MCMC samples:
![MCMC samples](https://github.com/tian52/2016InternProject/blob/master/Model1/MCMC_Model1.png)

Autocorrelation:
![Autocorrelation](https://github.com/tian52/2016InternProject/blob/master/Model1/autocorr_model1.png)

Gelman-Rubin criterion (A rule of thumb is that values of 1.1 and less suggests adequate convergence):
![Gelman-Rubin criterion](https://github.com/tian52/2016InternProject/blob/master/Model1/gelman_model1.png)

# Code
The source code of this model and execution can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model1/minimalistic_banova_v1.R)