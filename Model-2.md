To build the hierarchical model for multiple proteins of two groups and to find the posterior distribution of the difference in group means for each protein, we consider a simple linear regression model. The data are metric values, modeled as coming from a normal distribution that has mean parameters 

# Note
This model represents ultimate shrinking of variances since there is only one sigma for all proteins.

# Model Definition

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/fuction3.png" width="130"> 

and precision parameter

<img src="https://github.com/tian52/2016InternProject/blob/master/wiki/fuction2.png" width="120">.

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

MCMC samples:
![MCMC samples](https://github.com/tian52/2016InternProject/blob/master/Model2/MCMC_model2.png)

Autocorrelation:
![Autocorrelation](https://github.com/tian52/2016InternProject/blob/master/Model2/autocorr_model2.png)

Gelman-Rubin criterion:
![Gelman-Rubin criterion](https://github.com/tian52/2016InternProject/blob/master/Model2/gelman_modle2_1.png)
![](https://github.com/tian52/2016InternProject/blob/master/Model2/gelman_model2_2.png)