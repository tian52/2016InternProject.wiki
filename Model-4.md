1. [Objective](Model-4#objective)
2. [Note](Model-4#note)
3. [Model Description](Model-4#model-description)
4. [Input data](Model-4#input-data)
5. [Results](Model-4#results)
6. [Code](Model-4#code)
7. [Simulation](Model-4#simulation)
    * [Simulate data](Model-4#simulate-data)
    * [Bayesian Method](Model-4#detect-proteins-with-differential-abundance-levels-under-a-bayesian-framework)
    * [T-test(not adjusted)](Model-4#detect-proteins-with-differential-abundance-levels-by-t-test)
    * [Simulation results](Model-4#simulation-results)
    * [Simulation code](Model-4#simulation-code)
    * [Check parameters](Model-4#check-parameters)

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

# Simulation

### Simulate data

**Simulate the dataset of 1000 proteins with the same abundance pattern in two groups.**

For each of the 1000 proteins, we simulated 8 replicates under normal distribution (0, 1), in which the first four are considered as group 1, and the other 4 replicates are considered as group 2. The code to simulate the data set is:

```r
#-- THE DATA.
#-------------------------------------------------------
# let's generate iTRAQ-like dataset
nProt = 1000
nPerExp = 4
itraq = t(replicate( nProt, rnorm( nPerExp*2 ) ))
itraq = itraq - rowMeans(itraq)
p.vals = apply( itraq, 1, function(x) {t.test(x[1:nPerExp], x[-(1:nPerExp)])$p.value})
groupDefs = c( rep(-1,nPerExp), rep(+1, nPerExp) )
```

**Simulate the dataset of 1000 proteins with different abundance patterns in two groups.

For each of the 1000 proteins, we simulated 4 replicates under normal distribution (0, 1) for group 1, and 4 replicates under normal distribution (1, 1) for group 2. The code to simulate the data set is:

```r
#-- THE DATA.
#-------------------------------------------------------
# let's generate iTRAQ-like dataset
nProt = 1000
nPerExp = 4
itraq1 = t(replicate( nProt, rnorm( nPerExp ) ))
itraq2 = t(replicate( nProt, rnorm( nPerExp, 1, 1 ) ))
itraq<-cbind(itraq1,itraq2)
itraq = itraq - rowMeans(itraq)
p.vals = apply( itraq, 1, function(x) {t.test(x[1:nPerExp], x[-(1:nPerExp)])$p.value})
groupDefs = c( rep(-1,nPerExp), rep(+1, nPerExp) )
```

**Simulate the dataset of 1000 proteins, in which m proteins have different mean abundance levels in two groups, and the rest proteins have the same mean abundance level.**

For m proteins, we simulated 4 replicates under normal distribution (0, 1) for group 1, and 4 replicates under normal distribution (1, 1) for group 2. For (1000 - m) proteins, we simulated 8 replicates under normal distribution (0, 1). The code to simulate the data set is:

```r
#-- THE DATA.
#-------------------------------------------------------
# let's generate iTRAQ-like dataset
nProt = 1000
diffProt = 20
nPerExp = 4
sameProt = nProt - diffProt
itraq1 = t(replicate( diffProt, rnorm( nPerExp ) ))
itraq2 = t(replicate( diffProt, rnorm( nPerExp, 1, 1 ) ))
itraqdiff<-cbind(itraq1,itraq2)
itraqsame = t(replicate( sameProt, rnorm( nPerExp*2 ) ))
itraq <- rbind(itraqdiff,itraqsame)
itraq = itraq - rowMeans(itraq)
p.vals = apply( itraq, 1, function(x) {t.test(x[1:nPerExp], x[-(1:nPerExp)])$p.value})
groupDefs = c( rep(-1,nPerExp), rep(+1, nPerExp) )
```

### Detect proteins with differential abundance levels under a Bayesian framework

Model 2 is used to detect the different abundance levels between two groups for each protein. In this simulation, we use 95% HDI to evaluate the performance of the model. If the 95% HDI does not include 0, we conclude that the protein have different abundance level between two groups. We calculated the percentage of proteins that have different abundance levels, and we also recorded the name of each protein that are concluded to express differently in two groups. HDI function is shown [here](https://github.com/tian52/2016InternProject/blob/master/HDIofMCMC.R). The code to calculate the HDI and to detect the proteins with unequal abundance levels is:

```r
source("HDIofMCMC.R")
credMass <- 0.95
HDI <- data.frame(-1, 1)
samplev <- data.frame(c(rep(0,20000)), 1:nProt)
for (i in 1:nProt) {
  samplev[,i] <- unlist(codaSamples[,i])
  HDI[i,] = HDIofMCMC( samplev[,i] , credMass )
}
# Report the cases that the 95% HDI does not contain 0
count <-0 
prUnequal <- {}
for (i in 1:nProt) {
  if (HDI[i,1]>0||HDI[i,2]<0) {
    count = count+1;
    prUnequal <- {c(prUnequal,i)};
  }
}
unequalPerc <- count/nProt*100  
cat("There are ",unequalPerc," % proteins detected to have unequal abundance levels in two groups.")
cat("The proteins with unequal abundance levels in two groups are: ", prUnequal)
```

### Detect proteins with differential abundance levels by T-test

We used traditional frequentists approach (T-test) to identify the proteins with different abundance levels. The code to run the t-test is:

```r
#frequentists approach(t-test)
library(genefilter)
itraqm<-as.matrix(itraq)
groupDefsv <- as.factor(groupDefs)
tTest<-rowttests(itraqm, groupDefsv, tstatOnly = FALSE)
tTestunequal <-tTest[tTest[,3]<0.05,]
TprUnequal <- as.numeric(row.names(tTestunequal))
commenPr <- intersect(TprUnequal,prUnequal)
tTestunequal
```

Note that we also give the intersection of the proteins detected by Bayesian approach and that detected by T-test, in order to see whether these two methods agree with each other.

### Simulation results

**Simulate the dataset of 1000 proteins with the same abundance pattern in two groups.**

* The Bayesian approach using Model 2 detected 4.4% proteins with varying abundance levels.

* T-test detected 5.7% proteins with varying abundance levels.

* There are 4.4% proteins are detected by both methods.

**Simulate the dataset of 1000 proteins with different abundance patterns in two groups.**

* The Bayesian approach using Model 2 detected 19.2% proteins with varying abundance levels.

* T-test detected 22.7% proteins with varying abundance levels.

* There are 19.2% proteins are detected by both methods.

**Simulate the dataset of 1000 proteins, in which m proteins have different mean abundance levels in two groups, and the rest proteins have the same mean abundance level.**

When m = 20.

* The Bayesian approach using Model 4 detected 45 proteins with varying abundance levels, 5 out of 20 true different proteins are detected (8 9 12 15 19).

* T-test detected 61 proteins with varying abundance levels, 5 out of 20 true different proteins are detected (8 9 12 15 19).

### Simulation code

The source code to simulate 1000 proteins with the same abundance pattern in two groups and to run both methods can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model4/banova_multiple_simulation_no_diff_mdim_YT4.R).

The source code to simulate 1000 proteins with different abundance patterns in two groups and to run both methods can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model4/banova_multiple_simulation_diff_mdim_YT4.R).

The source code to simulate 1000 proteins, in which m proteins have different mean abundance levels in two groups, and the rest proteins have the same mean abundance level, and to run both methods can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model4/banova_multiple_simulation_partial_diff_mdim_YT4.R).

### [Chech parameters](https://github.com/tian52/2016InternProject/wiki/Check-parameters-Model-4)

* Standard deviation of the group means in the simulated data set: 0.3685.
* Standard deviation of the means of posterior betas: 0.3686.