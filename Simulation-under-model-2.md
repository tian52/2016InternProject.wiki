# Data Simulation

### Simulate the dataset of 1000 proteins with the same mean abundance levels in two groups.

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

### Simulate the dataset of 1000 proteins with different expression patterns in two groups.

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

# Detect proteins with differential expression levels under a Bayesian framework

Model 2 is used to detect the different expression levels between two groups for each protein. In this simulation, we use 95% HDI to evaluate the performance of the model. If the 95% HDI does not include 0, we conclude that the protein have different expression level between two groups. We calculated the percentage of proteins that have different expression levels, and we also recorded the name of each protein that are concluded to express differently in two groups. HDI function is shown [here](https://github.com/tian52/2016InternProject/blob/master/HDIofMCMC.R). The code to calculate the HDI and to detect the proteins with unequal expression levels is:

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
cat("There are ",unequalPerc," % proteins detected to have unequal expression levels in two groups.")
cat("The proteins with unequal expression levels in two groups are: ", prUnequal)
```

# Detect proteins with differential expression levels by T-test

We used traditional frequentists approach (T-test) to identify the proteins with different expression levels. The code to run the t-test is:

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

# Results

### Simulate the dataset of 1000 proteins with the same expression pattern in two groups.

* The Bayesian approach using Model 2 detected 7.5% proteins with varying expression levels.

* T-test detected 5.7% proteins with varying expression levels.

* There are 3.9% proteins are detected by both methods.

### Simulate the dataset of 1000 proteins with different expression patterns in two groups.

* The Bayesian approach using Model 2 detected 34.2% proteins with varying expression levels.

* T-test detected 22.7% proteins with varying expression levels.

* There are 19.7% proteins are detected by both methods.

# Code

The source code to simulate 1000 proteins with the same expression pattern in two groups and to run both methods can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model2/banova_multiple_simulation_no_diff_mdim_YT2.R).

The source code to simulate 1000 proteins with different expression patterns in two groups and to run both methods can be found [here](https://github.com/tian52/2016InternProject/blob/master/Model2/banova_multiple_simulation_diff_mdim_YT2.R).