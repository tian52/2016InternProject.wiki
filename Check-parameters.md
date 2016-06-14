Here we are trying to look at whether the posterior sigma well matches the sigma of the simulated data.

The MCMC samples are generated from:

```R
> #--  RUN THE CHAINS (with burn-in)
> jagsModel = jags.model( "model.txt" , data=dataList, 
+                         inits=list(b=rep(0,nProt)) , n.chains=2 , 
+                         n.adapt=200, quiet=T )
> update( jagsModel , n.iter=200, n.burnin=100, progress.bar="none" )
> codaSamples = coda.samples( jagsModel , variable.names=c("b","sigmat") , 
+                             n.iter=1000 , thin=1, progress.bar="none" )
> #------------------------------------------------------------------------------
```

More specifically, "codaSamples" contains 1001 columns (the priors for 100 b and sigmat), each was sampled 2000 times (2000 rows in "codaSamples").

We extract the first 100 columns to show the posteriors of b for 100 proteins:

```R
betas <- as.matrix(codaSamples)
betas <- betas[,grep("^b",colnames(betas))]
```

The standard deviation across 100 proteins for each sample round is"

```R
sigma.recalc <- apply(betas,1,sd)
plot(sigma.recalc, as.matrix(codaSamples)[,'sigmat'])
```

The plot below shows the relationship between the standard deviation across 100 proteins for each sample round calculated from the prior b distribution and the posterior distribution of sigmat that are directly extracted from "codasamples".

![](https://github.com/tian52/2016InternProject/blob/master/Model5/sigma-sigma.recalc.png)

We then calculated the mean of sigma.reclac and sigmat:

```R
> mean(sigma.recalc)
[1] 0.204606
> mean(as.matrix(codaSamples)[,'sigmat'])
[1] 0.209413
```
Note that both means of sigmat and sigma.recalc are calculated from the st.dev of 100 proteins for each sample (first calculate st.dev, then get the mean). They match each other.

We also checked the st.dev of the group mean difference computed directly from simulated data:

```R
##sigma of the simulated data
groupmean1 <- vector(length = nProt)
groupmean2 <- vector(length = nProt)
for (i in 1:nProt) {
  groupmean1[i] <- (itraq[i,1]+itraq[i,2]+itraq[i,3]+itraq[i,4])/4
  groupmean2[i] <- (itraq[i,5]+itraq[i,6]+itraq[i,7]+itraq[i,8])/4
  groupmeandiff <- (groupmean1 - groupmean2)/2
}
simusigma <- sd(groupmeandiff)
> simusigma
[1] 0.404048
```

Note that for the simulated data, there is only one b for each protein, and the simusigma is calculated across 100 proteins. To check this in the MCMC samples, we also calculated the means of b (across 2000 samples) for each protein, and then get the st.dev of these means (here we calculate the means first, and then get the st.dev). 

```R
> sd(colMeans(betas))
[1] 0.09526914
```

However, above two values are not equal. This can be explained by the shrinkage of b during the MCMC sampling. If we look at the histograms of the simulated b and the mean of the posterior of b: 

```R
hist(groupmeandiff)
hist(colMeans(betas[1:2000,]))
```

![](https://github.com/tian52/2016InternProject/blob/master/Model5/groupmeandiff.png)
![](https://github.com/tian52/2016InternProject/blob/master/Model5/posteriorB.png)

It is easy to see that after shrinkage, the values of b are shrunk to about 1/4 of the simulated values of b. Let **b** denotes the vector of 100 simulated values of b, suppose after shrinkage, the posterior distribution becomes k**b**, where k is a constant showing the shrinkage level. Thus:

sd(k**b**) = (Var(k**b**))^0.5 = (k^2*Var(**b**))^0.5 = k(Var(**b**))^0.5 = k*sd(**b**)

In our case, k is about 1/4, thus the sd.dev of means of the posterior of b should be about 1/4 of the st.dev of the simulated b. It can also be verified by:

```R
> mean(abs(groupmeandiff)/mean(abs(colMeans(betas[1:2000,]))))
[1] 4.14934
> sd(groupmeandiff)/sd(colMeans(betas[1:2000,]))
[1] 4.241122
```

So they also match each other.

We also plotted the mean of sigmat along the chain:

```R
#plot the mean of sigmat (by the chain steps)
sigmat <-as.matrix(codaSamples)[,'sigmat']
sigmamean <- sigmat
for (i in 1:2000) {
  sigmamean[i] <- mean(sigmat[1:i])
}
plot(sigmamean)
```

![](https://github.com/tian52/2016InternProject/blob/master/Model5/mean%20of%20sigmat%20(by%20chain).png)