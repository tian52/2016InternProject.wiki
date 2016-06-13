head(as.matrix(codaSamples))

betas <- as.matrix(codaSamples)
betas <- betas[,grep("^b",colnames(betas))]
sigma.recalc <- apply(betas,1,sd)


plot(sigma.recalc, as.matrix(codaSamples)[,'sigmat'])
mean(sigma.recalc)
mean(as.matrix(codaSamples)[,'sigmat'])

sd(colMeans(betas[1:2000,])) # ???

hist(groupmeandiff)
hist(colMeans(betas[1:2000,]))
mean(abs(groupmeandiff)/mean(abs(colMeans(betas[1:2000,]))))
sd(groupmeandiff)/sd(colMeans(betas[1:2000,]))