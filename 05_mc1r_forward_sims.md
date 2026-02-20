## 5 - Estimating selection coefficients against Mc1R-𝚫24

This code was written by Adrian Timpson https://github.com/AdrianTimpson 

#### Individual-based model

survival.Rdata found here: https://datadryad.org/dataset/doi:10.5061/dryad.9w0vt4bn5 

```
#----------------------------------------------------------
# Translocation simulations
# data -> estimate mortality probability -> estimate reproduction probability -> estimate selection cooefficients
#----------------------------------------------------------
# load raw translocation data
load('survival.Rdata')
d <- data[,c('MORPH','LANDSCAPE','DAYS.ACTIVE','STATUS')]

melanic.rural <- subset(d, MORPH=='MELANIC' & LANDSCAPE=='RURAL')
melanic.urban <- subset(d, MORPH=='MELANIC' & LANDSCAPE=='URBAN')
gray.rural <- subset(d, MORPH=='GRAY' & LANDSCAPE=='RURAL')
gray.urban <- subset(d, MORPH=='GRAY' & LANDSCAPE=='URBAN')
#----------------------------------------------------------
# function to run simulation
simulation <- function(obs, p.max, S){
	# obs: a subset of the observed data
	# p.max: maximum daily death probability
	# S: number of simulations
	N <- nrow(obs)
	R <- 500
	deaths <- matrix(,S,R)
	n <- rep(N,S)
	p <- runif(S,0,p.max)
	for(r in 1:R){
		death <- rbinom(S,n,p)
		deaths[,r] <- death
		n <- n - death
		}
	true.ages <- subset(obs, STATUS!='ACTIVE')$DAYS.ACTIVE
	stats <- numeric(S)
	for(s in 1:S){
		sim.ages <- rep(1:R, deaths[s,])
		cond <- length(true.ages) ==length(sim.ages)
		if(!cond)stats[s] <- 99999
		if(cond)stats[s] <- sum(abs(log(true.ages) - log(sim.ages)))
		}
	res <- data.frame(p,stats)
return(res)}
#----------------------------------------------------------
# run simulations
mr <- mu <- gr <- gu <- NULL
keep <- 5000
S <- 10
for(s in 1:S){
	print(paste(s,'of',S))
	sims.mr <- simulation(melanic.rural, 0.04, 1000000) 
	sims.mr <- sims.mr[order(sims.mr$stats)[1:keep],]

	sims.mu <- simulation(melanic.urban, 0.04, 1000000) 
	sims.mu <- sims.mu[order(sims.mu$stats)[1:keep],]

	sims.gr <- simulation(melanic.urban, 0.04, 1000000) 
	sims.gr <- sims.gr[order(sims.gr$stats)[1:keep],]

	sims.gu <- simulation(melanic.urban, 0.04, 1000000) 
	sims.gu <- sims.gu[order(sims.gu$stats)[1:keep],]

	mr <- rbind(mr,sims.mr)
	mu <- rbind(mu,sims.mu)
	gr <- rbind(gr,sims.gr)
	gu <- rbind(gu,sims.gu)
	}
mr <- mr[order(mr$stats)[1:keep],]
mu <- mu[order(mu$stats)[1:keep],]
gr <- gr[order(gr$stats)[1:keep],]
gu <- gu[order(gu$stats)[1:keep],]

#save(mr,mu,gr,gu, file='translocation simulations.RData')
#load('translocation simulations.RData')
#----------------------------------------------------------
plot(NULL, xlim=c(0,0.04),ylim=c(0,300), xlab='death probability (per day)', ylab='probability density')
lwd <- 2
lines(density(mr$p), lwd=lwd, col=1)
lines(density(mu$p), lwd=lwd, col=2)
lines(density(gr$p), lwd=lwd, col=3)
lines(density(gu$p), lwd=lwd, col=4)

lines(x=c(0,0),y=c(0,25), col=5,lwd=2)
lines(x=c(0.04,0.04),y=c(0,25), col=5,lwd=2)
lines(x=c(0,0.04),y=c(25,25), col=5,lwd=2)

legend(x=0.025, y=280, col=1:5, lwd=2, legend=c('melanic rural','melanic urban','gray rural','gray urban','prior'), bty='n')
#----------------------------------------------------------
mean(mr$p); quantile(mr$p,prob=c(0.05,0.95))
mean(mu$p); quantile(mu$p,prob=c(0.05,0.95))
mean(gr$p); quantile(gr$p,prob=c(0.05,0.95))
mean(gu$p); quantile(gu$p,prob=c(0.05,0.95))

ks.test(mu$p, gu$p)
ks.test(gu$p, gr$p)
ks.test(gr$p, mr$p)
#----------------------------------------------------------
# estimate selection if reproduction occurs after an unknown number of days
days <- sample(5:50, replace=TRUE, size=nrow(mr))

mr.repro <- (1-mr$p)^days
mu.repro <- (1-mu$p)^days
gr.repro <- (1-gr$p)^days
gu.repro <- (1-gu$p)^days

# estimate selection:
i1 <- mr.repro<gr.repro
s1 <- c()
s1[i1] <- 1-mr.repro[i1]/gr.repro[i1]
s1[!i1] <- -(1-gr.repro[!i1]/mr.repro[!i1])

i2 <- mu.repro<gu.repro
s2 <- c()
s2[i2] <- 1-mu.repro[i2]/gu.repro[i2]
s2[!i2] <- -(1-gu.repro[!i2]/mu.repro[!i2])

par(mfrow=c(1,2))
breaks=20
hist(s1, main='Rural: Gray positive selection', breaks=breaks, xlab='selection coefficient')
hist(s2, main='Urban: Gray positive selection', breaks=breaks, xlab='selection coefficient')
mean(s1); quantile(s1, prob=c(0.025,0.975))
mean(s2); quantile(s2, prob=c(0.025,0.975))
#--------------------------------------------------------------------------------
library(ggpointdensity)
library(ggplot2)
#--------------------------------------------------------------------------------
df <- data.frame(s1,s2)
ggplot(df, aes(s1, s2)) +
	geom_pointdensity(adjust=0.05)+
	scale_color_viridis_c() +
	coord_cartesian(ylim = c(-0.4,0.4), xlim = c(0, 0.7),expand = FALSE) +
	labs(x = 'Rural: Modern Gray positive selection') +
	labs(y = 'Urban: Modern Gray positive selection')
#--------------------------------------------------------------------------------
# save selection estimates
#--------------------------------------------------------------------------------
res <- df; names(res) <- c('rural_gray_selection','urban_gray_selection')
write.csv(res, file='model 2 translocation analysis.csv', row.names=FALSE)
#--------------------------------------------------------------------------------




```

#### Population model

```
#--------------------------------------------------------------------------------
# allele frequency simulations
#--------------------------------------------------------------------------------
next.gen.freq <- function(p,s){
	# p: allele frequency
	# s: selection coefficient
	res <- p/(p+(1-p)*(1-s))
return(res)	}
#--------------------------------------------------------------------------------
simulation <- function(Nr, B, Sr, Su, F, G, start.year=1700, deforestation.year=1800, founder.year=1875, observed.year=2020){

	# Nr: Rural effective population size. Assumed constant between 1700CE and 2020CE
	# B: percentage black (melanic) at 1700CE
	# Sr: Modern selection coefficient favouring gray over melanic, in rural environment
	# Su: Modern selection coefficient favouring gray over melanic, in urban environment
	# F: Founder population size at 1875CE, as a percentage of Nr, leaving Nr unaffected
	# G: generation time

	gens <- round((observed.year - start.year)/G)
	gen.deforestation <- round((deforestation.year - start.year)/G)		
	gen.founder <- round((founder.year - start.year)/G)

	tmp <- gens - gen.deforestation
	Sr.vector <- c(rep(0,gen.deforestation),cumsum(rep(Sr/tmp,tmp)))	

	tmp <- gens - gen.founder
	if(Su==0)Su.vector <- rep(0,tmp)
	if(Su>0){
		Su.vector <- c(rep(0,gen.founder),cumsum(rep(Su/tmp,tmp)))
		favour <- 'gray'
		}
	if(Su<0){
		Su.vector <- c(rep(0,gen.founder),cumsum(rep(-1*Su/tmp,tmp)) )
		favour <- 'black'
		}

	# run simulation to founder generation. Frequency is always of Grays
	freq <- 1-B
	for(n in 1:gen.founder){
		freq <- next.gen.freq(freq, Sr.vector[n])
		count <- rbinom(1, Nr, freq)
		freq <- count/Nr
		}

	# continue simulation after founder event
	freq.rural <- freq.urban <- freq
	count.rural <- count
	Nu <- round(Nr * F)
	if(favour=='black')freq.urban <- (1 - freq.urban)
	for(n in (gen.founder+1):gens){
		freq.rural <- next.gen.freq(freq.rural, Sr.vector[n])
		count.rural <- rbinom(1, Nr, freq.rural)
		freq.rural <- count.rural/Nr
		freq.urban <- next.gen.freq(freq.urban, Su.vector[n])
		count.urban <- rbinom(1, Nu, freq.urban)
		freq.urban <- count.urban/Nu
		}
	if(favour=='black')freq.urban <- (1 - freq.urban)

result <- data.frame(Fr=freq.rural, Fu=freq.urban)  
return(result)}
#--------------------------------------------------------------------------------
# priors
N <- 100000 # Number of simulations: 135 secs per 100,000 (c.25 mins per million)
Nr <- round(exp(runif(N,log(100),log(10000)))) 
B <- runif(N,0,1)
Sr <- runif(N,0,1)
Su <- runif(N,-1,1)
F <- runif(N,0.01,0.25)
G <- runif(N,2,4)

# simulations for Syracuse, Kingston
result <- data.frame(matrix(,N,2)); names(result) <- c('freq.rural','freq.urban')
for(n in 1:N){
	sim <- simulation(Nr[n], B[n], Sr[n], Su[n], F[n], G[n])
	result[n,] <- sim
	if(n%in%seq(1,N,length.out=10))print(paste(n,'of',N))
	}
all <- cbind(data.frame(Nr,B,Sr,Su,F,G),result)
#--------------------------------------------------------------------------------
# ABC best simulations
#--------------------------------------------------------------------------------
# best estimate of modern
# Urban gray = 0.524758
# Rural gray = 0.955433
# load('allele frequency simulations.RData')

# keep the 5000 best
dist <- (best$freq.urban - 0.524758)^2 + (best$freq.rural - 0.955433)^2
i <- order(dist)[1:5000]
best <- best[i,]
best$logNr <- log(best$Nr)
#--------------------------------------------------------------------------------
# marginal posterior distributions, with priors
#--------------------------------------------------------------------------------
par(mfrow=c(2,3))
length.out <- 30
H <- nrow(best)/length.out
hist(log(best$Nr), xlab='', breaks=seq(log(100),log(10000),length.out=length.out),axes=FALSE, main='Rural effective pop size')
axis(side=1, at =log(c(100,1000,10000)),labels=c('100','1000','10000'))
abline(h=H,col='blue')
hist(best$B, xlab='', breaks=seq(0,1,length.out=length.out), main='Black proportion of rural at 1700CE')
x. <- seq(0,1,length.out=50)
y. <- dbeta(x.,4,2)*175
lines(x.,y.,col='blue')
hist(best$Sr, xlab='', breaks=seq(0,1,length.out=length.out), main='Modern positive selection Gray rural')
abline(h=H,col='blue')
hist(best$Su, xlab='', breaks=seq(-0.6,0.6,length.out=length.out), main='Modern positive selection on Urban',axes=FALSE)
axis(side=1, at =c(-0.3,-0.1,0,0.1,0.3),labels=c('Black 0.3','Black 0.1','0','Gray 0.1','Gray 0.3'))
abline(h=H,col='blue')
hist(best$F, xlab='', breaks=seq(0,0.25,length.out=length.out), main='Percentage size of urban founder effective population')
abline(h=H,col='blue')
hist(best$G, xlab='', breaks=seq(2,4,length.out=length.out), main='Generation time (yrs)')
abline(h=H,col='blue')
#--------------------------------------------------------------------------------
# interesting 2D plots
library(ggpointdensity)
library(ggplot2)
#--------------------------------------------------------------------------------
ggplot(best[,c('B','Sr')], aes(B, Sr)) +
	geom_pointdensity(adjust=0.05) +
	scale_color_viridis_c() +
	coord_cartesian(ylim = c(0,0.3), xlim = c(0, 1),expand = FALSE) +
	labs(x = 'Black proportion of rural at 1700CE') +
	labs(y = 'Rural: Modern Gray positive selection')

ggplot(best[,c('B','Su')], aes(B, Su)) +
	geom_pointdensity(adjust=0.05) +
	scale_color_viridis_c() +
	coord_cartesian(ylim = c(-0.3,0.3), xlim = c(0,1),expand = FALSE) +
	labs(x = 'Black proportion of rural at 1700CE') +
	labs(y = 'Modern positive selection on Urban')

ggplot(best[,c('Sr','Su')], aes(Sr, Su)) +
	geom_pointdensity(adjust=0.05) +
	scale_color_viridis_c() +
	coord_cartesian(ylim = c(-0.3,0.3), xlim = c(0, 0.3),expand = FALSE) +
	labs(x = 'Rural: Modern Gray positive selection') +
	labs(y = 'Urban: Modern Gray positive selection')
#--------------------------------------------------------------------------------
# save selection estimates
#--------------------------------------------------------------------------------
res <- best[,c('Sr','Su')]; names(res) <- c('rural_gray_selection','urban_gray_selection')
write.csv(res, file='model 3 allele frequency simulations.csv', row.names=FALSE)
#--------------------------------------------------------------------------------
mean(best$Sr); quantile(best$Sr, prob=c(0.025,0.975))
mean(best$Su); quantile(best$Su, prob=c(0.025,0.975))
```
